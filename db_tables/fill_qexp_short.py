"""
Fill smf_qexp_short, the short fully expanded Fourier expansions shown on the newform pages,
from smf_qexp_coeffs (one coefficient per class) and smf_qexp_reduction (the classes).

For each orbit with stored coefficients, of level N and weight (k, j), and each index
T = [n, r, N m] (the matrix [[n, r/2], [r/2, N m]], i.e. the term q_1^n q_12^r q_2^(N m)) with
1 <= n, m <= B and 4 N n m > r^2, it writes a(T) from a(rep), rep the representative of the class
of T stored in smf_qexp_reduction.  Scalar weight (j = 0): a(T) = (s_T s_rep)^k a(rep), the class
of T and the signs s from qexp_from_eigenforms.reduce_signed (s = 0: a(T) = 0 in odd weight).
Weight det^k Sym^j: a(T) = det(U)^k Sym^j(U^T) a(rep) with T = U^T rep U (qexp_classes:
class_transform and act), a (j + 1) x d array.  B is the largest bound <= BMAX for which every
such T has a stored class.

Columns: hecke_orbit_code, qf = [n, r, N m], trace = n + N m, index = 0, coeff = the coordinates
of a(T), as in smf_qexp_coeffs (1-D for scalar weight, (j + 1) x d for j > 0).

Dry run: writes PREFIX.txt and prints the counts.  --apply: reloads smf_qexp_short from it and
reads it back; it changes coeff to numeric[] (as smf_qexp_coeffs.coeff) if it is not yet, and
indexes hecke_orbit_code.

    sage -python -m smf_lmfdb.db_tables.fill_qexp_short [--bmax B] [--datafile PREFIX] [--procs P] [--apply]
"""
import argparse
import os
import sys
from math import isqrt
from multiprocessing import Pool

from lmfdb import db

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qexp_from_eigenforms import reduce_signed  # noqa: E402
from qexp_classes import class_transform, act  # noqa: E402


def box(N, B):
    return [(n, r, m) for n in range(1, B + 1) for m in range(1, B + 1)
            for r in range(-isqrt(4 * N * n * m), isqrt(4 * N * n * m) + 1) if 4 * N * n * m > r * r]


def classes_of_level(args):
    """{(n, r, m): (key, s)} for the box of level N, and {key: s_rep}."""
    N, B, reps = args
    out = {}
    for t in box(N, B):
        qf, tag, s = reduce_signed(t, N)
        out[t] = ((tuple(int(x) for x in qf), (int(tag[0]), int(tag[1]))), int(s))
    srep = {}
    for key, rep in reps.items():
        _, _, s = reduce_signed((rep[0], rep[1], rep[2] // N), N)
        srep[key] = int(s) if s else 1
    return N, out, srep


def pg_array(v):
    """A (nested) list of ints in the text format of a postgres array."""
    return "{" + ",".join(pg_array(x) if isinstance(x, list) else str(int(x)) for x in v) + "}"


def coeff_ints(c):
    return [coeff_ints(x) for x in c] if isinstance(c, list) and c and isinstance(c[0], list) else [int(x) for x in c]


def main(bmax=7, datafile='smf_qexp_short', procs=8, apply=False):
    codes = sorted({r['hecke_orbit_code'] for r in db.smf_qexp_coeffs.search({}, ['hecke_orbit_code'])})
    forms = {f['hecke_orbit_code']: f for f in db.smf_newforms.search({'hecke_orbit_code': {'$in': codes}},
                                                                       ['hecke_orbit_code', 'label', 'level', 'weight', 'family'])}
    print("%d orbits with coefficients, %d with a newform row" % (len(codes), len(forms)))
    levels = sorted({f['level'] for f in forms.values()})
    reps = {N: {(tuple(r['qf_legendre']), tuple(r['qf_tag'])): r['qf_orbit_rep']
                for r in db.smf_qexp_reduction.search({'level': N, 'family': 'K'}, ['qf_legendre', 'qf_tag', 'qf_orbit_rep'])}
            for N in levels}
    with Pool(procs) as pool:
        cls = {N: (out, srep) for N, out, srep in pool.imap_unordered(classes_of_level, [(N, bmax, reps[N]) for N in levels])}
    rows = []
    transforms = {}     # level -> {T: U}, for the vector-valued orbits
    for code in codes:
        f = forms.get(code)
        if f is None:
            print("  orbit %d: no newform row, skipped" % code)
            continue
        N, (k, j) = f['level'], f['weight']
        assert f['family'] == 'K', f
        co = {(tuple(c['qf_legendre']), tuple(c['qf_tag'])): c['coeff']
              for c in db.smf_qexp_coeffs.search({'hecke_orbit_code': code}, ['qf_legendre', 'qf_tag', 'coeff'])}
        out, srep = cls[N]
        B = bmax
        while B > 0 and any(out[t][0] not in co for t in box(N, B)):
            B -= 1
        if B < bmax:
            print("  %s: complete only up to n, m <= %d" % (f['label'], B))
        if j > 0:
            if N not in transforms:
                rp = {key: (v[0], v[1], v[2] // N) for key, v in reps[N].items()}
                transforms[N] = {t: class_transform(t, rp[out[t][0]], N) for t in box(N, bmax) if out[t][0] in rp}
            for t in box(N, B):
                U = transforms[N][t]
                assert U is not None, (f['label'], t)
                rows.append((code, (t[0], t[1], N * t[2]), t[0] + N * t[2], 0, act(coeff_ints(co[out[t][0]]), U, k, j)))
            continue
        dim = len(next(iter(co.values())))
        for (n, r, m) in box(N, B):
            key, s = out[(n, r, m)]
            if s == 0:
                if k % 2:
                    v = [0] * dim
                else:
                    v = [srep[key] ** k * x for x in co[key]]
            else:
                v = [(s * srep[key]) ** k * x for x in co[key]]
            rows.append((code, (n, r, N * m), n + N * m, 0, v))
    print("%d rows for %d orbits (bound n, m <= %d)" % (len(rows), len({r[0] for r in rows}), bmax))
    fname = datafile + '.txt'
    with open(fname, 'w') as F:
        F.write("hecke_orbit_code|qf|trace|index|coeff\nbigint|integer[]|smallint|smallint|numeric[]\n\n")
        for code, qf, tr, idx, v in rows:
            F.write("%d|{%d,%d,%d}|%d|%d|%s\n" % (code, qf[0], qf[1], qf[2], tr, idx, pg_array(v)))
    print("wrote", fname)
    if not apply:
        print("dry run; pass --apply to reload smf_qexp_short")
        return
    table = db.smf_qexp_short
    # some coefficients exceed bigint, so coeff is numeric[] (as smf_qexp_coeffs.coeff): reload with
    # the file's column types if it is not yet
    table.reload(fname, adjust_schema=(table.col_type.get('coeff') != 'numeric[]'))
    if not table.list_indexes():
        table.create_index(['hecke_orbit_code'])
    want = {(code, tuple(qf)): coeff_ints(v) for code, qf, tr, idx, v in rows}
    got = {(r['hecke_orbit_code'], tuple(r['qf'])): coeff_ints(r['coeff'])
           for r in table.search({}, ['hecke_orbit_code', 'qf', 'coeff'])}
    bad = [key for key in want if got.get(key) != want[key]] + [key for key in got if key not in want]
    print("smf_qexp_short: read back %d rows, %d mismatches; column types %s; indexes %s"
          % (len(got), len(bad), table.col_type, list(table.list_indexes())))
    assert not bad, bad[:10]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bmax", type=int, default=7)
    parser.add_argument("--datafile", default="smf_qexp_short")
    parser.add_argument("--procs", type=int, default=8)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    main(args.bmax, args.datafile, args.procs, args.apply)
