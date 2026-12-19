"""
Load the Fourier coefficients written by qexp_batch (stage 2, PREFIX.json) into smf_qexp_reduction,
smf_qexp_coeffs and the qexp_* columns of smf_hecke_nf, then read them back.

    sage -python -m smf_lmfdb.db_tables.load_qexp PREFIX.json [--dry] [--replace]

Run it from the lmfdb root with editor credentials (PYTHONPATH=.).  The whole sequence, with the
independent check, the rebuild of smf_qexp_short and the removal of the backup tables, is
load_qexp.sh.

1. Orbits whose coefficients are already in the db: if O' = H (qexp_order_index 1) the new rows must
   equal the stored ones and are left alone; otherwise the stored rows are replaced.  With
   --replace, an orbit with O' = H whose rows differ is replaced too, but only if the new rows are
   the stored ones times one matrix in GL_d(Z) on every class (the same form, normalized with
   another unit: the normalization fixes a form only up to a unit).  Orbits not in the db are
   inserted.  smf_qexp_reduction is per level: the file's levels must have no rows yet.
2. Before any write: PREFIX_backup.json, with the coefficient rows to be replaced and the qexp_*
   columns of every smf_hecke_nf row with coefficients.
3. smf_hecke_nf: qexp_prec, qexp_order_index, qexp_order_numerators/denominators, qexp_ideal_index
   and qexp_ideal are written for the orbits of the file only.  qexp_order_index and qexp_ideal_index
   are NULL for an orbit normalized only by a rational scaling (coprime integer coordinates in the
   Hecke ring, unique up to sign): its Hecke field has no known maximal order
   (qexp_from_eigenforms.hecke_field).  Other rows are not touched (an
   earlier version reset qexp_ideal_index to 1 on every row; see the history of this file).
   qexp_normalization ('unconditional', 'GRH' or 'rational'; qexp_from_eigenforms.qexp_normalization)
   is written too once the column exists (add_qexp_normalization); a stage file written before
   it has no value, which is then derived from the row (normalization_of).
4. Read back: the coefficients of every inserted orbit and the qexp_* columns of every row of the
   file.  Any difference raises, so the exit code is nonzero.

--dry: only step 1's checks and the summary; nothing is written.  The writes are not one
transaction: if a step fails, restore from the backup (and smf_hecke_nf from its _old table).
"""
import json
from collections import Counter
import sys

from lmfdb import db
from sage.all import QQ, ZZ, Matrix

NUMERIC_MAX = 10**131072   # smf_qexp_coeffs.coeff is numeric[]
QEXP_COLS = ['qexp_prec', 'qexp_order_index', 'qexp_order_numerators', 'qexp_order_denominators', 'qexp_ideal_index', 'qexp_ideal']
NORM_COL = 'qexp_normalization'


def normalization_of(r):
    """qexp_normalization of a stage hecke_nf row: its own value, or for an older stage file the
    same rule as qexp_from_eigenforms.qexp_normalization, from the row (qexp_ideal_index NULL: the
    rational scaling; one order denominator: Hecke field Q)."""
    if r.get(NORM_COL):
        return r[NORM_COL]
    if r['qexp_ideal_index'] is None:
        return 'rational'
    return 'unconditional' if len(r['qexp_order_denominators']) == 1 else 'GRH'


def key(r):
    return (r['hecke_orbit_code'], tuple(r['qf_legendre']), tuple(r['qf_tag']))


def ints(v):
    return [[int(x) for x in row] for row in v] if v else None


def flat(v):
    return [int(x) for x in v] if v else None


def coeff_ints(c):
    """A stored coefficient as ints: a list (scalar weight) or a list of lists (j > 0, one row per
    component of Sym^j)."""
    return [coeff_ints(x) for x in c] if isinstance(c, list) and c and isinstance(c[0], list) else [int(x) for x in c]


def coeff_rows(c):
    """The coordinate vectors of a coefficient: [c] for a scalar one, its rows for j > 0."""
    return c if c and isinstance(c[0], list) else [c]


def unit_change(old, new):
    """True if new = old * M on every class (every component) for one M with integer entries and det +-1."""
    if set(old) != set(new):
        return False
    ks = sorted(old)
    A = Matrix(QQ, [v for t in ks for v in coeff_rows(old[t])])
    B = Matrix(QQ, [v for t in ks for v in coeff_rows(new[t])])
    piv = A.pivot_rows()
    M = A.matrix_from_rows(piv).solve_right(B.matrix_from_rows(piv))
    return A * M == B and all(x in ZZ for x in M.list()) and M.det() in (1, -1)


def arr(a):
    return "{" + ",".join(arr(x) if isinstance(x, list) else str(x) for x in a) + "}"


def main(fname, dry, allow_replace=False):
    D = json.load(open(fname))
    R, C, H = db.smf_qexp_reduction, db.smf_qexp_coeffs, db.smf_hecke_nf
    for col in QEXP_COLS:
        assert col in H.search_cols, "smf_hecke_nf has no column %s" % col
    cols = QEXP_COLS + ([NORM_COL] if NORM_COL in H.search_cols else [])
    if NORM_COL not in cols:
        print("smf_hecke_nf has no column %s yet (add_qexp_normalization): not written" % NORM_COL, flush=True)
    assert all(abs(x) < NUMERIC_MAX for r in D['coeffs'] for v in coeff_rows(r['coeff']) for x in v), "numeric overflow"
    codes = sorted({r['hecke_orbit_code'] for r in D['coeffs']})
    in_db = [c for c in codes if C.exists({'hecke_orbit_code': c})]
    # keyed by hecke_orbit_code, not label, so that a stage file survives a relabel once its codes
    # are mapped; a hecke_nf row without a code (older stage files) takes it from its label
    for r in D['hecke_nf']:
        if 'hecke_orbit_code' not in r:
            r['hecke_orbit_code'] = H.lucky({'label': r['label']}, 'hecke_orbit_code')
    hnf = {int(r['hecke_orbit_code']): r for r in D['hecke_nf']}
    assert len(hnf) == len(D['hecke_nf']), "repeated hecke_orbit_code in hecke_nf"
    assert set(hnf) == set(codes), "the hecke_nf rows and the coefficient rows have different codes"
    found = {int(r['hecke_orbit_code']) for r in H.search({'hecke_orbit_code': {'$in': codes}}, ['hecke_orbit_code'])}
    assert found == set(codes), "codes with no smf_hecke_nf row: %s" % sorted(set(codes) - found)
    code_label = {r['hecke_orbit_code']: r['label'] for r in db.smf_newforms.search({'hecke_orbit_code': {'$in': codes}}, ['hecke_orbit_code', 'label'])}
    code_label = {c: code_label.get(c, str(c)) for c in codes}       # labels only for messages
    same, replace = [], []
    for c in in_db:
        new = {key(r): r['coeff'] for r in D['coeffs'] if r['hecke_orbit_code'] == c}
        old = {key(r): coeff_ints(r['coeff']) for r in C.search({'hecke_orbit_code': c}, ['hecke_orbit_code', 'qf_legendre', 'qf_tag', 'coeff'])}
        assert set(new) == set(old), "orbit %s: other classes" % code_label[c]
        if new == old:
            same.append(c)
        elif hnf[c]['qexp_order_index'] != 1:
            replace.append(c)
        else:
            assert allow_replace, "orbit %s: O' = H but the coefficients differ (--replace to replace a unit change)" % code_label[c]
            assert unit_change(old, new), "orbit %s: the coefficients differ by more than a unit" % code_label[c]
            replace.append(c)
    fresh = [c for c in codes if c not in in_db]
    levels = sorted({r['level'] for r in D['reduction']})
    assert R.count({'level': {'$in': levels}}) == 0, "reduction rows exist at some level"
    print("unchanged:", len(same), " replaced:", sorted(code_label[c] for c in replace),
          " new:", sorted(code_label[c] for c in fresh), " new levels:", levels, flush=True)
    print("not principal:", sorted((code_label[c], r['qexp_ideal_index']) for c, r in hnf.items() if r['qexp_ideal_index'] not in (1, None)), flush=True)
    print("rational normalization only:", sorted(code_label[c] for c, r in hnf.items() if r['qexp_ideal_index'] is None), flush=True)
    print("qexp_normalization:", dict(Counter(normalization_of(r) for r in hnf.values())), flush=True)
    if dry:
        return

    # backup
    bk = {'coeffs': list(C.search({'hecke_orbit_code': {'$in': replace}}, ['hecke_orbit_code', 'qf_legendre', 'qf_tag', 'coeff'])),
          'hecke_nf': list(H.search({'qexp_prec': {'$exists': True}}, ['label', 'hecke_orbit_code'] + cols))}
    json.dump(bk, open(fname.replace('.json', '_backup.json'), 'w'), default=int)
    print("backup:", len(bk['coeffs']), "coefficient rows,", len(bk['hecke_nf']), "hecke_nf rows", flush=True)

    # rows
    n0 = (R.count(), C.count())
    for c in replace:
        C.delete({'hecke_orbit_code': c})
    if D['reduction']:
        R.insert_many(D['reduction'])
    C.insert_many([r for r in D['coeffs'] if r['hecke_orbit_code'] in set(replace + fresh)])
    print("reduction", n0[0], "->", R.count(), " coeffs", n0[1], "->", C.count(), flush=True)

    # smf_hecke_nf: the file's rows only
    fn = fname.replace('.json', '_hecke_nf.txt')
    with open(fn, 'w') as f:
        f.write("hecke_orbit_code|" + "|".join(cols) + "\n")
        f.write("bigint|integer|integer|numeric[]|numeric[]|integer|numeric[]" + ("|text" if NORM_COL in cols else "") + "\n\n")
        for r in D['hecke_nf']:
            nul = lambda x: r'\N' if x is None else str(int(x))
            f.write("%d|%d|%s|%s|%s|%s|%s" % (int(r['hecke_orbit_code']), r['qexp_prec'], nul(r['qexp_order_index']), arr(r['qexp_order_numerators']),
                                               arr(r['qexp_order_denominators']), nul(r['qexp_ideal_index']), arr(r['qexp_ideal']) if r['qexp_ideal'] else r'\N')
                    + ("|" + normalization_of(r) if NORM_COL in cols else "") + "\n")
    H.update_from_file(fn, label_col='hecke_orbit_code')

    # read back (the db omits null columns from a row: hence .get)
    for c in replace + fresh:
        new = {key(r): r['coeff'] for r in D['coeffs'] if r['hecke_orbit_code'] == c}
        got = {key(r): coeff_ints(r['coeff']) for r in C.search({'hecke_orbit_code': c}, ['hecke_orbit_code', 'qf_legendre', 'qf_tag', 'coeff'])}
        assert new == got, "orbit %s not read back" % code_label[c]
    got = {int(r['hecke_orbit_code']): r for r in H.search({'hecke_orbit_code': {'$in': list(hnf)}}, ['hecke_orbit_code'] + cols)}
    bad = [l for l, r in hnf.items() if l not in got
           or [got[l].get(k) for k in ('qexp_prec', 'qexp_order_index', 'qexp_ideal_index')] != [r['qexp_prec'], r['qexp_order_index'], r['qexp_ideal_index']]
           or ints(got[l].get('qexp_order_numerators')) != r['qexp_order_numerators']
           or flat(got[l].get('qexp_order_denominators')) != r['qexp_order_denominators']
           or ints(got[l].get('qexp_ideal')) != r['qexp_ideal']
           or (NORM_COL in cols and got[l].get(NORM_COL) != normalization_of(r))]
    bad = [code_label[c] for c in bad]
    print("orbits read back:", len(replace + fresh), " hecke_nf rows read back:", len(hnf) - len(bad), "of", len(hnf), bad, flush=True)
    assert not bad, "smf_hecke_nf rows not read back: %s" % bad


if __name__ == '__main__':
    main(sys.argv[1], '--dry' in sys.argv, '--replace' in sys.argv)
