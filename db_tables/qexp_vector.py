"""
Stage 2 of qexp_batch for vector-valued forms (weight det^k Sym^j, j > 0): the rows for
smf_qexp_reduction, smf_qexp_coeffs and the qexp_* columns of smf_hecke_nf, from normalized
eigenforms given on the whole precision box.  Nothing is written to the db.

Stage 1 (the eigenforms), from the kernels of vector_jacobi_restriction.sage:

    sage -python -m smf_lmfdb.db_tables.qexp_vector eigen OUT.json vjr_N_k_plus.json [...]

On the span of the forms of each file: T(p) for the primes p < 12 prime to N whose images are
determined on the box (Poor-Yuen, Paramodular cusp forms, Math. Comp. 84 (2015), sec. 1, carried to
Sym^2: M(T)|T(q) = M(qT) + q^(2k+j-3) M(T/q) + q^(k-2) sum_U adj(U)^T M(U^T T U / q) adj(U), U in
{[[q, iN], [0, 1]] : i mod q} u {[[1, 0], [0, q]]}), checked to preserve the span; eigenvectors of a
combination with squarefree characteristic polynomial; each matched to the one db orbit of
2.K.N.k.2.a with the same Hecke eigenvalues (an eigenvector matching none is an oldform, reported);
normalized as qexp_from_eigenforms.normalize does (content over all the components).  An eigenspace of
dimension > 1 (a newform and old forms with the same eigenvalues there) is split by a further T(q)
determined on it, first at the q || N (hecke_bad: Poor-Shurman-Yuen, arXiv:2302.00764, Lemma 4.4),
then at good q >= 7; if none splits it, it is reported and skipped.  Writes the input of stage 2.

Stage 2:

    sage -python -m smf_lmfdb.db_tables.qexp_vector PREFIX FILE.json [FILE.json ...] [--replace]

Input: JSON lists of orbits, each {'label', 'hecke_orbit_code', 'info', 'coeffs'}, where info has
level, weight [k, j], dim, prec, content_index, multiplier_index, ideal_index, order, ideal, and
coeffs maps "n,r,Nm" (the index T = [[n, r/2], [r/2, N m]], every index of the box n + m < prec
with a nonzero coefficient) to the (j + 1) x d array of the coefficient: row i the Hecke-ring
coordinates (in the basis of O') of the coefficient of x^(j - i) y^i of the polynomial P(x, y),
with rho(g) P(x, y) = det(g)^k P((x, y) g) (for j = 2, P = M11 x^2 + 2 M12 x y + M22 y^2).

As for scalar forms, a space is complete if each of its db newforms is matched by exactly one
orbit.  For each level, the classes are those of qexp_batch (reduce_signed_fast; representative
the index of least n + m, then least (n, r, m)); if the db has reduction rows for the level they
must be the same.  Every index T of the box is checked: a(T) = det(U)^k Sym^j(U^T) a(rep) with
T = U^T rep U, U from qexp_classes.class_transform.  The coefficient row of a class is a(rep),
a (j + 1) x d array; smf_qexp_coeffs.coeff is numeric[] of any dimension, and scalar rows stay 1-D.

Writes PREFIX.json in the format of qexp_batch (levels, reduction, coeffs, hecke_nf), for load_qexp.
"""
import json
import time
import os
import sys
from collections import Counter, defaultdict

from lmfdb import db

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qexp_classes import reduce_signed_fast, class_transform, act  # noqa: E402
from qexp_from_eigenforms import NUMERIC_MAX  # noqa: E402
import qexp_from_eigenforms as Q  # noqa: E402
from cypari2.handle_error import PariError  # noqa: E402
from cysignals.alarm import AlarmInterrupt  # noqa: E402
from sage.all import QQ, ZZ, Matrix, vector, NumberField, PolynomialRing, lcm, gcd, prime_range, xgcd  # noqa: E402


def box(N, prec):
    for n in range(1, prec):
        for m in range(1, prec - n):
            rmax = int((4 * N * n * m) ** 0.5) + 1
            for r in range(-rmax, rmax + 1):
                if 4 * N * n * m - r * r > 0:
                    yield (n, r, m)


def level_classes(N, prec):
    """{key: [indices]} and {key: rep}, indices (n, r, m) in the standard orientation."""
    cls = defaultdict(list)
    for t in box(N, prec):
        qf, tag, _ = reduce_signed_fast(t, N)
        cls[(tuple(int(x) for x in qf), (int(tag[0]), int(tag[1])))].append(t)
    reps = {key: min(mem, key=lambda t: (t[0] + t[2], t[0], t[1], t[2])) for key, mem in cls.items()}
    return cls, reps


def check_orbit(N, k, j, d, co, cls, reps):
    """The number of indices where a(T) != det(U)^k Sym^j(U^T) a(rep), or with no U."""
    zero = [[0] * d for _ in range(j + 1)]
    bad = 0
    for key, mem in cls.items():
        rep = reps[key]
        a_rep = co.get(rep, zero)
        for t in mem:
            U = class_transform(t, rep, N)
            if U is None or act(a_rep, U, k, j) != co.get(t, zero):
                bad += 1
    return bad


def truncated_prec(prec, keys, reps, have, N):
    """The p2 < prec such that the db's classes (have: key -> (index, qf_orbit_rep)) are exactly
    the classes of the box n + m < p2, with the same representatives and order; None if none.
    reps[key] = (n, r, m), keys in the order of the indices."""
    if not set(have) <= set(keys):
        return None
    for p2 in range(prec - 1, 1, -1):
        sub = [key for key in keys if reps[key][0] + reps[key][2] < p2]
        if set(sub) == set(have):
            ok = all(have[key] == (i, [reps[key][0], reps[key][1], N * reps[key][2]]) for i, key in enumerate(sub))
            return p2 if ok else None
    return None


def main(prefix, files, replace=False):
    orbits = [o for fn in files for o in json.load(open(fn))]
    by_space = defaultdict(list)
    for o in orbits:
        i = o['info']
        by_space[(i['level'], tuple(i['weight']))].append(o)
    status, complete = [], {}
    for (N, (k, j)), os_ in sorted(by_space.items()):
        forms = list(db.smf_newforms.search({'space_label': '2.K.%d.%d.%d.a' % (N, k, j)}, ['label', 'hecke_orbit_code', 'fricke_eigenval']))
        # every orbit must come from the kernel of its Fricke sign (fricke_of), whether or not
        # the eigen stage already filtered by it (older outputs: from the kernel file's name)
        fr = {f['hecke_orbit_code']: f['fricke_eigenval'] for f in forms}
        wrong_sign = [o['label'] for o in os_
                      if fricke_of(o['info'].get('jr_eps', file_eps(o['info'].get('file', ''))), k) not in (None, fr.get(o['hecke_orbit_code']))]
        matched = Counter(o['hecke_orbit_code'] for o in os_)
        no_nf = [f['label'] for f in forms if not db.smf_hecke_nf.exists({'hecke_orbit_code': f['hecke_orbit_code']})]
        missing = [f['label'] for f in forms if f['hecke_orbit_code'] not in matched and f['label'] not in no_nf]
        dup = [c for c, n in matched.items() if n > 1]
        precs = sorted({o['info']['prec'] for o in os_})
        st = {'level': N, 'weight': [k, j], 'db_newforms': len(forms), 'orbits': len(os_), 'missing': missing, 'no_hecke_nf': no_nf,
              'duplicates': dup, 'precs': precs, 'wrong_fricke_sign': wrong_sign,
              'not_unit_content': [[o['label'], o['info'].get('multiplier_index'), o['info'].get('ideal_index')]
                                   for o in os_ if o['info']['content_index'] != 1],
              # for the loader and the site: normalizations that rest on GRH (class group and units
              # by bnfinit, not certified), and those that fell back to the rational scaling
              'grh_conditional': [o['label'] for o in os_ if o['info'].get('conditional') == 'GRH'],
              'rational_only': [[o['label'], o['info'].get('reason')] for o in os_ if o['info'].get('normalization') == 'rational']}
        if len(forms) == len(no_nf):
            st['status'] = 'no db newforms with smf_hecke_nf'
        elif missing or dup or wrong_sign or len(precs) != 1:
            st['status'] = 'incomplete' if missing else 'problem'
        else:
            st['status'] = 'complete'
            complete[(N, k, j)] = os_
        status.append(st)
        print(json.dumps(st), flush=True)

    red_lines, coeff_lines, hecke_nf, summary = [], [], [], []
    for N in sorted({N for N, _, _ in complete}):
        spaces = {(k, j): os_ for (M, k, j), os_ in complete.items() if M == N}
        prec = {o['info']['prec'] for os_ in spaces.values() for o in os_}
        lsum = {'level': N, 'weights': sorted(spaces)}
        if len(prec) != 1:
            lsum['error'] = 'precisions %s' % sorted(prec)
            summary.append(lsum)
            continue
        prec = prec.pop()
        cls, reps = level_classes(N, prec)
        disc = lambda key: 4 * N * reps[key][0] * reps[key][2] - reps[key][1]**2
        keys = sorted(reps, key=lambda key: (disc(key), key))
        rows = [{'level': N, 'family': 'K', 'index': i, 'is_minimal': True, 'qf_legendre': list(key[0]),
                 'qf_tag': list(key[1]), 'qf_orbit_rep': [reps[key][0], reps[key][1], N * reps[key][2]]}
                for i, key in enumerate(keys)]
        have = {(tuple(r['qf_legendre']), tuple(r['qf_tag'])): (r['index'], r['qf_orbit_rep'])
                for r in db.smf_qexp_reduction.search({'level': N, 'family': 'K'}, ['qf_legendre', 'qf_tag', 'index', 'qf_orbit_rep'])}
        if have:
            mine = {(tuple(r['qf_legendre']), tuple(r['qf_tag'])): (r['index'], r['qf_orbit_rep']) for r in rows}
            if mine != have:
                # as qexp_batch: the db's classes may be those of a smaller box n + m < p2 (an earlier
                # weight loaded at a lower precision); then keep only those, and record p2 as qexp_prec
                p2 = truncated_prec(prec, keys, reps, have, N)
                if p2 is None:
                    lsum['error'] = 'the db has other classes at this level (%d rows, %d here)' % (len(have), len(mine))
                    summary.append(lsum)
                    print(json.dumps(lsum), flush=True)
                    continue
                keys = [key for key in keys if key in have]
                lsum['truncated_to_prec'] = p2
            lsum['reduction'] = 'already in the db'
        else:
            lsum['reduction'] = len(rows)
        lines, bad = [], {}
        for (k, j), os_ in sorted(spaces.items()):
            for o in os_:
                d = o['info']['dim']
                co = {}
                for s, v in o['coeffs'].items():
                    n, r, Nm = map(int, s.split(','))
                    assert Nm % N == 0 and n + Nm // N < prec, (o['label'], s)
                    assert len(v) == j + 1 and all(len(row) == d for row in v), (o['label'], s)
                    co[(n, r, Nm // N)] = [[int(x) for x in row] for row in v]
                nb = check_orbit(N, k, j, d, co, cls, reps)
                if nb:
                    bad[o['label']] = nb
                    continue
                code = o['hecke_orbit_code']
                if db.smf_qexp_coeffs.exists({'hecke_orbit_code': code}):
                    lsum.setdefault('already_in_db', []).append(code)
                    if not replace:
                        continue
                zero = [[0] * d for _ in range(j + 1)]
                for key in keys:
                    # a row for every class, zero or not (as qexp_batch): fill_qexp_short reads
                    # the presence of a class as "known"
                    c = co.get(reps[key], zero)
                    assert all(abs(x) < NUMERIC_MAX for row in c for x in row), "numeric overflow"
                    lines.append({'hecke_orbit_code': code, 'qf_legendre': list(key[0]), 'qf_tag': list(key[1]), 'coeff': c})
        if bad:
            lsum['error'] = 'a(T) != rho(U) a(rep) at %s' % bad
            summary.append(lsum)
            print(json.dumps(lsum), flush=True)
            continue
        if not have:
            red_lines += rows
        coeff_lines += lines
        lsum['coeff_rows'] = len(lines)
        summary.append(lsum)
        print(json.dumps(lsum), flush=True)
        for (k, j), os_ in sorted(spaces.items()):
            for o in os_:
                i = o['info']
                h = db.smf_hecke_nf.lucky({'hecke_orbit_code': o['hecke_orbit_code']},
                                          ['label', 'hecke_ring_numerators', 'hecke_ring_denominators', 'field_poly'])
                if i.get('order'):
                    nums, dens = i['order']
                elif len(h['field_poly']) == 2:
                    nums, dens = [[1]], [1]
                else:
                    nums, dens = h['hecke_ring_numerators'], h['hecke_ring_denominators']
                hecke_nf.append({'label': h['label'], 'qexp_prec': int(lsum.get('truncated_to_prec', prec)), 'qexp_order_index': None if i.get('normalization') == 'rational' else int(i.get('multiplier_index', 1)),
                                 'qexp_order_numerators': [[int(x) for x in v] for v in nums],
                                 'qexp_order_denominators': [int(x) for x in dens],
                                 'qexp_ideal_index': None if i.get('normalization') == 'rational' else int(i.get('ideal_index', 1)), 'qexp_ideal': i.get('ideal'),
                                 'qexp_normalization': Q.qexp_normalization(i, len(h['field_poly']) - 1),
                                 'hecke_orbit_code': int(o['hecke_orbit_code'])})
    json.dump({'spaces': status, 'levels': summary}, open(prefix + '_spaces.json', 'w'), indent=1)
    json.dump({'levels': summary, 'reduction': red_lines, 'coeffs': coeff_lines, 'hecke_nf': hecke_nf}, open(prefix + '.json', 'w'))
    print(json.dumps(Counter(s['status'] for s in status)))
    print("levels with errors: %s" % sorted(s['level'] for s in summary if 'error' in s))
    print("wrote %s.json: %d reduction rows, %d coefficient rows, %d hecke_nf rows" % (prefix, len(red_lines), len(coeff_lines), len(hecke_nf)))


# the box of vector_jacobi_restriction.sage, and j (Sym^2 only there)
P = int(os.environ.get("QEXP_VJR_P", "16"))     # the box n + m < P of vector_jacobi_restriction (VJR_P there)
J = 2


def load(fn):
    D = json.load(open(fn))
    N = D["N"]
    forms = []
    for f in D["forms"]:
        g = {}
        for key, v in f.items():
            n, r, m = map(int, key.split(','))
            v = [QQ(0) if x in ('0.0', '-0.0') else QQ(x) for x in v]
            g[(n, r, m)] = Matrix(QQ, [[v[0], v[1]], [v[1], v[2]]])
        forms.append(g)
    return N, D["k"], forms, D.get("eps")


def fricke_of(eps, k):
    """The Fricke eigenvalue (smf_newforms.fricke_eigenval) of the forms in a
    vector_jacobi_restriction kernel of sign eps: eps for k even, -eps for k odd (the same
    convention as the scalar jacobi_restriction; checked on every (3,2), (4,2) and (5,2) orbit).
    None if eps is unknown."""
    if eps is None:
        return None
    return int(eps) if k % 2 == 0 else -int(eps)


def file_eps(fn):
    """The sign eps of a kernel file, from its name (vjr_N_k_plus.json / _minus.json)."""
    return 1 if fn.endswith('plus.json') else -1 if fn.endswith('minus.json') else None


def coeff(g, T, N, R=QQ):
    if T[0, 0] not in ZZ or 2 * T[0, 1] not in ZZ or T[1, 1] not in ZZ or ZZ(T[1, 1]) % N:
        return Matrix(R, 2, 2)
    n, r, m = ZZ(T[0, 0]), ZZ(2 * T[0, 1]), ZZ(T[1, 1]) // N
    if T.det() <= 0 or n <= 0 or m <= 0:
        return Matrix(R, 2, 2)
    if n + m >= P:
        return None
    return g.get((n, r, m), Matrix(R, 2, 2))


def hecke(q, g, t, N, k, R=QQ):
    n, r, m = t
    T = Matrix(QQ, [[n, QQ(r) / 2], [QQ(r) / 2, N * m]])
    a, b = coeff(g, q * T, N, R), coeff(g, T / q, N, R)
    if a is None or b is None:
        return None
    s = a + q**(2 * k + J - 3) * b
    for U in [Matrix(ZZ, [[q, i * N], [0, 1]]) for i in range(q)] + [Matrix(ZZ, [[1, 0], [0, q]])]:
        x = coeff(g, U.transpose() * T * U / q, N, R)
        if x is None:
            return None
        A = U.adjugate()
        s += q**(k - 2) * A.transpose() * x * A
    return s


_REPS = {}


def coeff_cls(g, T, N, k, R=QQ):
    """M(T) for any index: from the box (coeff), or through its class, M(T) = det(U)^k U^T M(rep) U
    with T = U^T rep U and rep the representative in the box (qexp_classes.class_transform); None if
    the class has no index in the box."""
    x = coeff(g, T, N, R)
    if x is not None:
        return x
    n, r, m = int(T[0, 0]), int(2 * T[0, 1]), int(T[1, 1]) // N
    if N not in _REPS:
        _REPS[N] = level_classes(N, P)[1]
    qf, tag, _ = reduce_signed_fast((n, r, m), N)
    rep = _REPS[N].get((tuple(int(z) for z in qf), (int(tag[0]), int(tag[1]))))
    if rep is None:
        return None
    U = Matrix(QQ, class_transform((n, r, m), rep, N))
    return U.det()**k * U.transpose() * g.get(rep, Matrix(R, 2, 2)) * U


def hecke_bad(q, g, t, N, k, R=QQ):
    """(T(q) g)(t) for q || N: Lemma 4.4 of Poor-Shurman-Yuen, arXiv:2302.00764 (as
    qexp_from_eigenforms._bad_images), carried to Sym^2 as hecke does,
        M(T)|T(q) = M(qT) + q^(k-2) sum_x adj(U)^T M(T[U] / q) adj(U), U = [[1, 0], [-x, q]]
                  + q^(k-2) sum_y adj(U)^T M(T[U] / q) adj(U), U = [[q, N M y], [0, 1]]
                  + q^(2k+j-3) M(T / q) + q^(k-3) e adj(U)^T M(T[U] / q) adj(U), U = [[a q, N], [c, q]],
    T[U] = U^T T U, M = (N/q)^(-1) mod q, a q - c N/q = 1, e = q - 1 if q | r and -1 otherwise.
    Most images leave the box: they are read through their classes (coeff_cls).  Checked at level
    70, weight (4, 2): T(2), T(5), T(7) give the db's lambda_2, lambda_5, lambda_7 of 2.K.70.4.2.a.a,
    .b and .c, and make the level-raised old form an eigenvector (level_raise)."""
    n, r, m = t
    T = Matrix(QQ, [[n, QQ(r) / 2], [QQ(r) / 2, N * m]])
    M = ZZ(N // q).inverse_mod(q)
    _, a, c = xgcd(ZZ(q), ZZ(N // q))
    c = -c
    s = coeff_cls(g, q * T, N, k, R)
    b = coeff_cls(g, T / q, N, k, R)
    if s is None or b is None:
        return None
    s = s + q**(2 * k + J - 3) * b
    terms = [(QQ(q)**(k - 2), Matrix(ZZ, [[1, 0], [-x, q]])) for x in range(q)]
    terms += [(QQ(q)**(k - 2), Matrix(ZZ, [[q, N * M * y], [0, 1]])) for y in range(q)]
    terms.append((((q - 1) if r % q == 0 else -1) * QQ(q)**(k - 3), Matrix(ZZ, [[a * q, N], [c, q]])))
    for w, U in terms:
        x = coeff_cls(g, U.transpose() * T * U / q, N, k, R)
        if x is None:
            return None
        A = U.adjugate()
        s += w * A.transpose() * x * A
    return s


def hecke_any(q, g, t, N, k, R=QQ):
    """T(q) at a good q (hecke) or at q || N (hecke_bad); q^2 | N is not implemented."""
    if N % q:
        return hecke(q, g, t, N, k, R)
    assert N % (q * q), "T(%d) at level %d: q^2 | N is not implemented" % (q, N)
    return hecke_bad(q, g, t, N, k, R)


def level_raise(G, p, N, k):
    """The old form at level p N (p prime to N) from the level-N form G (both {(n, r, m): M(T)}, the
    level-pN box from that of G): Roberts-Schmidt theta, through the Jacobi operator V_p on the
    Fourier-Jacobi coefficients (as weilrep's ParamodularForm.level_raising_operator_1),
        M'(n, r, m) = A^T M_G(p n, r, m) A + p^(k+j-1) M_G(n/p, r/p, m),  A = diag(1, p),
    the second term only if p | n and p | r (the factors from det^k Sym^j of diag(p, 1) and the sum
    over b mod p of V_p).  At level 70, weight (4, 2), from 2.K.35.4.2.a.c: in the span of the
    lambda_3 = -19 eigenspaces of both Fricke signs at the 5375 indices of the box with p n + m < 16;
    its Fricke +1 part is the old form sharing lambda_3 = -19 with 2.K.70.4.2.a.b.
    Indices where M_G(p n, r, m) is outside G's box are left out."""
    Ad = Matrix(QQ, [[1, 0], [0, p]])
    Z = Matrix(QQ, 2, 2)
    out = {}
    for (n, r, m) in box(p * N, P):
        if p * n + m >= P:
            continue
        x = Ad.transpose() * G.get((p * n, r, m), Z) * Ad
        if n % p == 0 and r % p == 0:
            x = x + p**(k + J - 1) * G.get((n // p, r // p, m), Z)
        if x != Z:
            out[(n, r, m)] = x
    return out


def vec(M):
    return [M[0, 0], M[0, 1], M[1, 1]]


def hecke_matrix(q, forms, N, k):
    """A with (form_i)|T(q) = sum_j A[i, j] form_j on every index whose images are known (good q:
    in the box; q || N: in a class of the box)."""
    idx = sorted(set().union(*[set(g) for g in forms]))
    good = []
    for t in idx:
        hs = [hecke_any(q, g, t, N, k) for g in forms]
        if all(h is not None for h in hs):
            good.append((t, hs))
    X = Matrix(QQ, [sum([vec(g.get(t, Matrix(QQ, 2, 2))) for t, _ in good], []) for g in forms])
    Y = Matrix(QQ, [sum([vec(hs[i]) for _, hs in good], []) for i in range(len(forms))])
    assert X.rank() == len(forms), "forms dependent on the %d usable indices for T(%d)" % (len(good), q)
    A = X.solve_left(Y)
    assert Y == A * X, "T(%d) does not preserve the span" % q
    return A, len(good)


def match(N, k, K, lam, fricke=None):
    hits = []
    deg = 1 if K is QQ else K.degree()
    q = {'space_label': '2.K.%d.%d.%d.a' % (N, k, J), 'dim': deg}
    if fricke is not None:
        # only orbits with the Fricke sign of the kernel: one eigenvalue alone (one usable prime
        # at a composite level) can match an old form of the other sign (2.K.70.4.2.a.b)
        q['fricke_eigenval'] = fricke
    for f in db.smf_newforms.search(q, ['label', 'hecke_orbit_code', 'field_disc_factorization']):
        h = db.smf_hecke_nf.lucky({'hecke_orbit_code': f['hecke_orbit_code']})
        if h is None:
            continue
        # as qexp_from_eigenforms.normalize: the maximal order from the stored discriminant
        # factorization (nfinit would factor the polynomial discriminant, which can take days:
        # 2.K.87.4.2.a), and the class group and units under GRH within BNF_BUDGET (else the
        # rational scaling); a plain NumberField would let Sage factor and certify instead
        Kd = Q.hecke_field(h['field_poly'], f.get('field_disc_factorization'))
        B = Q.ring_basis(h, Kd)
        el = (lambda v: QQ(v[0])) if Kd is QQ else (lambda v: Kd(list(vector(QQ, v) * B)))
        Ps = prime_range(100)
        lamd = {p: el(h['lambda_p'][Ps.index(p)]) for p in lam}
        s = Q.embedding(K, Kd, lam, lamd)
        if s is not None:
            hits.append((f, h, Kd, B, s))
    assert len(hits) <= 1, "level %d weight (%d, %d): %d db orbits match" % (N, k, J, len(hits))
    return hits[0] if hits else None


def normalize_vec(d, K, f, h, Kd, B, s):
    """The scalar normalization of Q.normalize, on the dict d keyed (n, r, N m, component)."""
    Bi = B.inverse()
    raw = {m: Q.coordinates(c, Kd, B, Bi, s) for m, c in d.items() if c != 0}
    L = lcm([x.denominator() for v in raw.values() for x in v])
    G = gcd([ZZ(x * L) for v in raw.values() for x in v])
    co = {m: [ZZ(x * L / G) for x in v] for m, v in raw.items()}
    first = min(co, key=lambda m: (4 * m[0] * m[2] - m[1]**2, m))
    if next(x for x in co[first] if x) < 0:
        co = {m: [-x for x in v] for m, v in co.items()}
    idx = Q.content_index(list(co.values()), Kd, B)
    order = {'multiplier_index': 1, 'order': None, 'generator_found': True, 'ideal_index': 1, 'ideal': None}
    co_rat = co
    try:
        if getattr(Kd, '_qexp_rational_only', False):
            raise Q.BnfUnavailable('the maximal order of the Hecke field is not known')
        if ORBIT_BUDGET:
            co, order = _ideal_in_child(co, idx, Kd, B, Bi, first, order)
        else:
            co, order = _normalize_vec_ideal(co, idx, Kd, B, Bi, first, order)
            if hasattr(Kd, '_pari_bnf'):
                # the class group and units were used: bnfinit without bnfcertify, so the
                # normalization is conditional on GRH
                order['conditional'] = 'GRH'
    except (Q.BnfUnavailable, Q.UnitWalkTooLong, OrbitBudget, PariError, AlarmInterrupt) as e:
        reason = str(e) if isinstance(e, (Q.BnfUnavailable, Q.UnitWalkTooLong, OrbitBudget)) else _fallback_reason(e)
        if reason is None:
            raise
        # as qexp_from_eigenforms.normalize: only the rational scaling (unique up to sign)
        co = co_rat
        order = {'multiplier_index': None, 'order': None, 'generator_found': None, 'ideal_index': None,
                 'ideal': None, 'normalization': 'rational', 'reason': reason}
    return co, int(idx), order


def _fallback_reason(e):
    """Why the orbit falls back to the rational scaling after the exception e of the ideal
    normalization, or None if e is a genuine error: the PARI stack ran out at its maximum size
    (e_STACK), or a PARI step ran out of its own time (GENERATOR_TIMEOUT)."""
    if isinstance(e, PariError) and e.errnum() == 17:
        return 'PARI stack overflow: %s' % e
    if isinstance(e, AlarmInterrupt):
        return 'a PARI step (the generator, GENERATOR_TIMEOUT) ran out of time'
    return None


# QEXP_ORBIT_BUDGET seconds (0: none) for the whole ideal normalization of one orbit (nfinit, the
# class group, the generator, the unit reduction): it runs in a forked child, killed when the budget
# runs out, and the orbit falls back to the rational scaling.  PARI's own steps have their timeouts
# (BNF_BUDGET, GENERATOR_TIMEOUT), but not all of them (famat_logs, compact_generator).
ORBIT_BUDGET = int(os.environ.get('QEXP_ORBIT_BUDGET', '0'))


class OrbitBudget(Exception):
    """The ideal normalization of an orbit did not finish within QEXP_ORBIT_BUDGET seconds."""


def _ideal_in_child(co, idx, Kd, B, Bi, first, order):
    import multiprocessing as mp
    ctx = mp.get_context('fork')
    rd, wr = ctx.Pipe(duplex=False)

    def child():
        try:
            c, o = _normalize_vec_ideal(co, idx, Kd, B, Bi, first, order)
            if hasattr(Kd, '_pari_bnf'):
                o['conditional'] = 'GRH'
            o = dict(o)
            if o.get('order'):
                o['order'] = [[[int(x) for x in v] for v in o['order'][0]], [int(x) for x in o['order'][1]]]
            if o.get('ideal'):
                o['ideal'] = [[int(x) for x in v] for v in o['ideal']]
            wr.send(('ok', {m: [int(x) for x in v] for m, v in c.items()}, o))
        except (Q.BnfUnavailable, Q.UnitWalkTooLong) as e:
            wr.send(('fallback', str(e), None))
        except (PariError, AlarmInterrupt) as e:
            reason = _fallback_reason(e)
            wr.send(('fallback', reason, None) if reason else ('error', repr(e), None))
        except BaseException as e:
            wr.send(('error', repr(e), None))
        finally:
            wr.close()

    p = ctx.Process(target=child)
    t0 = time.time()
    p.start()
    wr.close()
    if not rd.poll(ORBIT_BUDGET):
        p.kill()
        p.join()
        msg = 'the ideal normalization did not finish within %d s' % ORBIT_BUDGET
        # killed before the class group was saved: record it as BNF_BUDGET does, so that the
        # later orbits over this field and the reruns decide the same way without bnfinit
        fn = Q._bnf_file(Kd) if Kd is not QQ else None
        if fn and not os.path.exists(fn) and not os.path.exists(fn + '.timeout'):
            with open(fn + '.timeout', 'w') as fh:
                fh.write(msg + ' (class group not saved)\n')
        raise OrbitBudget(msg)
    try:
        status, a, b = rd.recv()
    except EOFError:            # the child died without a word (killed, e.g. out of memory)
        p.join()
        raise OrbitBudget('the ideal normalization died (exit code %s)' % p.exitcode)
    p.join()
    print(json.dumps({'ideal normalization': status, 'seconds': round(time.time() - t0)}), flush=True)
    if status == 'fallback':
        raise Q.BnfUnavailable(a)
    if status == 'error':
        raise RuntimeError('ideal normalization failed: ' + a)
    return {m: [ZZ(x) for x in v] for m, v in a.items()}, b


def _normalize_vec_ideal(co, idx, Kd, B, Bi, first, order):
    if idx == 1 and Kd is not QQ:
        elt = lambda v: Kd(list(vector(QQ, v) * B))
        hco = lambda y: vector(QQ, list(y)) * Bi
        coords = lambda a: {m: [ZZ(x) for x in hco(elt(v) / a)] for m, v in co.items()}
        al = Q.smallest(Kd(1), Q.unit_reduce(Kd(1), [elt(v) for v in co.values()], hco, True), coords)
        co = coords(al)
        if next(x for x in co[first] if x) < 0:
            co = {m: [-x for x in v] for m, v in co.items()}
    if idx != 1:
        co, order = Q.normalize_order(co, Kd, B, Bi)
        if next(x for x in co[first] if x) < 0:
            co = {m: [-x for x in v] for m, v in co.items()}
    return co, order


def eigenforms(N, k, forms, fricke=None):
    """Eigenvectors of the first two Hecke operators T(p), p prime to N, on the span of the forms.
    Eigenspaces of dimension > 1 (old forms with equal eigenvalues away from N) are returned as None."""
    As = {}
    used = []
    for p in [p for p in prime_range(12) if N % p]:
        try:
            As[p], u = hecke_matrix(p, forms, N, k)      # needs the forms independent on the indices T with pT in the box
            used.append((int(p), int(u)))
        except AssertionError as e:
            if 'preserve' in str(e):
                raise
    ps = sorted(As)
    if not ps:
        # no T(p), p < 12, determined on the whole span (composite levels with many old forms): for
        # each db orbit, the forms f of the span with T(p) f = lambda_p f wherever T(p) f is determined
        return eigenforms_from_db(N, k, forms, fricke=fricke), used
    for c in [0, 1, -1, 2, 3]:
        T = As[ps[0]] + c * As[ps[1]] if len(ps) > 1 and c else As[ps[0]]
        cp = T.charpoly()
        if all(e == 1 for _, e in cp.factor()) or c == 3:
            break
    out = []
    for fac, e in cp.factor():
        if fac.degree() > Q.MAX_RING_DEGREE:      # no smf_hecke_nf row can match
            out.append((None, {'charpoly factor degree': int(fac.degree()), 'skipped': 'degree > %d' % Q.MAX_RING_DEGREE}, None))
            continue
        K = QQ if fac.degree() == 1 else NumberField(fac, 'b')
        a = -fac[0] if fac.degree() == 1 else K.gen()
        Ker = (T.change_ring(K) - a).transpose().right_kernel()
        if Ker.dimension() != 1:
            # a rational eigenvalue of multiplicity > 1: split the eigenspace with a T(q) determined on
            # it alone (q > 11: the images of the few forms of the subspace may be independent on the
            # indices where T(q) is known, though those of the whole span are not); e.g. 2.K.55.4.2.a.e,
            # quadratic with rational lambda_2, lambda_3
            split = _split_eigenspace(N, k, forms, Ker, K) if K is QQ else []
            if not split:
                out.append((None, {'charpoly factor': str(fac), 'eigenspace dim': int(Ker.dimension())}, None))
            for K2, cvec, extra in split:
                out.append(_eigenform(N, K2, cvec, As, forms, extra))
            continue
        out.append(_eigenform(N, K, Ker.basis()[0], As, forms, {}))
    return out, used


def eigenforms_from_db(N, k, forms, primes=(2, 3, 5, 7, 11, 13, 17, 19, 23), fricke=None):
    """As qexp_from_eigenforms.eigenforms_from_db (good primes only): for each db orbit with an
    smf_hecke_nf row, the kernel of T(p) - lambda_p on the span (over the Hecke field), on the indices
    where T(p) of every form is determined; an eigenform if it is a line."""
    out = []
    idx = sorted(set().union(*[set(g) for g in forms]))
    Ps = prime_range(100)
    images = {}
    q = {'space_label': '2.K.%d.%d.%d.a' % (N, k, J)}
    if fricke is not None:
        # a db orbit of the other Fricke sign is not in this kernel: with few equations, a line
        # of the kernel would be spurious (2.K.78.4.2.a.b, 2.K.106.4.2.a.a in the plus kernels)
        q['fricke_eigenval'] = fricke
    for f in db.smf_newforms.search(q, ['label', 'hecke_orbit_code']):
        h = db.smf_hecke_nf.lucky({'hecke_orbit_code': f['hecke_orbit_code']})
        if h is None:
            continue
        x = PolynomialRing(QQ, 'x')([QQ(c) for c in h['field_poly']])
        Kd = QQ if x.degree() == 1 else NumberField(x, 'a')
        B = Q.ring_basis(h, Kd)
        el = (lambda v: QQ(v[0])) if Kd is QQ else (lambda v: Kd(list(vector(QQ, v) * B)))
        rows, lam, ker = [], {}, None
        for p in [p for p in primes if N % p]:
            if p not in images:
                good = []
                for t in idx:
                    hs = [hecke(p, g, t, N, k) for g in forms]
                    if all(z is not None for z in hs):
                        good.append((t, hs))
                images[p] = good
            if not images[p]:
                continue
            lam[p] = el(h['lambda_p'][Ps.index(p)])
            for t, hs in images[p]:
                for comp in range(3):
                    rows.append([vec(hs[i])[comp] - lam[p] * vec(forms[i].get(t, Matrix(QQ, 2, 2)))[comp] for i in range(len(forms))])
            ker = Matrix(Kd, rows).right_kernel().basis()
            if len(ker) <= 1:
                break
        if ker is None or len(ker) != 1:
            print(json.dumps({'db orbit': f['label'], 'db kernel': None if ker is None else len(ker)}), flush=True)
            continue
        out.append(_eigenform(N, Kd, ker[0], {}, forms, lam))
    return out


def _split_eigenspace(N, k, forms, Ker, K, primes=(7, 11, 13, 17, 19, 23)):
    """[(K2, cvec, {q: lambda_q})]: the eigenvectors (coordinates on forms) of a T(q) determined on the
    subspace Ker, for the first q that is determined there and not scalar: first the q || N (hecke_bad;
    their images are read through the classes, so they are determined where a good q >= 7 is not:
    2.K.70.4.2.a.b and the old form from 2.K.35.4.2.a.c, both lambda_3 = -19 and Fricke +1, are
    split by T(2)), then the good q in primes.  An eigenvector is kept only if it matches a db orbit
    on every eigenvalue found (match), so an old form is still reported as one."""
    V = Ker.basis_matrix()
    sub = [{t: sum((V[j, i] * forms[i][t] for i in range(len(forms)) if V[j, i] and t in forms[i]), Matrix(QQ, 2, 2))
            for t in set().union(*[set(forms[i]) for i in range(len(forms)) if V[j, i]])} for j in range(V.nrows())]
    bad = [q for q in prime_range(N + 1) if N % q == 0 and N % (q * q)]
    for q in bad + [q for q in primes if N % q]:
        try:
            Aq, u = hecke_matrix(q, sub, N, k)
        except AssertionError:
            continue
        if Aq == Aq[0, 0] * Aq.parent().identity_matrix():
            continue
        res = []
        for g, e in Aq.charpoly().factor():
            if e != 1 or g.degree() > Q.MAX_RING_DEGREE:
                continue
            K2 = QQ if g.degree() == 1 else NumberField(g, 'c')
            th = -g[0] if g.degree() == 1 else K2.gen()
            w = (Aq.change_ring(K2) - th).transpose().right_kernel().basis()[0]
            res.append((K2, w * V.change_ring(K2), {q: th}))
        return res
    return []


def _eigenform(N, K, cvec, As, forms, extra):
    """(K, lambda, F) for the eigenvector cvec (coordinates on forms, over K)."""
    lam = dict(extra)
    for q, Aq in As.items():
        img = cvec * Aq.change_ring(K)
        i = next(i for i, x in enumerate(cvec) if x)
        lq = img[i] / cvec[i]
        assert img == lq * cvec
        lam[q] = lq
    F = {}
    for t in set().union(*[set(g) for g in forms]):
        M = sum(cvec[i] * forms[i].get(t, Matrix(QQ, 2, 2)).change_ring(K) for i in range(len(forms)))
        n, r, m = t
        for comp, x in enumerate([M[0, 0], 2 * M[0, 1], M[1, 1]]):
            F[(n, r, N * m, comp)] = x
    return (K, lam, F)


def eigen(outname, files):
    """Normalized eigenforms of the vector_jacobi_restriction kernels in files, written to outname."""
    res = []
    for fn in files:
        N, k, forms, eps = load(fn)
        fricke = fricke_of(eps if eps is not None else file_eps(fn), k)
        efs, used = eigenforms(N, k, forms, fricke=fricke)
        for K, lam, F in efs:
            if K is None:
                print(json.dumps({'file': fn, 'skipped': lam}), flush=True)
                continue
            hit = match(N, k, K, lam, fricke=fricke)
            if hit is None:     # an old form: its eigenvalues are those of a newform of lower level
                print(json.dumps({'file': fn, 'no newform match (old?)': {str(p): str(v) for p, v in lam.items()}}), flush=True)
                continue
            f, h, Kd, B, s = hit
            co, idx, order = normalize_vec(F, K, f, h, Kd, B, s)
            info = {'file': fn, 'label': f['label'], 'level': N, 'weight': [k, J], 'dim': B.nrows(),
                    'jr_eps': eps if eps is not None else file_eps(fn), 'fricke': fricke,
                    'lambda': {str(p): str(v) for p, v in lam.items()}, 'usable_indices': used,
                    'nonzero': len(co), 'content_index': idx,
                    'max_abs': int(max(abs(x) for v in co.values() for x in v))}
            info.update({a: b for a, b in order.items() if a in ('multiplier_index', 'generator_found', 'ideal_index', 'least_ideals', 'normalization', 'reason', 'conditional')})
            info['prec'] = P
            # for smf_hecke_nf: the basis of O' (None: O' = H) and the ideal J (None: principal), as in qexp_batch
            info['order'] = [[[int(x) for x in v] for v in order['order'][0]], [int(x) for x in order['order'][1]]] if order.get('order') else None
            info['ideal'] = [[int(x) for x in v] for v in order['ideal']] if order.get('ideal') else None
            print(json.dumps(info), flush=True)
            # one entry per index: the (j + 1) x d array of components
            byidx = {}
            for (n, r, Nm, comp), v in co.items():
                byidx.setdefault((n, r, Nm), [[0] * B.nrows() for _ in range(J + 1)])[comp] = [int(x) for x in v]
            res.append({'label': f['label'], 'hecke_orbit_code': f['hecke_orbit_code'], 'info': info,
                        'coeffs': {'%d,%d,%d' % t: v for t, v in sorted(byidx.items())}})
    json.dump(res, open(outname, 'w'))
    print("wrote", outname, len(res), "orbits")


if __name__ == '__main__':
    if sys.argv[1] == 'eigen':
        eigen(sys.argv[2], sys.argv[3:])
    else:
        args = [a for a in sys.argv[1:] if a != '--replace']
        main(args[0], args[1:], replace='--replace' in sys.argv)
