"""
Fourier coefficients of paramodular eigenforms for smf_qexp_coeffs and smf_qexp_reduction,
from Brandon Williams' eigenform files (Eigenforms_Weight{k}/level_{N}_weight_{k}_label_{i}.txt).

A file gives the Hecke field Q(b) of the eigenform and its Fourier expansion
    sum a(n, r, m) q^n r^r s^m + O(q, s)^prec,
where a(n, r, m) is the coefficient at the index [[N n, r/2], [r/2, m]], i.e. at the binary
quadratic form m x^2 + r x y + N n y^2.  For each file this script

  1. computes T(p) for the good p in (2, 3, 5) on the expansion (the action of
     Paramodular_Qexp/HeckeOperator), at every index where it is determined, checks that the
     expansion is an eigenvector there and reads off lambda_p in Q(b).  Not every file is an
     eigenform (some are a basis of an eigenspace of T(2), or a list of expansions spanning an
     orbit): space_eigenforms takes the span of all the files of a space instead and
     diagonalizes T(2), T(3), T(5) on it;
  2. finds the newform orbit of the db with the same dimension and an embedding of Q(b) into its
     Hecke field taking these lambda_p to the stored ones (exactly one orbit must match);
  3. writes every coefficient in the integral basis of the Hecke ring H of that orbit,
     normalized: scaled by a rational number so that the coordinates are coprime integers, then
     so that the coefficients generate c O', where O' = {x : x I in I} is the multiplier ring of
     the H-module I they generate (an order containing H) and c the least positive integer with
     c O' in H (normalize_order).  If O' = H, this is unit content (the coefficients generate H;
     the convention of Poor-Yuen and Poor-Shurman-Yuen), which most orbits reach; in some O' is
     larger than H at 2, and then unit content is impossible.  The scaling is unique up to a
     unit of O'; the first nonzero coordinate at the index of least discriminant is made
     positive.  [H : I], [O' : H] and c are reported;
  4. reduces the indices with fourier_tables.legendre_reduce to (qf_legendre, qf_tag, det), and
     checks that det^k a(T) is constant on each class (a(u^T T u) = det(u)^k a(T)).

For each level it writes the classes (smf_qexp_reduction: the representative is the index of
least n + m in the class, then the least (m, r, n); classes sorted by discriminant) and for each
orbit the coefficient at the representative (smf_qexp_coeffs).  Nothing is written to the db.

    sage -python -m smf_lmfdb.db_tables.qexp_from_eigenforms OUTPREFIX FILE [FILE ...]

Normalization rule: by the ideal of the coefficients (step 3) when the maximal order of the Hecke
field is known and PARI computes its class group and units under GRH within QEXP_BNF_BUDGET seconds
(default 86400); otherwise only the rational scaling, which determines the form up to sign
(qexp_order_index and qexp_ideal_index NULL).  The class group is computed once per field and kept
in QEXP_BNF_DIR (with a marker when the budget ran out), so every run decides the same way; it can
be computed ahead of the runs:

    QEXP_BNF_DIR=DIR sage -python -m smf_lmfdb.db_tables.qexp_from_eigenforms bnf LABEL [LABEL ...]
"""
import json
import os

import numpy
import re
import sys
from collections import Counter, defaultdict

from sage.all import (QQ, ZZ, prod, PolynomialRing, NumberField, LaurentPolynomialRing, Matrix, vector,
                      sage_eval, lcm, gcd, prime_range, MatrixSpace, BinaryQF, pari)
from cypari2.handle_error import PariError
from cysignals.alarm import alarm, cancel_alarm, AlarmInterrupt
from lmfdb import db

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourier_tables import legendre_reduce  # noqa: E402
from qexp_classes import P1N_lex_minimize, _gauss, reduce_signed_fast  # noqa: E402,F401
import nfker  # noqa: E402
import tpn  # noqa: E402

CHECK_TAGS = os.environ.get('CHECK_TAGS') == '1'

# Atkin-Lehner in odd weight (QEXP_ODD_AL=1): a(t[V^T] / p) = eps_p a(t) with the db sign, as in
# even weight (det V = p > 0, so no (-1)^k enters).  Checked in weight 5 at the prime levels 101
# and 131 (AL_N determined on the whole span, an involution, eigenspaces of dimensions 6 / 60
# and 14 / 85 = the db orbits of sign +1 / -1) and on the eigenforms of 101, 109, 131, 181.
# At p || N (202 = 2 * 101): with the db signs, T(3), T(5), T(7), AL_2, AL_101 and T(2) (its
# missing classes read through AL_2) cut out a line, checked exactly; with both signs flipped the
# same rows have kernel 0.
# Off by default.  QEXP_TP2=1: also the rows T(p^2) f = lambda_p_square f at good p (tpn).
ODD_AL = os.environ.get('QEXP_ODD_AL') == '1'
TP2 = os.environ.get('QEXP_TP2') == '1'

MAX_RING_DEGREE = 20      # as common_populate: orbits of larger degree have no smf_hecke_nf row, hence no coefficients
INT_MAX = 2**63 - 1      # coefficients above this do not fit in bigint (reported as 'big')
GENERATOR_TIMEOUT = 1800   # seconds for expanding PARI's ideal generator (2.K.71.4.0.a.c: > 10 h)
NUMERIC_MAX = 10**131072  # smf_qexp_coeffs.coeff is numeric[]: at most 131072 digits


# ---------------------------------------------------------------- the eigenform files

def parse(fname):
    N, k = map(int, re.search(r'level_(\d+)_weight_(\d+)_label_\d+(?:_wrong_label)?\.txt$', fname).groups())
    lines = open(fname).read().split("\n")
    head = lines[0].strip()
    if head == "Hecke field: QQ":
        K = QQ
    else:
        K = NumberField(PolynomialRing(QQ, 'x')(head.replace("Hecke field: b = root of ", "")), 'b')
    ser = max(lines, key=len).strip()
    # one expansion "f + O(q, s)^prec", or a list "[f1 + O(q, s)^prec, f2 + ...]" of expansions
    # spanning the orbit (with rational coefficients; the eigenform is a combination of them)
    if ser.startswith('[') and ser.endswith(']'):
        ser = ser[1:-1]
    parts = re.split(r'\s*\+\s*O\(q, s\)\^(\d+)\s*(?:,\s*|$)', ser)
    assert len(parts) >= 3 and parts[-1] == '', "no precision in %s" % fname
    precs = {int(x) for x in parts[1::2]}
    assert len(precs) == 1, "several precisions in %s" % fname
    prec = precs.pop()
    R = LaurentPolynomialRing(K, 'q,r,s')
    loc = dict(zip(['q', 'r', 's'], R.gens()))
    if K is not QQ:
        loc['b'] = K.gen()
    ds = []
    for src in parts[0::2][:-1]:
        f = sage_eval(src, locals=loc)
        # (A, B, C) = (N n, r, m): the index [[A, B/2], [B/2, C]]
        ds.append({(N * int(e[0]), int(e[1]), int(e[2])): K(c) for e, c in f.dict().items()})
    return N, k, K, ds, prec


def charpoly(M):
    """The characteristic polynomial of the square matrix M, checked.  Above size 25, Sage
    10.3's charpoly of a rational matrix (LinBox) can return a wrong polynomial (seen in
    omf5_data's convert_weight_runs.py), so PARI computes it over QQ, and c(M) = 0 is checked."""
    c = PolynomialRing(QQ, 'x')(pari(M).charpoly()) if M.base_ring() is QQ else M.charpoly()
    assert c.degree() == M.nrows() and c(M) == 0, "wrong charpoly of a %d x %d matrix" % (M.nrows(), M.ncols())
    return c


# ---------------------------------------------------------------- T(p) (Paramodular_Qexp, fast_hecke.py)

def _div(t, q):
    if t[0] % q or t[1] % q or t[2] % q:
        return None
    return (t[0] // q, t[1] // q, t[2] // q)


def _images(m, p, N):
    A, B, C = m
    out = [((p * A, p * B, p * C), 'one'), (_div(m, p), 'p2k3')]
    out.append(((p * A, B, C // p) if C % p == 0 else None, 'pk2'))
    for j in range(p):
        jN = j * N
        a2 = A + B * jN + C * jN * jN
        out.append(((a2 // p, B + 2 * C * jN, C * p) if a2 % p == 0 else None, 'pk2'))
    return out


def box(N, prec):
    """The indices (N n, r, m) of the expansion: n, m >= 1, n + m < prec, 4 N n m > r^2."""
    out = []
    for n in range(1, prec):
        for mm in range(1, prec - n):
            R = int((4 * N * n * mm) ** 0.5) + 1
            out += [(N * n, r, mm) for r in range(-R, R + 1) if 4 * N * n * mm - r * r > 0]
    return out


def hecke(p, d, N, k, prec):
    """{index: (T(p) f)(index)} at every index of the box where it is determined by the known
    coefficients (those of the box; d holds the nonzero ones)."""
    fac = {'one': 1, 'p2k3': p**(2 * k - 3), 'pk2': p**(k - 2)}
    out = {}
    for m in box(N, prec):
        A, B, C = m
        val, ok = 0, True
        for img, f in _images(m, p, N):
            if img is None:
                continue
            if img[0] + N * img[2] >= N * prec:
                ok = False
                break
            val += fac[f] * d.get(img, 0)
        if ok:
            out[m] = val
    return out


def _bad_images(m, p, N, k):
    """[(index or None, weight)] for T(p), p || N, at the index m = (N n, r, mm): Lemma 4.4 of
    Poor-Shurman-Yuen, arXiv:2302.00764, derived there from the double coset decomposition of
    T(p) in R. Schmidt, Packet structure and paramodular forms, Trans. AMS 370 (2018) 3085-3112
    (arithmetic normalization, so the eigenvalues are the lambda_p of smf_hecke_nf),
        a(t; T(p) f) = a(p t) + p^(k-2) sum_x a(t[[1,0],[-x,p]] / p) + p^(k-2) sum_y a(t[[p,N M y],[0,1]] / p)
                     + p^(2k-3) a(t / p) + p^(k-3) e a(t[[a p, N],[c, p]] / p),
    with t = [[mm, r/2],[r/2, N n]] (their N | t_22), t[u] = u' t u, M = (N/p)^(-1) mod p,
    a p - c N/p = 1, e = p - 1 if p | r and -1 otherwise.  None: not an index of the support."""
    A, B, C = m
    t = Matrix(QQ, [[C, QQ(B) / 2], [QQ(B) / 2, A]])
    M = ZZ(N // p).inverse_mod(p)
    _, a, c = ZZ(p).xgcd(N // p)
    c = -c

    def img(u, scale):
        s = u.transpose() * t * u / scale
        if s[0, 0] not in ZZ or 2 * s[0, 1] not in ZZ or s[1, 1] not in ZZ or ZZ(s[1, 1]) % N:
            return None
        return (int(s[1, 1]), int(2 * s[0, 1]), int(s[0, 0]))
    one = Matrix(QQ, [[1, 0], [0, 1]])
    out = [(img(one, QQ(1) / p), 1)]
    out += [(img(Matrix(QQ, [[1, 0], [-x, p]]), p), p**(k - 2)) for x in range(p)]
    out += [(img(Matrix(QQ, [[p, N * M * y], [0, 1]]), p), p**(k - 2)) for y in range(p)]
    out.append((img(one, p), p**(2 * k - 3)))
    out.append((img(Matrix(QQ, [[a * p, N], [c, p]]), p), QQ(p)**(k - 3) * ((p - 1) if B % p == 0 else -1)))
    return out


_CLASS = {}


def _class(m, N):
    """(class, det) of the index m = (N n, r, mm) under reduce_signed: a(m) = det^k a(class)."""
    if (m, N) not in _CLASS:
        qf, tag, det = reduce_signed_fast((m[2], m[1], m[0] // N), N)
        _CLASS[(m, N)] = ((qf, tag), det)
    return _CLASS[(m, N)]


def _al_image(m, p, N):
    """The index t[V^T] / p for the p-Atkin-Lehner involution, p || N, with V = [[p, b], [N, d p]],
    p d - b N/p = 1 (sqrt(p) alpha_p of Poor-Shurman-Yuen 2.1.3): a(t[V^T] / p; f) = eps_p a(t; f)
    for f with Atkin-Lehner sign eps_p at p (checked on newforms of levels 22 and 46 of both
    signs, lifts and nonlifts, at every index where both sides are known)."""
    A, B, C = m
    _, d, b = ZZ(p).xgcd(N // p)
    V = Matrix(QQ, [[p, -b], [N, d * p]])
    t = Matrix(QQ, [[C, QQ(B) / 2], [QQ(B) / 2, A]])
    s = V * t * V.transpose() / p
    if s[0, 0] not in ZZ or 2 * s[0, 1] not in ZZ or s[1, 1] not in ZZ or ZZ(s[1, 1]) % N:
        return None
    return (int(s[1, 1]), int(2 * s[0, 1]), int(s[0, 0]))


_REPS, _PLANS = {}, {}


def _sgn(det, k):
    return det**k if det else (1 if k % 2 == 0 else 0)


def _reps(N, k, prec):
    """{class: (m0, s0)}: the first box index m0 of each class with a member in the box, and the
    sign with a(class) = s0 a(m0)."""
    if (N, k, prec) not in _REPS:
        reps = {}
        for m in box(N, prec):
            key, det = _class(m, N)
            reps.setdefault(key, (m, _sgn(det, k)))
        _REPS[(N, k, prec)] = reps
    return _REPS[(N, k, prec)]


def _ref(i, p, N, k, prec, eps):
    """a(i) as [(box index, factor)]: through the class of i; failing that, eps a(AL(i)) when the
    Atkin-Lehner sign eps at p is known (even weight: AL is an involution on the classes).
    None if unknown; [] if a(i) = 0."""
    reps = _reps(N, k, prec)
    key, det = _class(i, N)
    if key in reps:
        m0, s0 = reps[key]
        return [(m0, _sgn(det, k) * s0)]
    if eps is None:
        return None
    j = _al_image(i, p, N)
    if j is None:
        return []
    key, det = _class(j, N)
    if key not in reps:
        return None
    m0, s0 = reps[key]
    return [(m0, eps * _sgn(det, k) * s0)]


def _plan(kind, p, N, k, prec, eps=None):
    """The operator as {box index m: {box index m0: c}}, (O f)(m) = sum c f(m0), at every m where
    it is determined.  Computed once per (kind, p, N, k, prec, eps) and applied to every expansion,
    so the images and their classes are not recomputed for each element of a basis."""
    if k % 2 and not ODD_AL:
        eps = None
    K = (kind, p, N, k, prec, eps)
    if K in _PLANS:
        return _PLANS[K]
    plan = {}
    for m in box(N, prec):
        if kind == 'AL':
            j = _al_image(m, p, N)
            refs = [] if j is None else _ref(j, p, N, k, prec, None)
            if refs is None:
                continue
            row = {}
            for m0, c in refs:
                row[m0] = row.get(m0, 0) + c
        else:
            row, ok = {}, True
            for i, w in _bad_images(m, p, N, k):
                if i is None:
                    continue
                refs = _ref(i, p, N, k, prec, eps)
                if refs is None:
                    ok = False
                    break
                for m0, c in refs:
                    row[m0] = row.get(m0, 0) + w * c
            if not ok:
                continue
        plan[m] = {m0: c for m0, c in row.items() if c}
    _PLANS[K] = plan
    return plan


def _apply(plan, d):
    return {m: sum(c * d.get(m0, 0) for m0, c in row.items()) for m, row in plan.items()}


def atkin_lehner(p, d, N, k, prec):
    """{index: (f | AL_p)(index)} = a(AL(index); f) at every box index whose image's class is in
    the box (even weight)."""
    return _apply(_plan('AL', p, N, k, prec), d)


def hecke_bad(p, d, N, k, prec, eps=None):
    """{index: (T(p) f)(index)} for p || N (_bad_images), at every index of the box all of whose
    images lie in a class with a member in the box (the images of the last term are far outside
    the box, so the coefficients are read through the classes).  With eps (f in the eps-eigenspace
    of the Atkin-Lehner involution at p, even weight) a missing class is read through its image."""
    return _apply(_plan('T', p, N, k, prec, eps), d)


def hecke_any(p, d, N, k, prec, eps=None):
    """T(p) at a good p, or at p || N (eps: the Atkin-Lehner sign at p, if known); None at
    p^2 | N (not implemented)."""
    if N % p:
        return hecke(p, d, N, k, prec)
    if N % (p * p):
        return hecke_bad(p, d, N, k, prec, eps)
    return None


def al_sign(p, d, N, k, prec):
    """The Atkin-Lehner sign of the expansion d at p || N, if it is an eigenvector there with sign
    +-1 at every index where f | AL_p is known (even weight); else None."""
    if k % 2 or N % p or N % (p * p) == 0:
        return None
    A = atkin_lehner(p, d, N, k, prec)
    nz = [m for m in A if d.get(m, 0) != 0]
    if not nz:
        return None
    e = A[nz[0]] / d[nz[0]]
    if e not in (1, -1) or any(A[m] != e * d.get(m, 0) for m in A):
        return None
    return int(e)


def eigenvalue(p, d, N, k, prec):
    """lambda with T(p) f = lambda f at every index where T(p) f is determined, and the number of
    those indices; None if f vanishes at all of them (and so does T(p) f: no information).
    p is good or p || N (hecke_any)."""
    Tp = hecke_any(p, d, N, k, prec, al_sign(p, d, N, k, prec) if N % p == 0 else None)
    nz = [m for m in Tp if d.get(m, 0) != 0]
    if not nz:
        assert all(v == 0 for v in Tp.values()), "T(%d): not an eigenvector (f = 0 where T(%d) f is known, T(%d) f != 0)" % (p, p, p)
        return None, len(Tp)
    lam = Tp[nz[0]] / d[nz[0]]
    bad = sum(1 for m in Tp if Tp[m] != lam * d.get(m, 0))
    assert not bad, "T(%d): not an eigenvector (%d of %d indices)" % (p, bad, len(Tp))
    return lam, len(Tp)


def eigen_from_span(ds, K, N, k, prec):
    """The eigenform in the span of the expansions ds (with coefficients in a subfield of K):
    T(p) on the span, for the first good p in (2, 3, 5) at which it has an eigenvalue in K of
    multiplicity one, then the eigenvector, with coordinates in K."""
    n = len(ds)
    for p in (2, 3, 5):
        if N % p == 0:
            continue
        Ts = [hecke(p, d, N, k, prec) for d in ds]
        S = sorted(Ts[0])
        A = Matrix(K, [[d.get(m, 0) for m in S] for d in ds])          # rows: the f_i on S
        if A.rank() < n:
            continue
        B = Matrix(K, [[T[m] for m in S] for T in Ts])                   # rows: the T(p) f_i on S
        M = A.solve_left(B)                                              # T(p) f_i = sum_j M_ij f_j
        assert M * A == B, "T(%d) does not preserve the span" % p
        cp = charpoly(M)
        for th, e in cp.roots(K):
            if e == 1:
                v = (M - th).left_kernel().basis()[0]
                return {m: c for m in set().union(*ds) for c in [sum(v[i] * ds[i].get(m, 0) for i in range(n))] if c != 0}
    raise AssertionError("no good p in (2, 3, 5) separates an eigenform in the span of %d expansions" % n)


def space_eigenforms(fnames):
    """The eigenforms of the space spanned by all the files of one level and weight, without
    trusting the files to be eigenforms: the rational span V of their expansions (each expansion
    over Q(b) gives its d coordinates in the power basis), the matrix of T(p) on V for the good p
    in (2, 3, 5) (with the rank of V on the indices where T(p) is determined: if it is dim V,
    T(p) f is determined by f in V, and V is checked to be T(p)-stable there), then a combination
    T of these with as many irreducible factors of multiplicity one in its characteristic
    polynomial as possible; each such factor gives an eigenform, the T-eigenvector with
    coordinates in the field of the factor.  Returns (diagnostics, [(K, d)])."""
    N = k = prec = None
    exps = []
    for fn in fnames:
        N, k, K, ds, prec1 = parse(fn)
        assert prec is None or prec1 == prec, "files of different precisions"
        prec = prec1
        for d in ds:
            if K is QQ:
                exps.append({m: QQ(c) for m, c in d.items()})
            else:
                for i in range(K.degree()):
                    e = {m: list(c)[i] for m, c in d.items() if list(c)[i] != 0}
                    if e:
                        exps.append(e)
    S0 = box(N, prec)
    A0 = Matrix(QQ, [[e.get(m, 0) for m in S0] for e in exps])
    basis = [exps[i] for i in A0.pivot_rows()]
    n = len(basis)
    diag = {'level': N, 'weight': k, 'prec': prec, 'files': len(fnames), 'expansions': len(exps), 'dim_span': n, 'rank': {}, 'stable': {}}
    Ms = {}
    for p in (2, 3, 5):
        if N % p == 0:
            continue
        Ts = [hecke(p, e, N, k, prec) for e in basis]
        S = sorted(Ts[0])
        A = Matrix(QQ, [[e.get(m, 0) for m in S] for e in basis])
        diag['rank'][p] = (int(A.rank()), len(S))
        if A.rank() < n:
            continue
        B = Matrix(QQ, [[T[m] for m in S] for T in Ts])
        try:
            M = A.solve_left(B)
        except ValueError:      # T(p) V is not in V: a span short of the whole cusp space
            diag['stable'][p] = False
            continue
        diag['stable'][p] = bool(M * A == B)
        if diag['stable'][p]:
            Ms[p] = M
    if not Ms:
        return eigenforms_from_db(N, k, prec, basis, diag)
    ps = sorted(Ms)
    best = None
    for cs in [(1,), (1, 1), (1, 2), (1, -1), (1, 3), (1, 1, 1), (1, 2, 3), (1, -2, 5)]:
        if len(cs) > len(ps):
            continue
        T = sum(c * Ms[p] for c, p in zip(cs, ps))
        fac = charpoly(T).factor()
        simple = sum(g.degree() for g, e in fac if e == 1)
        if best is None or simple > best[0]:
            best = (simple, cs, T, fac)
        if simple == n:
            break
    simple, cs, T, fac = best
    diag['combination'] = dict(zip(map(str, ps), cs))
    diag['charpoly_factors'] = sorted([int(g.degree()), int(e)] for g, e in fac)
    diag['charpoly_T2_squarefree'] = bool(2 in Ms and charpoly(Ms[2]).is_squarefree())
    vecs = []
    diag['refined'] = []
    diag['skipped_degrees'] = []
    for g, e in fac:
        if g.degree() > MAX_RING_DEGREE:      # no db orbit can match (no smf_hecke_nf row)
            diag['skipped_degrees'].append([int(g.degree()), int(e)])
            continue
        if e == 1:
            vecs += _eigenvector(T, g)
        else:       # T has a repeated eigenvalue here: split the generalized eigenspace with other T(p)
            W = (g(T)**e).left_kernel().basis_matrix()
            found, how = _split(W, basis, N, k, prec)
            diag['refined'].append({'degree': int(g.degree()), 'multiplicity': int(e), 'split': how})
            vecs += found
    out = []
    for Kg, v in vecs:
        f = {}
        for i, e2 in enumerate(basis):
            if v[i] != 0:
                for m, c in e2.items():
                    f[m] = f.get(m, 0) + v[i] * c
        out.append((Kg, {m: c for m, c in f.items() if c != 0}))
    return diag, out


def eigenforms_from_db(N, k, prec, basis, diag, primes=(2, 3, 5, 7, 11, 13, 17, 19, 23)):
    """When T(p) is determined on the whole span for no good p (one small good prime and a short
    precision, e.g. levels 66, 70, 78): for each newform of the db space, the f in the span with
    T(p) f = lambda_p f at every index where T(p) f is determined, for the good primes and the
    p || N in turn (lambda_p from smf_hecke_nf), over the Hecke field.  Also used when the span is short of the
    cusp space and not T(p)-stable (the Borcherds products ran out before the dimension).  When
    the eigenform is in the span it is among these f, and when they form a line it is the
    eigenform.  Orbits whose kernel is not a line (0 when the eigenform is outside the span) are
    reported in diag['db_kernel'] and give no form."""
    diag['method'] = 'db eigenvalues'
    diag['db_kernel'] = {}
    # the good primes and the p || N (hecke_bad: lambda_p of smf_hecke_nf is that normalization)
    good = [p for p in primes if N % (p * p)]
    Ts = {}

    def Tp(p, eps):
        """T(p) on the basis, with the Atkin-Lehner sign eps at p || N (None at a good p)."""
        if (p, eps) not in Ts:
            Ts[(p, eps)] = [hecke_any(p, e, N, k, prec, eps) for e in basis]
        return Ts[(p, eps)]
    ALmem = {}

    def ALs(p):
        if p not in ALmem:
            ALmem[p] = [atkin_lehner(p, e, N, k, prec) for e in basis]
        return ALmem[p]
    P = prime_range(100)
    out = []
    for f in db.smf_newforms.search({'space_label': '2.K.%d.%d.0.a' % (N, k)}, ['label', 'hecke_orbit_code', 'atkin_lehner_eigenvals', 'field_disc_factorization']):
        h = db.smf_hecke_nf.lucky({'hecke_orbit_code': f['hecke_orbit_code']})
        if h is None:
            diag['db_kernel'][f['label']] = 'no smf_hecke_nf row'
            continue
        Kd = hecke_field(h['field_poly'], f.get('field_disc_factorization'))
        B = ring_basis(h, Kd)
        el = (lambda v: QQ(v[0])) if Kd is QQ else (lambda v: Kd(list(vector(QQ, v) * B)))
        rows, dims, ker = [], [], None
        # over a Hecke field of degree > 1 the kernel is computed modulo primes and checked
        # exactly (nfker); over QQ as before
        blk = None if Kd is QQ else nfker.Blocks(Kd)
        nb = len(basis)
        if ODD_AL and k % 2:
            # f | AL_p = eps_p f at the p || N beyond the primes of the loop (no lambda_p needed)
            for p in sorted(ZZ(N).prime_divisors()):
                if p in primes or N % (p * p) == 0:
                    continue
                eps = dict(f.get('atkin_lehner_eigenvals') or []).get(p)
                A = ALs(p) if eps is not None else None
                if A and A[0]:
                    S = sorted(A[0])
                    R0 = Matrix(QQ, [[A[i][m] - eps * basis[i].get(m, 0) for i in range(nb)] for m in S])
                    if blk is None:
                        rows += [list(r) for r in R0.rows()]
                    else:
                        blk.add(1, 0, R0, Matrix(QQ, len(S), nb))
                        rows.append(p)
        for p in good:
            lam = el(h['lambda_p'][P.index(p)])
            eps = dict(f.get('atkin_lehner_eigenvals') or []).get(p) if N % p == 0 else None
            if eps is not None and (k % 2 == 0 or ODD_AL):       # f | AL_p = eps f as well
                A = ALs(p)
                if A and A[0]:
                    if blk is None:
                        rows += [[A[i][m] - eps * basis[i].get(m, 0) for i in range(nb)] for m in sorted(A[0])]
                    else:
                        S = sorted(A[0])
                        R0 = Matrix(QQ, [[A[i][m] - eps * basis[i].get(m, 0) for i in range(nb)] for m in S])
                        blk.add(1, 0, R0, Matrix(QQ, len(S), nb))
                        rows.append(p)
            T = Tp(p, eps)
            if T and T[0]:
                S = sorted(T[0])
                if blk is None:
                    rows += [[T[i][m] - lam * basis[i].get(m, 0) for i in range(nb)] for m in S]
                else:
                    blk.add(1, lam, Matrix(QQ, [[T[i][m] for i in range(nb)] for m in S]),
                            Matrix(QQ, [[basis[i].get(m, 0) for i in range(nb)] for m in S]))
                    rows.append(p)
            lsq = h.get('lambda_p_square') or []
            if TP2 and N % p and P.index(p) < len(lsq) and lsq[P.index(p)] is not None:
                T2 = [tpn.hecke_pe(p, 2, e, N, k, prec) for e in basis]
                if T2 and T2[0]:
                    S2 = sorted(T2[0])
                    mu = el(lsq[P.index(p)])
                    if blk is None:
                        rows += [[T2[i][m] - mu * basis[i].get(m, 0) for i in range(nb)] for m in S2]
                    else:
                        blk.add(1, mu, Matrix(QQ, [[T2[i][m] for i in range(nb)] for m in S2]),
                                Matrix(QQ, [[basis[i].get(m, 0) for i in range(nb)] for m in S2]))
                        rows.append(p)
            if not rows:
                continue
            if blk is None:
                ker = Matrix(Kd, rows).right_kernel().basis()
            else:
                dm = blk.dim()
                if dm > 1:
                    ker = [None] * dm
                else:
                    info = {}
                    v = blk.line(log=info) if dm == 1 else None
                    ker = [] if v is None else [vector(Kd, v)]
                    diag.setdefault('modular_kernel', {})[f['label']] = info
            dims.append([p, len(ker)])
            if len(ker) <= 1:
                break
        diag['db_kernel'][f['label']] = dims
        if ker is None or len(ker) != 1:
            continue
        v = ker[0]
        d = {}
        for c, e in zip(v, basis):
            if c != 0:
                for m, y in e.items():
                    d[m] = d.get(m, 0) + c * y
        out.append((Kd, {m: c for m, c in d.items() if c != 0}))
    return diag, out


def _eigenvector(T, g):
    """[(K, v)]: the eigenvector v of T (acting on rows) for the root of the irreducible factor g
    of multiplicity one of its characteristic polynomial, with coordinates in K = Q[x]/g."""
    Kg = QQ if g.degree() == 1 else NumberField(g, 'b')
    th = -g[0] / g[1] if g.degree() == 1 else Kg.gen()
    v = (T.change_ring(Kg) - th).left_kernel().basis()
    assert len(v) == 1
    return [(Kg, v[0])]


def _matrix_on(W, exps, Ts):
    """The matrix (acting on rows) of an operator on the span of exps (the rows of W in the
    basis), from its values Ts on the indices where it is known; None if it is not determined
    there or does not preserve the span."""
    S = sorted(Ts[0]) if Ts and Ts[0] else []
    if not S:
        return None
    A = Matrix(QQ, [[e.get(m, 0) for m in S] for e in exps])
    if A.rank() < W.nrows():
        return None
    B = Matrix(QQ, [[t[m] for m in S] for t in Ts])
    try:
        M = A.solve_left(B)
    except ValueError:
        return None
    return M if M * A == B else None


def _split(W, basis, N, k, prec, primes=(2, 3, 5, 7, 11, 13)):
    """The eigenvectors (in the coordinates of basis) in the T-stable subspace spanned by the rows
    of W, from the matrix of some T(p) on that subspace alone: T(p) may be determined on a small
    subspace (rank of its expansions on the indices where T(p) is known) when it is not on the
    whole span.  Splits recursively; parts that no T(p) splits are dropped (no eigenform comes
    from them: they are oldforms, whose eigenvalues repeat).  A prime p || N is used through
    hecke_bad: newforms sharing every good eigenvalue can differ there (2.K.70.4.0.a.c, .e).
    Returns (found, [(p, factors)])."""
    exps = []
    for w in W.rows():
        e = {}
        for c, b in zip(w, basis):
            if c != 0:
                for m, x in b.items():
                    e[m] = e.get(m, 0) + c * x
        exps.append(e)
    for p in primes:
        if N % (p * p) == 0:
            continue
        eps = None
        if N % p == 0 and k % 2 == 0:
            # the Atkin-Lehner involution at p first: it commutes with the Hecke operators, splits
            # W when it is not scalar there, and once it is, its sign fills the classes T(p) needs
            Ma = _matrix_on(W, exps, [atkin_lehner(p, e, N, k, prec) for e in exps])
            if Ma is not None and Ma != Ma[0, 0] * Ma.parent().identity_matrix():
                found, how = [], [('AL%d' % p, [[1, int(W.nrows())]])]
                for ev in (1, -1):
                    We = (Ma - ev).left_kernel().basis_matrix() * W
                    if We.nrows() == 1:
                        found.append((QQ, We.row(0)))
                    elif We.nrows() > 1:
                        f2, h2 = _split(We, basis, N, k, prec, primes)
                        found += f2
                        how += h2
                return found, how
            if Ma is not None:
                eps = int(Ma[0, 0])
        Ts = [hecke_any(p, e, N, k, prec, eps) for e in exps]
        S = sorted(Ts[0])
        if not S:
            continue
        A = Matrix(QQ, [[e.get(m, 0) for m in S] for e in exps])
        if A.rank() < W.nrows():
            continue
        B = Matrix(QQ, [[t[m] for m in S] for t in Ts])
        M = A.solve_left(B)
        if M * A != B:
            continue
        if M == M[0, 0] * M.parent().identity_matrix():
            continue        # T(p) is scalar on W: try the next prime
        fac = charpoly(M).factor()
        found, how = [], [(p, sorted([int(g.degree()), int(e)] for g, e in fac))]
        for g, e in fac:
            if g.degree() > MAX_RING_DEGREE:
                continue
            if e == 1:
                found += [(Kg, u * W.change_ring(Kg)) for Kg, u in _eigenvector(M, g)]
            else:
                W2 = (g(M) ** e).left_kernel().basis_matrix() * W
                f2, h2 = _split(W2, basis, N, k, prec, tuple(q for q in primes if q != p))
                found += f2
                how += h2
        return found, how
    return [], []


# ---------------------------------------------------------------- the db orbit and the embedding

def ring_basis(h, Kd):
    if Kd is QQ:
        return Matrix(QQ, [[1]])
    return Matrix(QQ, [[QQ(c) / den for c in num] for num, den in zip(h['hecke_ring_numerators'], h['hecke_ring_denominators'])])


def embedding(K, Kd, lam, lamd):
    """The embedding K -> Kd taking lam[p] to lamd[p] for every p, or None."""
    ps = sorted(lam)
    if K is QQ:
        return (lambda x: QQ(x)) if all(QQ(lam[p]) == lamd[p] for p in ps) else None
    if Kd is QQ or Kd.degree() != K.degree():
        return None
    d = K.degree()
    # combinations lam[p] + t lam[q], the first two primes first (as before); then the other pairs, for
    # eigenvalues rational at the first two primes (2.K.55.4.2.a.e: lambda_2, lambda_3 rational)
    combos = [(ps[0], ps[1] if len(ps) > 1 else None, t) for t in range(-3, 4)]
    combos += [(p, q, t) for p in ps for q in [None] + ps if q != p for t in ([1] if q is None else range(-3, 4))]
    for p0, q0, t in combos:
        x = lam[p0] + (t * lam[q0] if q0 is not None else 0)
        y = lamd[p0] + (t * lamd[q0] if q0 is not None else 0)
        M = Matrix(QQ, [list(x**i) for i in range(d)])
        if M.rank() < d:
            continue
        g = vector(QQ, [0, 1] + [0] * (d - 2)) * M.inverse()
        img = sum(c * y**i for i, c in enumerate(g))
        if K.polynomial()(img) != 0:
            return None
        s = K.hom([img], Kd)
        return s if all(s(lam[p]) == lamd[p] for p in ps) else None
    raise RuntimeError("no combination of the lambda_p generates the field")


BNF_DIR = os.environ.get('QEXP_BNF_DIR')   # where class groups computed once (save_bnf) are read
FACTOR_TIMEOUT = 600   # seconds for factoring what trial division leaves of a polynomial discriminant
# The normalization rule: a form is normalized by its ideal (normalize_order, unit_reduce) when the
# maximal order of its Hecke field is known and PARI computes its class group and units (bnfinit,
# GRH) within BNF_BUDGET seconds; otherwise by a rational scaling.  The class group is computed once
# per field (save_bnf, or the first run that needs it) and kept in BNF_DIR, with a marker file when
# the budget ran out, so that every run decides the same way.
BNF_BUDGET = int(os.environ.get('QEXP_BNF_BUDGET', 86400))


def qexp_normalization(info, degree):
    """The value of smf_hecke_nf.qexp_normalization for an orbit normalized with this info (normalize,
    qexp_vector.normalize_vec) and Hecke field degree: 'rational' for the rational scaling only;
    'unconditional' over Q; 'GRH' otherwise.  Over a field of degree > 1, the ideal normalization
    always uses the unit group (unit_reduce, order_units) and, when the content ideal is not found
    principal by a short element, the class group: both by PARI's bnfinit without bnfcertify
    (hecke_field, _get_bnf), so the result assumes GRH."""
    if info.get('normalization') == 'rational':
        return 'rational'
    return 'unconditional' if degree == 1 else 'GRH'


class UnitWalkTooLong(Exception):
    """O_K^*/O'^* is too large to walk (unit_search, least_norm_ideals): the normalization falls
    back to the rational scaling, as when the class group is unavailable."""


class BnfUnavailable(Exception):
    """The class group and units of a Hecke field were not computed within BNF_BUDGET."""


def hecke_field(poly, disc_fact=None):
    """The Hecke field Q[x]/(poly), poly the coefficients of smf_newforms.field_poly.

    These polynomials are not reduced (2.K.97.4.0.a.b: 13-digit coefficients, a discriminant of 262
    digits against 85 for the field), and PARI's nfinit factors the polynomial discriminant: with a
    composite cofactor of 150 digits that never ends.  Given disc_fact (field_disc_factorization),
    the maximal order is computed at its primes only (maximize_at_primes), and kept only if its
    discriminant is the stored one (then it is the maximal order).  Sage's pari_bnf calls bnfinit on
    the polynomial, not on pari_nf, so it would factor again: the field's pari_bnf is replaced by
    one built on pari_nf, read from BNF_DIR when saved there (save_bnf).

    Without disc_fact, the maximal order is computed only if what trial division to 10^7 leaves of
    the polynomial discriminant (nfcertify) factors within FACTOR_TIMEOUT.  Otherwise the field is
    marked rational_only: normalize then stops at the rational scaling, as the classical modular
    forms pages, which never need the maximal order (2.K.107.4.0.a.d, the field of 107.6.a.a: a
    composite cofactor of 186 digits)."""
    x = PolynomialRing(QQ, 'x')([QQ(c) for c in poly])
    if x.degree() == 1:
        return QQ
    K = None
    if disc_fact:
        K = NumberField(x, 'a', maximize_at_primes=[ZZ(p) for p, _ in disc_fact])
        dK = prod([ZZ(p)**int(e) for p, e in disc_fact], ZZ(1))
        if ZZ(K.pari_nf()[2]).abs() != dK:
            K = None
    if K is None:
        K = NumberField(x, 'a')
        primes = _order_primes(K)
        if primes is None:
            K = NumberField(x, 'a', maximize_at_primes=list(prime_range(10**4)))   # not used for O_K
            K._qexp_rational_only = True
        elif primes:
            K = NumberField(x, 'a', maximize_at_primes=primes)
    if not hasattr(K, '_qexp_bnf'):
        _patch_bnf(K)
    return K


def _order_primes(K):
    """[] if trial division to 10^7 certifies the maximal order (then K is used as it is); the primes
    of the polynomial discriminant if the rest factors within FACTOR_TIMEOUT; None otherwise."""
    f = K.pari_polynomial('y')
    rest = pari.nfinit([f, 10**7]).nfcertify()
    if len(rest) == 0:
        return []
    primes = [ZZ(q) for q in ZZ(f.poldisc()).prime_divisors(limit=10**7) if q < 10**7]
    try:
        alarm(FACTOR_TIMEOUT)
        for c in rest:
            primes += [q for q, _ in ZZ(c).factor()]
        cancel_alarm()
    except AlarmInterrupt:
        cancel_alarm()
        return None
    return sorted(set(primes))


def _bnf_file(K):
    import hashlib
    h = hashlib.sha1(str(K.pari_polynomial('y')).encode()).hexdigest()[:20]
    return os.path.join(BNF_DIR, 'bnf_%d_%s.bin' % (K.degree(), h)) if BNF_DIR else None


def _patch_bnf(K):
    """K.pari_bnf from K.pari_nf() instead of the polynomial: read from BNF_DIR if saved there,
    otherwise computed within BNF_BUDGET (and saved).  Raises BnfUnavailable if the budget ran out,
    now or in an earlier run (the marker file)."""
    orig = type(K).pari_bnf

    def pari_bnf(proof=None, units=True):
        if not hasattr(K, '_pari_bnf'):
            K._pari_bnf = _get_bnf(K)
        return orig(K, proof, units)
    K.pari_bnf = pari_bnf
    K._qexp_bnf = True


def _get_bnf(K, budget=None):
    fn = _bnf_file(K)
    if fn and os.path.exists(fn):
        bnf = pari('read("%s")' % fn)            # cypari2 has writebin, not readbin
        assert bnf.nf_get_pol() == K.pari_polynomial('y'), fn
        return bnf
    if fn and os.path.exists(fn + '.timeout'):
        raise BnfUnavailable(open(fn + '.timeout').read().strip())
    budget = BNF_BUDGET if budget is None else budget
    nf = K.pari_nf()
    try:
        alarm(budget)
        bnf = nf.bnfinit(1)
        cancel_alarm()
    except AlarmInterrupt:
        cancel_alarm()
        msg = 'bnfinit (GRH) did not finish within %d s' % budget
        if fn:
            with open(fn + '.timeout', 'w') as f:
                f.write(msg + '\n')
        raise BnfUnavailable(msg)
    if fn:
        tmp = '%s.tmp%d' % (fn, os.getpid())     # a run killed while writing leaves no truncated file
        pari.writebin(tmp, bnf)
        os.replace(tmp, fn)
    return bnf


def save_bnf(label):
    """Compute (GRH, within BNF_BUDGET) and save in BNF_DIR the class group and units of the Hecke
    field of the newform label, ahead of the qexp runs; or the marker that the budget ran out."""
    assert BNF_DIR, "set QEXP_BNF_DIR"
    f = db.smf_newforms.lucky({'label': label}, ['hecke_orbit_code', 'field_disc_factorization'])
    h = db.smf_hecke_nf.lucky({'hecke_orbit_code': f['hecke_orbit_code']}, ['field_poly'])
    K = hecke_field(h['field_poly'], f.get('field_disc_factorization'))
    if getattr(K, '_qexp_rational_only', False):
        print(label, 'maximal order unknown: rational normalization', flush=True)
        return
    try:
        bnf = _get_bnf(K)
        print(label, 'class number', bnf.bnf_get_no(), 'saved in', _bnf_file(K), flush=True)
    except BnfUnavailable as e:
        print(label, 'rational normalization:', e, flush=True)


def match_orbit(N, k, K, lam):
    deg = 1 if K is QQ else K.degree()
    hits = []
    for f in db.smf_newforms.search({'space_label': '2.K.%d.%d.0.a' % (N, k), 'dim': deg}, ['label', 'hecke_orbit_code', 'field_disc_factorization']):
        h = db.smf_hecke_nf.lucky({'hecke_orbit_code': f['hecke_orbit_code']})
        if h is None:
            continue
        Kd = hecke_field(h['field_poly'], f.get('field_disc_factorization'))
        B = ring_basis(h, Kd)
        el = (lambda v: QQ(v[0])) if Kd is QQ else (lambda v: Kd(list(vector(QQ, v) * B)))
        P = prime_range(100)
        lamd = {p: el(h['lambda_p'][P.index(p)]) for p in lam}
        s = embedding(K, Kd, lam, lamd)
        if s is not None:
            hits.append((f, h, Kd, B, s))
    assert len(hits) == 1, "level %d weight %d: %d db orbits match" % (N, k, len(hits))
    return hits[0]


# ---------------------------------------------------------------- reduction of the indices

def reduce_signed(abc, N):
    """fourier_tables.legendre_reduce for a positive definite index, with the determinant of the
    whole transformation: legendre_reduce returns det(u) for the reduction u, but the tag is then
    minimized over the orbit of the automorphisms of the reduced form, some of determinant -1
    (the TODO there).  Here the orbit is walked with the determinant of each automorphism, so
    that a(T) = sign^k a(class); sign is 0 when the tag is reached with both determinants (then
    a(T) = 0 in odd weight).  qf_legendre and qf_tag are those of legendre_reduce."""
    a, b, c = abc
    S = MatrixSpace(ZZ, 2, 2)
    qf = BinaryQF(a, b, N * c)
    pol = qf.reduced_form().polynomial()
    x, y = pol.parent().gens()
    ap, bp, cp = pol.coefficient(x**2), pol.coefficient(x * y), pol.coefficient(y**2)
    m1 = S([2 * a, b, b, 2 * N * c])
    m2 = S([2 * ap, bp, bp, 2 * cp])
    u = S(pari.qfisom(m2, m1))
    auts = [S(v) for v in pari.qfauto(m2)[1]]
    key = lambda v: (int(v[0, 0]), int(v[1, 0]))
    v0 = P1N_lex_minimize(S(u ** (-1)) * Matrix([[0], [1]]), N)
    dets = {key(v0): {1}}
    todo = [(v0, 1)]
    while todo:
        v, dv = todo.pop()
        for m in auts:
            w = P1N_lex_minimize(m * v, N)
            dw = dv * int(m.det())
            if dw not in dets.setdefault(key(w), set()):
                dets[key(w)].add(dw)
                todo.append((w, dw))
    tag = min(dets)
    ds = dets[tag]
    sign = 0 if len(ds) == 2 else int(u.det()) * ds.pop()
    return (int(ap), int(bp), int(cp)), tag, sign


# ---------------------------------------------------------------- coefficients

def coordinates(c, Kd, B, Bi, s):
    if Kd is QQ:
        return [QQ(s(c))]
    return list(vector(QQ, list(Kd(s(c)))) * Bi)


def zspan(vs):
    M = Matrix(QQ, vs)
    den = lcm([x.denominator() for x in M.list()] + [1])
    return [r / den for r in (M * den).change_ring(ZZ).echelon_form().rows() if r]


def colon(I, J):
    """A Z-basis of (J : I) = {x in K : x I in J}, for lattices I, J of full rank given by Z-bases
    (elements of K)."""
    K = I[0].parent()
    d = K.degree()
    MJi = Matrix(QQ, [list(y) for y in J]).inverse()
    W = [K.gen()**j for j in range(d)]
    A = Matrix(QQ, [sum([list(vector(QQ, list(w * y)) * MJi) for y in I], []) for w in W])   # x = t.W: x I in J iff t A integral
    den = lcm([c.denominator() for c in A.list()] + [1])
    Lam = (A * den).change_ring(ZZ).saturation()        # Z^n meet the row space of A
    return [sum(c * w for c, w in zip(A.solve_left(vector(QQ, l)), W)) for l in Lam.rows()]


def multiplier_ring(I, Bi=None):
    """A Z-basis of {x in K : x I in I}, for I given by a Z-basis (elements of K)."""
    return colon(I, I)


def order_basis(O, B):
    """The Z-basis of the order O (elements of K) that the coefficients are written in: 1 first, then
    the Hermite basis of O in the coordinates of the basis B of the Hecke ring H (rows: power-basis
    coordinates), taken from the last coordinate down, so that it is determined by O.  Since O
    contains H with small index, these are close to the basis of H, and coordinates stay small."""
    K = O[0].parent()
    d = K.degree()
    Bi = B.inverse()
    M = Matrix(QQ, [vector(QQ, list(y)) * Bi for y in O])
    den = lcm([x.denominator() for x in M.list()] + [1])
    E = (M * den).change_ring(ZZ).matrix_from_columns(list(range(d - 1, -1, -1))).echelon_form()
    rows = [K(list(vector(QQ, list(reversed(list(r)))) * B)) / den for r in E.rows()][::-1]
    assert rows[0] == 1, "1 is not the last Hermite vector: %s" % rows[0]
    return rows


def coords_in(basis):
    """y -> its coordinates in the Z-basis basis (elements of K)."""
    Mi = Matrix(QQ, [list(y) for y in basis]).inverse()
    return lambda y: vector(QQ, list(y)) * Mi


def least_norm_ideals(I, O, limit=2**20):
    """The integral ideals J = beta I (beta in K^*) of the order O of least index [O : J], with a beta
    for each: [(index, J as Z-basis, beta), ...] (one per J), or [] if none is found.  beta I lies in O
    iff beta lies in L = (O : I), and then a = beta I O_K is an integral ideal of O_K, in the class of
    I O_K, with [O : J] = N(a) [O : I] / N(I O_K).  So the ideals a of O_K of norm 1, 2, ... are run
    through; for each with a (I O_K)^{-1} = beta_0 O_K principal (PARI under GRH), the beta are beta_0 u,
    u a unit of O_K, with beta_0 u in L.  That depends on u modulo e O_K, e the least integer with
    e beta_0 O_K in L, and J on u modulo m O_K, m the least integer with m O_K in O (then u = u' mod m
    gives u/u' in O^*).  Both beta_0 u in L and J depend on u only modulo O^* (L and J are O-modules),
    so u runs over representatives of O_K^* / O^* (unit_coset_reps).  An earlier version walked the
    image of the units in (O_K / E)^* instead, which exceeds 2^20 residues for a field of degree 14
    mod 4 (2.K.79.4.0.a.b).  Only the completeness of the list depends on GRH: each J found is
    checked exactly."""
    K = I[0].parent()
    d = K.degree()
    OK = K.maximal_order()
    ob = [K(x) for x in OK.basis()]
    okco = coords_in(ob)
    oco = coords_in(O)
    L = colon(I, O)
    lco = coords_in(L)
    inL = lambda y: all(x.denominator() == 1 for x in lco(y))
    IOK = K.ideal(I)
    idxI = abs(Matrix(QQ, [oco(y) for y in I]).det())            # [O : I] (I need not lie in O)
    m = lcm([x.denominator() for y in ob for x in oco(y)] + [1])
    reps = unit_coset_reps(K, oco, limit)

    for n in range(1, 10**6):
        found = {}
        for a in K.ideals_of_bdd_norm(n)[n]:
            Q = a / IOK
            if not Q.is_principal(proof=False):
                continue
            b0 = ideal_generator(Q, Q.gens())     # with the compact fallback: gens_reduced can overflow (2.K.145.4.0.a)
            assert K.ideal(b0) == Q
            for u in reps:
                if not inL(b0 * u):
                    continue
                J = zspan([oco(b0 * u * y) for y in I])      # in O-coordinates
                assert all(x.denominator() == 1 for v in J for x in v)
                found.setdefault(tuple(tuple(v) for v in J), b0 * u)
        if found:
            idx = n * idxI / IOK.norm()
            out = []
            for J, beta in sorted(found.items()):
                assert abs(Matrix(QQ, J).det()) == idx
                out.append((idx, [vector(QQ, v) for v in J], beta))
            return out
    return []


def unit_search(I, O, beta, hco, HI, limit=2**20):
    """A unit u of O_K with I = beta u O', given I O_K = beta O_K, or None.  With L = beta^{-1} I
    (covolume that of O'), I = beta u O' iff u lies in L, and L must contain m O_K, m the exponent of
    O_K / O'.  I = beta u O' depends on u only modulo O'^*, so u runs over representatives of
    O_K^* / O'^* (unit_coset_reps, units of K under GRH; a u found is checked exactly, so only None
    depends on GRH).  An earlier version walked the image of the unit group in (O_K / m)^* breadth
    first and stopped at 2^20 residues, returning None: for a field of degree 14 that walk did not
    end in hours (2.K.79.4.0.a.b)."""
    K = beta.parent()
    OK = K.maximal_order()
    ob = [K(x) for x in OK.basis()]
    Mob = Matrix(QQ, [list(x) for x in ob]); Mobi = Mob.inverse()
    okco = lambda y: vector(QQ, list(y)) * Mobi
    m = lcm([x.denominator() for y in ob for x in okco_rel(y, O)] + [1])
    L = [y / beta for y in I]
    ML = Matrix(QQ, [okco(y) for y in L])
    if any(x.denominator() != 1 for y in ob for x in (okco(m * y) * ML.inverse())):
        return None                       # L does not contain m O_K: I is not beta u O' for any unit u
    MLi = ML.inverse()
    inL = lambda r: all(x.denominator() == 1 for x in vector(QQ, r) * MLi)    # r: O_K-coordinates
    for u in unit_coset_reps(K, coords_in(O), limit):
        if inL(okco(u)) and zspan([hco(beta * u * y) for y in O]) == HI:
            return u
    return None


def okco_rel(y, O):
    """Coordinates of y in the Z-basis O (to find m with m O_K in O')."""
    return vector(QQ, list(y)) * Matrix(QQ, [list(z) for z in O]).inverse()


def basis_rows(O):
    """[numerators, denominators] of the Z-basis O (elements of K), in the power basis, in the format
    of hecke_ring_numerators / hecke_ring_denominators."""
    nums, dens = [], []
    for y in O:
        den = lcm([x.denominator() for x in list(y)] + [1])
        nums.append([int(x * den) for x in list(y)])
        dens.append(int(den))
    return [nums, dens]


def order_units(K, oco, samples=None):
    """Fundamental units of the order O' (oco: coordinates in a Z-basis of O'), under GRH: see
    _order_unit_lattice."""
    gens, L = _order_unit_lattice(K, oco, samples)
    if L is None:
        return gens
    out = [prod([g**int(x) for g, x in zip(gens, row)], K(1)) for row in L.rows()]
    assert all(all(x.denominator() == 1 for x in oco(y)) for y in out)
    return out


def _order_unit_lattice(K, oco, samples=None):
    """(gens, L): the fundamental units g_i of O_K and the lattice L in Z^r of the exponent vectors e
    with prod g_i^e_i in O' (rows, LLL-reduced), under GRH; L is None if every unit of O_K is in O'.  With
    m O_K in O', a unit of O_K lies in O' iff its class in (O_K/m)^* lies in the subgroup (O'/m)^*.
    In discrete-log coordinates of (O_K/m)^* = prod Z/d_k (ideallog), that subgroup is spanned by
    the logs of random elements of O' prime to m (sampled until the span is stable), and the
    exponent vectors e with prod g_i^e_i in O' (g_i the fundamental units of O_K) are the kernel of
    Z^r -> Z^k / (H + diag(d)), read off a Hermite form; its LLL-reduced basis gives the units."""
    gens = [K(g) for g in K.unit_group(proof=False).fundamental_units()]
    r = len(gens)
    n = K.degree()
    ob = [K(x) for x in K.maximal_order().basis()]
    m = lcm([x.denominator() for y in ob for x in oco(y)] + [1])
    if m == 1 or not gens:
        return gens, None
    C = Matrix(QQ, [oco(K.gen()**i) for i in range(n)]).inverse()   # rows: the basis of O'
    obas = [sum(c * K.gen()**i for i, c in enumerate(row)) for row in C.rows()]
    inO = lambda y: all(x.denominator() == 1 for x in oco(y))
    M = K.ideal(m)
    primes = [P for P, _ in M.factor()]
    ds = [ZZ(d) for d in M.idealstar(2).gens_orders()]
    k = len(ds)
    if k == 0:
        return gens, None
    lg = lambda y: [ZZ(t) for t in M.ideallog(y)]
    H = []
    lastdet, stable = None, 0
    samples = samples or (4 * n + 20)
    while stable < 2:
        for _ in range(samples):
            y = sum(ZZ.random_element(-m, m + 1) * b for b in obas)
            if y != 0 and all(y.valuation(P) == 0 for P in primes):
                H.append(lg(y))
        S = Matrix(ZZ, H + [[ds[j] * int(j == i) for j in range(k)] for i in range(k)]).echelon_form()
        S = S.matrix_from_rows([i for i in range(S.nrows()) if S[i] != 0])
        dt = abs(S.det())
        stable = stable + 1 if dt == lastdet else 0
        lastdet = dt
    A = Matrix(ZZ, [lg(g) + [int(i == j) for j in range(r)] for i, g in enumerate(gens)]
               + [list(row) + [0] * r for row in S.rows()]).echelon_form()
    L = Matrix(ZZ, [list(row)[k:] for row in A.rows() if all(x == 0 for x in list(row)[:k]) and any(row)])
    L = L.LLL()
    L = L.matrix_from_rows([i for i in range(L.nrows()) if L[i] != 0])
    assert L.nrows() == r
    return gens, L


def unit_coset_reps(K, oco, limit=2**20):
    """Representatives u of O_K^* / O'^* (oco: coordinates in a Z-basis of O'), under GRH: the
    roots of unity times prod g_i^e_i, e running over the box 0 <= e_i < d_i of the Hermite form of
    the exponent lattice of O'^* (its diagonal d), which is a full set of representatives of Z^r / L."""
    gens, L = _order_unit_lattice(K, oco)
    U = K.unit_group(proof=False)
    zeta = K(U.torsion_generator())
    tors = [zeta**j for j in range(U.torsion_generator().order())]
    if L is None:
        return tors
    H = L.echelon_form()
    d = [abs(int(H[i, i])) for i in range(H.nrows())]
    if prod(d, 1) * len(tors) >= limit:
        raise UnitWalkTooLong("O_K^* / O'^* has %d elements" % (prod(d, 1) * len(tors)))
    import itertools
    out = []
    for e in itertools.product(*[range(x) for x in d]):
        u = prod([g**x for g, x in zip(gens, e) if x], K(1))
        out += [t * u for t in tors]
    return out


def unit_reduce(al, cs, oco, divide, sample=400):
    """al u for a unit u of the order O' (oco: coordinates in a Z-basis of O') that makes the
    elements c / al (divide) or c al (not divide), c in cs, small.  The generator al found by
    normalize_order is unique only up to a unit of O', and a bad one multiplies every coefficient
    by the same huge unit.  With l(x) = (log |s(x)|) over the places s of K and M_s the largest
    l_s(c) (over the sample of cs with the largest coordinates), u is chosen among the units of O'
    (order_units): by rounding the least-squares solution for making M + l(al u) (resp. M - l(al u))
    constant, then by moves of one generator while max_s of it decreases, repeated while it helps.  Units only: al u generates the same O'-ideal as al."""
    K = al.parent()
    if K.degree() == 1:
        return al
    sub = order_units(K, oco)
    if not sub:                            # G too large: the least powers of the g_i in O' instead
        for g in K.unit_group(proof=False).fundamental_units():
            y = K(g)
            for _ in range(1000):
                if all(x.denominator() == 1 for x in oco(y)):
                    sub.append(y)
                    break
                y *= K(g)
    if not sub:
        return al
    size = lambda y: max(x.numerator().nbits() + x.denominator().nbits() for x in list(y))
    cs = sorted(cs, key=size)[-sample:]
    sg = -1 if divide else 1
    # LLL-reduce the units in log space (places weighted as below), so that the rounding is close
    places = K.places(prec=2 * max(size(y) for y in sub) + 200)
    wt = [2 if s(K.gen()).imag() != 0 else 1 for s in places]
    Lm = Matrix(ZZ, [[int(round(wi ** 0.5 * float(abs(s(y)).log()) * 2**30)) for s, wi in zip(places, wt)] for y in sub])
    T = Lm.LLL(transformation=True)[1]
    sub = [prod([y**int(e) for y, e in zip(sub, row) if e], K(1)) for row in T.rows()]
    for _ in range(20):                   # each pass rounds a real solution; repeat until it is stable
        prec = 2 * max(size(y) for y in cs + sub + [al]) + 200
        places = K.places(prec=prec)
        lg = lambda y: numpy.array([float(abs(s(y)).log()) for s in places])
        Lu = numpy.array([lg(y) for y in sub]).T                      # places x units
        v0 = numpy.max(numpy.array([lg(c) for c in cs]), axis=0) + sg * lg(al)
        w = numpy.array([2 if s(K.gen()).imag() != 0 else 1 for s in places], dtype=float)   # complex places count twice
        b = -(v0 - (w @ v0) / w.sum())
        x = numpy.rint(numpy.linalg.lstsq(sg * Lu, b, rcond=None)[0]).astype(int)
        obj = lambda x: float(numpy.max(v0 + sg * (Lu @ x)))
        best = obj(x)
        while True:
            val, d = min((obj(x + d), tuple(d)) for i in range(len(sub)) for e in (1, -1)
                         for d in [numpy.eye(len(sub), dtype=int)[i] * e])
            if val >= best - 1e-9:
                break
            best, x = val, x + numpy.array(d)
        if best >= obj(0 * x) - 1e-9:
            break
        al = al * prod([y**int(e) for y, e in zip(sub, x)], K(1))
    return al


def smallest(a, b, coords):
    """Whichever of the scalings a, b gives the coefficients coords(.) of the smaller largest coordinate."""
    if a == b:
        return a
    big = lambda x: max(abs(y) for v in coords(x).values() for y in v)
    return b if big(b) < big(a) else a


def normalize_order(co, Kd, B, Bi):
    """The coefficients (H-coordinates co, coprime integers) generate a Z-module I, which is a module
    over H and over its multiplier ring O' = {x : x I in I}, an order containing H.  Write them in a
    basis of O' (that of H if O' = H, order_basis otherwise) and scale them:
    * if I = alpha O' (alpha searched among short elements of I, the generator of I O_K and its unit
      multiples), to a(T) / alpha, which generate O' (unit content in O'), unique up to a unit of O';
    * otherwise to beta a(T), which generate the integral ideal J = beta I of O' of least index in its
      class (least_norm_ideals; the least in Hermite form if there are several), unique up to a unit
      of O'.
    Returns the new coordinates and what was done."""
    elt = lambda v: Kd(list(vector(QQ, v) * B))
    hco = lambda y: vector(QQ, list(y)) * Bi
    S = zspan(list(co.values()))
    I = [elt(v) for v in zspan([hco(elt(v) * elt(w)) for v in S for w in Matrix.identity(QQ, B.nrows()).rows()])]   # the H-module
    O = multiplier_ring(I)
    mult = abs(1 / Matrix(QQ, [hco(y) for y in O]).det())       # [O' : H]
    if mult == 1:
        O = [elt(r) for r in Matrix.identity(QQ, B.nrows()).rows()]
        oco = hco
        order = None
    else:
        O = order_basis(O, B)
        oco = coords_in(O)
        order = basis_rows(O)
    covol = abs(Matrix(QQ, [oco(y) for y in I]).det())          # [O' : I] = |N(alpha)| if I = alpha O'
    OI = zspan([oco(y) for y in I])
    cands = list(I)
    LL = Matrix(QQ, [hco(y) for y in I])
    den = lcm([x.denominator() for x in LL.list()] + [1])
    short = [elt(r / den) for r in (LL * den).change_ring(ZZ).LLL().rows()]
    cands += short + [x + s_ * y for i, x in enumerate(short) for y in short[i + 1:] for s_ in (1, -1)]
    gen = ideal_generator(Kd.ideal(I), I)
    if gen is not None:
        cands.append(gen)
        u = unit_search(I, O, gen, oco, OI)
        if u is not None:
            cands.append(gen * u)
    info = {'multiplier_index': int(mult), 'order': order}
    for al in cands:
        if al == 0 or abs(al.norm()) != covol:
            continue
        if zspan([oco(al * y) for y in O]) == OI:
            al = smallest(al, unit_reduce(al, [elt(v) for v in co.values()], oco, True),
                          lambda a: {m: [ZZ(x) for x in oco(elt(v) / a)] for m, v in co.items()})
            assert zspan([oco(al * y) for y in O]) == OI
            new = {m: [ZZ(x) for x in oco(elt(v) / al)] for m, v in co.items()}
            info.update({'generator_found': True, 'ideal_index': 1, 'ideal': None, 'least_ideals': 1})
            return new, info
    res = least_norm_ideals(I, O)
    assert res, "no integral ideal found in the class of I"
    idx, J, beta = res[0]
    beta = smallest(beta, unit_reduce(beta, [elt(v) for v in co.values()], oco, False),
                    lambda b: {m: [ZZ(x) for x in oco(b * elt(v))] for m, v in co.items()})
    new ={m: [ZZ(x) for x in oco(beta * elt(v))] for m, v in co.items()}
    assert zspan(list(new.values()) + [list(oco(y * z)) for y in O for z in [beta * elt(v) for v in S]]) == J
    info.update({'generator_found': False, 'ideal_index': int(idx), 'ideal': [[int(x) for x in v] for v in J], 'least_ideals': len(res)})
    return new, info


def content_index(vecs, Kd, B):
    """[H : I] for the ideal I of the Hecke ring H generated by the coefficients (coordinates vecs)."""
    if Kd is QQ:
        return 1
    S = zspan(vecs)
    Bi = B.inverse()
    elt = lambda v: Kd(list(vector(QQ, v) * B))
    prods = [list(vector(QQ, list(elt(v) * elt(w))) * Bi) for v in S for w in Matrix.identity(QQ, B.nrows()).rows()]
    I = zspan(prods)
    assert len(I) == B.nrows()
    return abs(Matrix(QQ, I).det())


def ideal_generator(J, els):
    """A generator of the ideal J of O_K, or None if none is found.  First an element of norm N(J)
    among the given generators of J and their sums and differences of two; then PARI's class group
    under GRH (Sage's default certifies it, which takes hours in degree 10-15).  A generator found
    either way is checked to generate J, so only a None depends on GRH."""
    nJ = J.norm()
    cands = list(els) + [x + s * y for i, x in enumerate(els) for y in els[i + 1:] for s in (1, -1)]
    for x in cands:
        if x != 0 and abs(x.norm()) == nJ and J.number_field().ideal(x) == J:
            return x
    if not J.is_principal(proof=False):
        return None
    # The compact form first: expanding PARI's generator can take hours or overflow the stack
    # (2.K.71.4.0.a.c, 2.K.145.4.0.a), while compact_generator takes seconds there.
    al = compact_generator(J)
    if al is None:
        try:
            alarm(GENERATOR_TIMEOUT)
            al = J.gens_reduced(proof=False)[0]
            cancel_alarm()
        except (PariError, AlarmInterrupt):
            cancel_alarm()
            raise
    assert J.number_field().ideal(al) == J
    return al


def famat_logs(bnf, fa, places, R):
    """log |s(x)| at the places s, for x = prod g_j^e_j given as a PARI factorization matrix fa."""
    K = places[0].domain()
    f = bnf.nf_get_pol()
    assert [ZZ(c) for c in f.Vecrev()] == [QQ(c) for c in K.polynomial().list()], "PARI uses another defining polynomial"
    v = f.variable()
    roots = [pari(s(K.gen())) for s in places]              # evaluated in PARI: Sage elements are slow
    one = pari(R(1))                                        # log of an exact rational has only 64 bits
    out = [pari(0)] * len(places)
    for j in range(int(fa.matsize()[0])):
        g = bnf.nfbasistoalg(fa[j, 0]).lift()
        e = fa[j, 1]
        out = [o + e * (g.subst(v, r) if g.type() == 't_POL' else g * one).abs().log() for o, r in zip(out, roots)]
    return [R(o.sage()) for o in out]


def balance_logs(la, Lu, w, R):
    """la - sum x_i l_i over integers x_i and unit log vectors l_i, nearly constant across the places:
    the log embeddings of a u for a unit u.  All in R: PARI's compact generators can have |log| ~ 1e24
    (2.K.145.4.0.a), where floats keep no digit and the x_i do not fit in an int64.  The unit logs are
    LLL-reduced first (scaled to integers); then x is the rounded least-squares solution against the
    weighted-centred logs, repeated while it moves."""
    if not Lu:
        return list(la)
    m, r = len(la), len(Lu)
    W = sum(w)
    sc = R(2)**200
    _, T = Matrix(ZZ, [[ZZ((x * sc).round()) for x in v] for v in Lu]).LLL(transformation=True)
    U = [[sum(T[i, j] * Lu[j][s] for j in range(r)) for s in range(m)] for i in range(r)]
    A = Matrix(R, U)
    G = A * A.transpose()
    t = list(la)
    for _ in range(20):
        c = sum(wi * ti for wi, ti in zip(w, t)) / W
        x = [ZZ(y.round()) for y in G.solve_right(A * vector(R, [ti - c for ti in t]))]
        if not any(x):
            break
        t = [ts - sum(xi * U[i][s] for i, xi in enumerate(x)) for s, ts in enumerate(t)]
    return t


def compact_generator(J, prec=3000, nsol=20000):
    """A generator of the principal ideal J found without expanding PARI's generator (that product
    can overflow the PARI stack, e.g. 2.K.61.4.0.a.c).  bnfisprincipal gives the generator a as a
    product of small elements; from its log embeddings l and those of the fundamental units (also in
    compact form), a unit u is chosen with l(a u) = t nearly balanced.  Then a u is a vector of length
    sqrt(n) in the lattice J embedded with the weights exp(-t_s), which is found by LLL and
    enumeration among the vectors of the same length; a vector of norm N(J) generating J is returned.
    None if none is found."""
    from sage.all import RealField
    from fpylll import IntegerMatrix, GSO, Enumeration, EnumerationError
    K = J.number_field()
    n = K.degree()
    R = RealField(prec)
    bnf = K.pari_bnf(proof=False)
    res = bnf.bnfisprincipal(J.pari_hnf(), 5)                  # 1: the generator, 4: in compact form
    if any(c != 0 for c in res[0]):
        return None
    places = K.places(prec=prec)
    w = [2 if s(K.gen()).imag() != 0 else 1 for s in places]
    la = famat_logs(bnf, res[1], places, R)
    U = bnf.bnfunits()[0]
    Lu = [famat_logs(bnf, U[i], places, R) for i in range(len(U) - 1)]     # the last one is torsion
    t = balance_logs(la, Lu, w, R)
    basis = [K(y) for y in J.basis()]
    # The balancing leaves t spread over the regulator scale (about 120 at 2.K.145.4.0.a), so the
    # weights exp(-t_s) span e^120; the scale keeps 60 bits at the smallest weight, or the lattice
    # rounds to a degenerate one (LLL then returns entries in {-1, 0, 1}).
    e = 60 + int((max(t) / R(2).log()).ceil())
    sc = R(2)**e
    def row(y):
        out = []
        for s, ts in zip(places, t):
            z = s(y) * (-ts).exp()
            out += [z.real(), z.imag()] if s(K.gen()).imag() != 0 else [z.real()]
        return [ZZ((v * sc).round()) for v in out]
    Mred, T = Matrix(ZZ, [row(y) for y in basis]).LLL(transformation=True)
    A = IntegerMatrix.from_matrix([list(r) for r in Mred.rows()])
    nJ = J.norm()
    elt = lambda co: sum(ZZ(c) * y for c, y in zip(co, basis))
    cands = [[int(T[i, j]) for j in range(n)] for i in range(n)]
    # mpfr: with large entries a double GSO leaves the exponent range and fplll aborts
    M = GSO.Mat(A, float_type="mpfr")
    M.update_gso()
    try:
        for _, co in Enumeration(M, nr_solutions=nsol).enumerate(0, n, float(2 * n), 2 * e):
            co = [int(round(c)) for c in co]
            cands.append([sum(co[i] * int(T[i, j]) for i in range(n)) for j in range(n)])
    except EnumerationError:
        pass
    for co in cands:
        y = elt(co)
        if y != 0 and abs(y.norm()) == nJ and K.ideal(y) == J:
            return y
    return None


def process_file(fname, stats):
    N, k, K, ds, prec = parse(fname)
    d = ds[0] if len(ds) == 1 else eigen_from_span(ds, K, N, k, prec)
    return normalize(N, k, K, d, prec, os.path.basename(fname))


def normalize(N, k, K, d, prec, name):
    """Check that the expansion d (coefficients in K) is an eigenvector, match it to a db orbit,
    and write it in that orbit's Hecke ring basis, normalized; see the module docstring."""
    lam, nchk = {}, {}
    for p in (2, 3, 5, 7, 11, 13):         # 7, 11, 13: where (2, 3, 5) leave two orbits (e.g. level 66)
        if N % p:
            x, nchk[p] = eigenvalue(p, d, N, k, prec)
            if x is not None:
                lam[p] = x
    assert lam, "no good p <= 13 gives an eigenvalue"
    try:
        f, h, Kd, B, s = match_orbit(N, k, K, lam)
    except AssertionError as e:
        if ': 0 db orbits match' in str(e):
            raise
        # several orbits share every good eigenvalue we can read (2.K.70.4.0.a.c, .e): add p || N
        for p in (2, 3, 5, 7, 11, 13):
            if N % p == 0 and N % (p * p):
                x, nchk[p] = eigenvalue(p, d, N, k, prec)
                if x is not None:
                    lam[p] = x
        f, h, Kd, B, s = match_orbit(N, k, K, lam)
    Bi = B.inverse()
    raw = {m: coordinates(c, Kd, B, Bi, s) for m, c in d.items() if c != 0}
    L = lcm([x.denominator() for v in raw.values() for x in v])
    G = gcd([ZZ(x * L) for v in raw.values() for x in v])
    scale = QQ(L) / G
    co = {m: [ZZ(x * scale) for x in v] for m, v in raw.items()}
    first = min(co, key=lambda m: (4 * m[0] * m[2] - m[1]**2, m))
    if next(x for x in co[first] if x) < 0:
        co = {m: [-x for x in v] for m, v in co.items()}
    idx = content_index(list(co.values()), Kd, B)
    order = {'multiplier_index': 1, 'order': None, 'generator_found': True, 'ideal_index': 1, 'ideal': None, 'least_ideals': 1}
    rational = {'multiplier_index': None, 'order': None, 'generator_found': None, 'ideal_index': None,
                'ideal': None, 'least_ideals': None, 'normalization': 'rational'}
    if getattr(Kd, '_qexp_rational_only', False):
        # no maximal order (hecke_field): coprime integer coordinates in H, unique up to sign
        order = dict(rational, reason='maximal order of the Hecke field unknown')
    else:
        try:
            if idx == 1 and Kd is not QQ:                         # unit content: only a unit of H is free
                elt = lambda v: Kd(list(vector(QQ, v) * B))
                hco = lambda y: vector(QQ, list(y)) * Bi
                coords = lambda a: {m: [ZZ(x) for x in hco(elt(v) / a)] for m, v in co.items()}
                al = smallest(Kd(1), unit_reduce(Kd(1), [elt(v) for v in co.values()], hco, True), coords)
                co = coords(al)
                if next(x for x in co[first] if x) < 0:
                    co = {m: [-x for x in v] for m, v in co.items()}
            elif idx != 1:
                co, order = normalize_order(co, Kd, B, Bi)       # now in O'-coordinates
                if next(x for x in co[first] if x) < 0:
                    co = {m: [-x for x in v] for m, v in co.items()}
        except (BnfUnavailable, UnitWalkTooLong) as e:
            # the class group and units within BNF_BUDGET, or a walk over O_K^*/O'^* of at most 2^20
            # cosets: no (co is still the rational scaling)
            order = dict(rational, reason=str(e))
    info = {'file': name, 'label': f['label'], 'level': N, 'weight': k, 'dim': B.nrows(),
            'prec': prec, 'nonzero': len(co), 'lambda_checked_at': {str(p): n for p, n in nchk.items()},
            'content_index': int(idx), 'max_abs': int(max(abs(x) for v in co.values() for x in v))}
    info.update(order)
    return N, k, f, co, prec, info


def classes(N, prec, k, coeffs_by_orbit):
    """The classes of the indices in the precision box, their representatives, and the
    coefficient of each orbit at each representative (checking det^k a(T) on each class)."""
    cls = {}
    for n in range(1, prec):
        for mm in range(1, prec - n):
            rmax = int((4 * N * n * mm) ** 0.5) + 1
            for r in range(-rmax, rmax + 1):
                if 4 * N * n * mm - r * r <= 0:
                    continue
                qf, tag, det = reduce_signed((mm, r, n), N)
                if CHECK_TAGS:
                    q0, t0, _ = legendre_reduce((mm, r, n), N)
                    assert (tuple(int(x) for x in q0), (int(t0[0]), int(t0[1]))) == (qf, tag), ((mm, r, n), q0, t0, qf, tag)
                if det == 0 and k % 2 == 0:
                    det = 1
                key = (qf, tag)
                cls.setdefault(key, []).append(((N * n, r, mm), int(det)))
    reps, values = {}, defaultdict(dict)
    bad = Counter()
    for key, members in cls.items():
        rep, rdet = min(members, key=lambda t: (t[0][0] // N + t[0][2], t[0][2], t[0][1], t[0][0]))
        reps[key] = rep
        for code, co in coeffs_by_orbit.items():
            dim = len(next(iter(co.values())))
            # a(T) = det^k a(class); det 0: a(T) = 0 if k is odd
            seen = {tuple((det**k) * x for x in co.get(m, [0] * dim)) for m, det in members if det}
            zero = all(not any(co.get(m, [])) for m, det in members if not det) or k % 2 == 0
            if len(seen) > 1 or not zero:
                bad[code] += 1
                continue
            v = seen.pop() if seen else (0,) * dim
            values[code][key] = [(rdet**k if rdet else 1) * x for x in v]
    return cls, reps, values, bad


def main(prefix, files):
    stats, infos = Counter(), []
    by_level = defaultdict(dict)
    for fn in files:
        N, k, f, co, prec, info = process_file(fn, stats)
        print(json.dumps(info), flush=True)
        infos.append(info)
        by_level[(N, k, prec)][f['hecke_orbit_code']] = co
    red_lines, coeff_lines, summary = [], [], []
    for (N, k, prec), orbits in sorted(by_level.items()):
        cls, reps, values, bad = classes(N, prec, k, orbits)
        disc = lambda key: 4 * reps[key][0] * reps[key][2] - reps[key][1]**2   # -disc of m x^2 + r x y + N n y^2
        keys = sorted(reps, key=lambda key: (disc(key), key))
        for i, key in enumerate(keys):
            A, r, m = reps[key]
            red_lines.append({'level': N, 'family': 'K', 'index': i, 'is_minimal': True, 'qf_legendre': list(key[0]),
                              'qf_tag': list(key[1]), 'qf_orbit_rep': [m, r, A]})
        for code, vals in values.items():
            for key in keys:
                if key in vals:
                    coeff_lines.append({'hecke_orbit_code': code, 'qf_legendre': list(key[0]), 'qf_tag': list(key[1]), 'coeff': [int(x) for x in vals[key]]})
        summary.append({'level': N, 'weight': k, 'classes': len(keys), 'sign_inconsistent': {str(c): n for c, n in bad.items()},
                        'big': sum(1 for l in coeff_lines if any(abs(x) > INT_MAX for x in l['coeff'])),
                        'overflow': sum(1 for l in coeff_lines if any(abs(x) >= NUMERIC_MAX for x in l['coeff']))})
        print(json.dumps(summary[-1]), flush=True)
    json.dump({'files': infos, 'levels': summary, 'reduction': red_lines, 'coeffs': coeff_lines}, open(prefix + '.json', 'w'))
    print("wrote %s.json: %d reduction rows, %d coefficient rows" % (prefix, len(red_lines), len(coeff_lines)))


if __name__ == '__main__':
    if sys.argv[1] == 'bnf':
        for label in sys.argv[2:]:
            save_bnf(label)
    else:
        main(sys.argv[1], sys.argv[2:])
