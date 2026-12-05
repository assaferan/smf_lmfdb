"""
The classes of the Fourier indices of paramodular forms, without the lmfdb imports of
fourier_tables and qexp_from_eigenforms, so that scripts run where the db is not available (the
Jacobi restriction on lovelace).  The index (N n, r, m) is the binary form m x^2 + r x y + N n y^2;
reduce_signed_fast((m, r, n), N) gives (qf_legendre, qf_tag, sign) with a(T) = sign^k a(class),
the same as qexp_from_eigenforms.reduce_signed (checked on 150000 indices of five levels).
"""
from sage.all import ZZ, Matrix, MatrixSpace, pari


def P1N_lex_minimize(vec, level):
    #surely there is a more clever way?
    a = vec[0,0] % level
    if a != 0:
        d = a.gcd(level) % level
        # need u such that a*u = d mod level, i.e. (a/d)*u = 1 mod (level/d)
        u = (a // d).inverse_mod(level // d)
        while not u.gcd(level) == 1:
            u += (level // d)
        res = (u * vec) % level
        if d != 1:
            # now can multiply b by any v such that dv = d mod level, ie v=1 mod
            # level/d result satisfies b' = b mod level/d, but not an equivalence.
            # Could do a more clever thing but it's complicated (multiplicative
            # structure of (Z/2^kZ)^*, etc
            mults = [(1 + (level // d) * i) for i in range(d)
                     if ZZ(level).gcd(1 + (level // d) * i) == 1]
            b = res[1, 0]
            m = b
            for u in mults:
                m = min(m, (u * b) % level)
            res[1,0] = m
    else:
        b = vec[1,0] % level
        d = b.gcd(level)
        res = Matrix([[0],[d]])
    return res


_AUTS = {}


def _gauss(a, b, c):
    """The reduced form (|b| <= a <= c, b >= 0 if |b| = a or a = c) of a x^2 + b x y + c y^2 > 0
    and M in SL_2(Z) taking it there (M^T [[2a, b], [b, 2c]] M is the reduced Gram matrix)."""
    M = [[1, 0], [0, 1]]
    while True:
        if c < a:
            a, b, c = c, -b, a
            M = [[M[0][1], -M[0][0]], [M[1][1], -M[1][0]]]
            continue
        if not -a < b <= a:
            t = (a - b) // (2 * a)            # b + 2 t a in (-a, a]
            a, b, c = a, b + 2 * t * a, a * t * t + b * t + c
            M = [[M[0][0], M[0][0] * t + M[0][1]], [M[1][0], M[1][0] * t + M[1][1]]]
            continue
        if a == c and b < 0:
            a, b, c = c, -b, a
            M = [[M[0][1], -M[0][0]], [M[1][1], -M[1][0]]]
            continue
        return (a, b, c), M


def reduce_signed_fast(abc, N):
    """reduce_signed without PARI's isometry search: the reduction u comes from _gauss, and the
    automorphisms of each reduced form are computed once.  Same (qf, tag, sign) as reduce_signed
    (checked on the box and the Hecke images of several levels)."""
    a, b, c = abc
    S = MatrixSpace(ZZ, 2, 2)
    (ap, bp, cp), M = _gauss(int(a), int(b), int(N * c))
    if (ap, bp, cp) not in _AUTS:
        m2 = S([2 * ap, bp, bp, 2 * cp])
        _AUTS[(ap, bp, cp)] = [S(v) for v in pari.qfauto(m2)[1]]
    auts = _AUTS[(ap, bp, cp)]
    Mi = S([M[1][1], -M[0][1], -M[1][0], M[0][0]])      # M^(-1), det M = 1: plays u^(-1) of reduce_signed
    key = lambda v: (int(v[0, 0]), int(v[1, 0]))
    v0 = P1N_lex_minimize(Mi * Matrix([[0], [1]]), N)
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
    sign = 0 if len(ds) == 2 else ds.pop()           # det(u) = 1
    return (ap, bp, cp), tag, sign
