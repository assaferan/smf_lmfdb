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


_AUT_GROUPS = {}


def _to_reduced(a, b, c):
    """(R, M): R = (a', b', c') the reduced form of a x^2 + b x y + c y^2 and M in SL_2(Z) with
    M^T [[2a, b], [b, 2c]] M = [[2a', b'], [b', 2c']]."""
    R, M = _gauss(int(a), int(b), int(c))
    S = MatrixSpace(ZZ, 2, 2)
    M = S([M[0][0], M[0][1], M[1][0], M[1][1]])
    G = lambda x, y, z: S([2 * x, y, y, 2 * z])
    assert M.transpose() * G(a, b, c) * M == G(*R)
    return R, M


def class_transform(abc, rep, N):
    """U in GL_2(Z) with N | U[0, 1] and U^T T_rep U = T, for indices abc and rep of one class
    (T = [[a, b/2], [b/2, N c]]); None if there is none.  The group of such U preserves N | T[1, 1],
    and for a paramodular form of weight det^k Sym^j its Fourier coefficients satisfy
    a(U^T T U) = det(U)^k Sym^j(U^T) a(T); for j = 0 this is a(T) = det(U)^k a(rep), the sign of
    reduce_signed_fast.  U = M_rep g M_T^(-1) with M_rep, M_T the reductions to the common reduced
    form R and g an automorphism of R (checked on every index n + m < 16 of 2.K.N.3.2.a.a,
    N = 19, 23, 29, 31)."""
    a, b, c = abc
    Rt, Mt = _to_reduced(a, b, N * c)
    Rr, Mr = _to_reduced(rep[0], rep[1], N * rep[2])
    if Rt != Rr:
        return None
    if Rt not in _AUT_GROUPS:
        # qfauto gives generators; U may be any element of the group (of order 12 at most)
        x, y, z = Rt
        S = MatrixSpace(ZZ, 2, 2)
        gens = [S(v) for v in pari.qfauto(S([2 * x, y, y, 2 * z]))[1]]
        one = S(1)
        one.set_immutable()
        grp = {one}
        todo = [one]
        while todo:
            h = todo.pop()
            for g in gens:
                gh = g * h
                gh.set_immutable()
                if gh not in grp:
                    grp.add(gh)
                    todo.append(gh)
        _AUT_GROUPS[Rt] = list(grp)
    Mti = Mt.inverse()
    for g in _AUT_GROUPS[Rt]:
        U = Mr * g * Mti
        if U[0, 1] % N == 0:
            return U.change_ring(ZZ)
    return None


def act(coeff, U, k, j):
    """det(U)^k Sym^j(U^T) on a stored coefficient: a(U^T T U) from a(T).

    coeff is the (j + 1) x d array of a vector-valued coefficient: row i holds the Hecke-ring
    coordinates of the coefficient of x^(j - i) y^i of the polynomial P(x, y) (for j = 2,
    P = (x, y) M (x, y)^T = M11 x^2 + 2 M12 x y + M22 y^2).  The representation is
    rho(g) P(x, y) = det(g)^k P((x, y) g), and a(U^T T U) = rho(U^T) a(T), i.e. the substitution
    (x, y) -> (U00 x + U01 y, U10 x + U11 y).  For j = 0 this is det(U)^k a(T)."""
    from sage.all import PolynomialRing
    R = PolynomialRing(ZZ, ['x', 'y'])
    x, y = R.gens()
    u00, u01, u10, u11 = [ZZ(c) for c in (U[0, 0], U[0, 1], U[1, 0], U[1, 1])]
    X, Y = u00 * x + u01 * y, u10 * x + u11 * y
    s = ZZ(u00 * u11 - u01 * u10) ** k
    images = [s * X**(j - i) * Y**i for i in range(j + 1)]
    d = len(coeff[0])
    out = [[0] * d for _ in range(j + 1)]
    for i, P in enumerate(images):
        for (ex, ey), c in P.dict().items():
            row = out[ey]
            for t in range(d):
                row[t] += int(c) * int(coeff[i][t])
    return out
