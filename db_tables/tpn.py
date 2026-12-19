"""T(nu) for nu = p^e, p a good prime (p not dividing N), on Fourier expansions of paramodular
forms of level N, from the upper triangular representatives of the double cosets of similitude nu:

    a(T; f | T(nu)) = nu^(2k-3) sum_D det(D)^(-k) sum_Y e(tr(S Y)) a(S),   S = D T D^t / nu,

D over Gamma_0(N) \\ {D : nu D^-1 integral}, represented by [[a, b N], [0, d]] (0 <= b < d: the
Hermite forms, with the upper right entry times N as _images does for T(p)), and Y over the
symmetric Y with Y D integral modulo Sym_2(Z): the inner sum is their number when
tr(S Y) is an integer for all of them, else 0.  T = [[C, B/2], [B/2, A]] for the index (A, B, C) =
(N n, r, m), as in _bad_images.  With e = 1 this is hecke() (checked).  The coefficients a(S) are
read through the classes (_ref), so T(nu) f is determined at an index when every S with a nonzero
weight has a class with a member in the box.  The arithmetic normalization nu^(2k-3) is that of
hecke(); how it relates to smf_hecke_nf.lambda_p_square is checked on known eigenforms."""
from sage.all import QQ, ZZ, Matrix, lcm
import qexp_from_eigenforms as Q

_COSETS, _PLANS = {}, {}


def _lattice_basis(D, nu):
    """A Z-basis (as (y11, y12, y22)) of {Y symmetric : Y D integral}, and its index over
    Sym_2(Z).  Y = X D^-1 with X integral and X D^-1 symmetric: one linear condition on X."""
    Di = D.inverse()
    # (X Di)[0,1] - (X Di)[1,0] in the entries x00, x01, x10, x11 of X
    c = [Di[0, 1], Di[1, 1], -Di[0, 0], -Di[1, 0]]
    den = lcm([x.denominator() for x in c])
    K = Matrix(ZZ, [[ZZ(den * x) for x in c]]).right_kernel().basis_matrix()
    ys = []
    for row in K.rows():
        Y = Matrix(QQ, 2, 2, list(row)) * Di
        ys.append((Y[0, 0], Y[0, 1], Y[1, 1]))
    L = Matrix(QQ, ys)
    return [tuple(r) for r in L.rows()], int(abs(1 / L.det()))


def _lattice_basis_brute(D, nu):
    pts = []
    for y1 in range(nu):
        for y2 in range(nu):
            for y3 in range(nu):
                Y = Matrix(QQ, [[y1, y2], [y2, y3]]) / nu
                if all(x in ZZ for x in (Y * D).list()):
                    pts.append((y1, y2, y3))
    L = Matrix(ZZ, pts + [(nu, 0, 0), (0, nu, 0), (0, 0, nu)]).echelon_form()
    L = L.matrix_from_rows([i for i in range(L.nrows()) if L.row(i) != 0])
    return [tuple(QQ(x) / nu for x in L.row(i)) for i in range(3)], len(pts)


def cosets(p, e, N):
    """[(D, Z-basis of the Y lattice, its index)] for nu = p^e."""
    key = (p, e, N)
    if key not in _COSETS:
        nu = p**e
        out = []
        for a in ZZ(nu).divisors():
            for d in ZZ(nu).divisors():
                for b in range(d):
                    if (nu * b) % (a * d):
                        continue
                    D = Matrix(QQ, [[a, b * N], [0, d]])
                    basis, size = _lattice_basis(D, nu)
                    out.append((D, basis, size))
        _COSETS[key] = out
    return _COSETS[key]


def _images(m, p, e, N, k):
    """[(index, weight)] of T(p^e) at the box index m (indices with weight 0 dropped)."""
    nu = p**e
    A, B, C = m
    T = Matrix(QQ, [[C, QQ(B) / 2], [QQ(B) / 2, A]])
    out = []
    for D, basis, size in cosets(p, e, N):
        S = D * T * D.transpose() / nu
        s11, s12, s22 = S[0, 0], S[0, 1], S[1, 1]
        if s11 not in ZZ or 2 * s12 not in ZZ or s22 not in ZZ or ZZ(s22) % N:
            continue
        if any((s11 * y1 + 2 * s12 * y2 + s22 * y3) not in ZZ for y1, y2, y3 in basis):
            continue
        w = QQ(nu)**(2 * k - 3) * D.det()**(-k) * size
        out.append(((int(s22), int(2 * s12), int(s11)), w))
    return out


def plan(p, e, N, k, prec):
    """{box index m: {box index m0: c}}: (T(p^e) f)(m) = sum c f(m0) where it is determined."""
    key = (p, e, N, k, prec)
    if key in _PLANS:
        return _PLANS[key]
    out = {}
    for m in Q.box(N, prec):
        row, ok = {}, True
        for i, w in _images(m, p, e, N, k):
            refs = Q._ref(i, p, N, k, prec, None)
            if refs is None:
                ok = False
                break
            for m0, c in refs:
                row[m0] = row.get(m0, 0) + w * c
        if ok:
            out[m] = {m0: c for m0, c in row.items() if c}
    _PLANS[key] = out
    return out


def hecke_pe(p, e, d, N, k, prec):
    return Q._apply(plan(p, e, N, k, prec), d)
