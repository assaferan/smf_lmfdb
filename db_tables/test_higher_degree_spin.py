"""
Checks of higher_degree_spin.py; no database query (the classical eigenvalues are Sage's).
From the lmfdb root (or any directory where smf_lmfdb imports):

    sage -python -m smf_lmfdb.db_tables.test_higher_degree_spin

  * degree 2, Saito-Kurokawa lifts [f, 2] + [1]: lambda(p) = a_f(p) + p^(k-1) + p^(k-2), and the
    spin L-function L(f, s) zeta(s-k+1) zeta(s-k+2) (its a_n up to 200);
  * degree 3, Miyawaki lifts of type I (Sym^2 g + f[2], g in S_k, f in S_(2k-4)) and II (g in
    S_(k-2), f in S_(2k-2)): lambda(p) = a_g(p) (a_f(p) + p^(k-2) + p^(k-3)), resp.
    a_g(p) (a_f(p) + p^(k-1) + p^(k-2)), and the spin L-function L(f x g, s) L(g, s-k+3) L(g, s-k+2)
    (type I), its a_n up to 60;
  * degree 4, Ikeda lifts f[4] + [1], f in S_(2k-4): the spin L-function zeta(s-w/2+2) ... zeta(s-w/2-2)
    L(f, s-k+4) ... L(f, s-k+1) L(Sym^2 f, s), w = 4k - 10, and Miyawaki lifts f[2] + h[2] + [1]:
    lambda(p) = (a_f(p) + p^(k-1) + p^(k-2)) (a_h(p) + p^(k-3) + p^(k-4));
  * the legacy smf_ev eigenvalues lambda(2): Sp6Z.12_Miyawaki -47808 (equal); Sp8Z.k_Ikeda,
    Sp8Z.k_Miyawaki: 64 times ours (the Poor-Yuen data uses another normalization of T(p), off
    by p^6 = p^(n(n-1)/2); see the schema note);
  * the Ramanujan check (every spin value has the absolute value prescribed by the parameter).
"""
from sage.all import ZZ, QQ, CuspForms, PowerSeriesRing, prime_range

from smf_lmfdb.db_tables.higher_degree_spin import (
    spin_monomials, hecke_eigenvalue, dirichlet_coefficients, ramanujan_check, degree_w)

_EIG = {}


def eigenforms(wt):
    """[(label, {p: a_p})] of S_wt(SL_2(Z)) for the rational eigenforms (dimension-1 spaces)."""
    if wt not in _EIG:
        S = CuspForms(1, wt, prec=210)
        assert S.dimension() == 1, wt
        f = S.basis()[0].qexp(210)
        _EIG[wt] = {p: ZZ(f[p]) for p in prime_range(210)}
    return _EIG[wt]


def ap_of(labels):
    return lambda p: {lab: QQ(eigenforms(int(lab.split('.')[1]))[p]) for lab in labels}


def lam(n, k, param, p):
    labels, mons = spin_monomials(param, n)
    return hecke_eigenvalue(n, k, labels, mons, p, ap_of(labels)(p))


def euler_product(factors, nmax):
    """a_1..a_nmax of prod_p 1/P_p(p^-s), factors(p) = the polynomial P_p(X)."""
    R = PowerSeriesRing(QQ, 'X', default_prec=12)
    local = {}
    for p in prime_range(nmax + 1):
        e = 0
        while p ** (e + 1) <= nmax:
            e += 1
        s = (1 / factors(p, R.gen())).add_bigoh(e + 1)
        local[p] = [s[i] for i in range(e + 1)]
    out = []
    for m in range(1, nmax + 1):
        x = QQ(1)
        for p, e in ZZ(m).factor():
            x *= local[p][e]
        out.append(x)
    return out


def test_saito_kurokawa():
    for k in (10, 12, 14):
        f = '1.%d.a.a' % (2 * k - 2)
        param = [[f, 2], ['1', 1]]
        a = eigenforms(2 * k - 2)
        for p in prime_range(100):
            assert lam(2, k, param, p) == a[p] + p ** (k - 1) + p ** (k - 2), (k, p)
        labels, mons = spin_monomials(param, 2)
        an = dirichlet_coefficients(2, k, labels, mons, 200, ap_of(labels))
        w = 2 * k - 3
        ref = euler_product(lambda p, X: (1 - a[p] * X + p ** (2 * k - 3) * X ** 2) * (1 - p ** (k - 1) * X) * (1 - p ** (k - 2) * X), 200)
        assert an == ref, k
        assert w == degree_w(2, k)


def test_miyawaki_3():
    # type I: g in S_k, f in S_(2k-4); type II: g in S_(k-2), f in S_(2k-2).  Rational cases.
    for k, typ, g, f in [(12, 1, 12, 20), (14, 2, 12, 26)]:
        param = [['1.%d.a.a' % f, 2], ['sym2:1.%d.a.a' % g, 1]]
        ag, af = eigenforms(g), eigenforms(f)
        shift = (k - 2, k - 3) if typ == 1 else (k - 1, k - 2)
        for p in prime_range(100):
            assert lam(3, k, param, p) == ag[p] * (af[p] + p ** shift[0] + p ** shift[1]), (k, p)
    # the spin L-function of type I, k = 12: L(f x g, s) L(g, s-9) L(g, s-10)
    k, g, f = 12, 12, 20
    param = [['1.%d.a.a' % f, 2], ['sym2:1.%d.a.a' % g, 1]]
    ag, af = eigenforms(g), eigenforms(f)
    labels, mons = spin_monomials(param, 3)
    an = dirichlet_coefficients(3, k, labels, mons, 60, ap_of(labels))

    def rs(p, X):
        # 1 / L_p(f x g) = prod (1 - alpha beta X) over the four products of the roots
        A, B, c, d = ag[p], af[p], p ** (g - 1), p ** (f - 1)
        return (1 - A * B * X + (A ** 2 * d + B ** 2 * c - 2 * c * d) * X ** 2 - A * B * c * d * X ** 3 + c ** 2 * d ** 2 * X ** 4)

    def fac(p, X):
        Lg = lambda s: 1 - ag[p] * p ** s * X + p ** (g - 1) * p ** (2 * s) * X ** 2
        return rs(p, X) * Lg(k - 3) * Lg(k - 2)
    assert an == euler_product(fac, 60)


def test_degree_4():
    for k in (8, 10, 12):
        f = 2 * k - 4
        param = [['1.%d.a.a' % f, 4], ['1', 1]]
        a = eigenforms(f)
        for p in prime_range(60):
            ref = a[p] ** 2 - p ** (2 * k - 5) + p ** (2 * k - 7) * sum(p ** i for i in range(5)) + a[p] * sum(p ** (k - i) for i in range(1, 5))
            assert lam(4, k, param, p) == ref, (k, p)
        labels, mons = spin_monomials(param, 4)
        an = dirichlet_coefficients(4, k, labels, mons, 40, ap_of(labels))
        w = degree_w(4, k)

        def fac(p, X):
            A, c = a[p], p ** (f - 1)
            zeta = 1
            for i in range(-2, 3):
                zeta *= 1 - p ** (w // 2 + i) * X
            Lf = 1
            for s in range(k - 4, k):
                Lf *= 1 - A * p ** s * X + c * p ** (2 * s) * X ** 2
            sym2 = 1 - (A ** 2 - c) * X + c * (A ** 2 - c) * X ** 2 - c ** 3 * X ** 3   # roots alpha^2, c, alpha-bar^2
            return zeta * Lf * sym2
        assert an == euler_product(fac, 40), k
    for k, f, h in [(12, 22, 18), (14, 26, 22)]:
        param = [['1.%d.a.a' % f, 2], ['1.%d.a.a' % h, 2], ['1', 1]]
        af, ah = eigenforms(f), eigenforms(h)
        for p in prime_range(100):
            assert lam(4, k, param, p) == (af[p] + p ** (k - 1) + p ** (k - 2)) * (ah[p] + p ** (k - 3) + p ** (k - 4)), (k, p)


def test_legacy():
    assert lam(3, 12, [['1.20.a.a', 2], ['sym2:1.12.a.a', 1]], 2) == -47808
    legacy4 = {('I', 8): 552960, ('I', 10): 30412800, ('I', 12): 351866880, ('M', 12): 42762240}
    for (t, k), v in legacy4.items():
        param = [['1.%d.a.a' % (2 * k - 4), 4], ['1', 1]] if t == 'I' else [['1.%d.a.a' % (2 * k - 2), 2], ['1.%d.a.a' % (2 * k - 6), 2], ['1', 1]]
        assert 64 * lam(4, k, param, 2) == v, (t, k)


def test_ramanujan():
    for n, k, param in [(2, 10, [['1.18.a.a', 2], ['1', 1]]), (3, 12, [['1.20.a.a', 2], ['sym2:1.12.a.a', 1]]),
                        (4, 8, [['1.12.a.a', 4], ['1', 1]]), (4, 12, [['1.22.a.a', 2], ['1.18.a.a', 2], ['1', 1]])]:
        labels, mons = spin_monomials(param, n)
        for p in prime_range(100):
            ap = ap_of(labels)(p)
            x = hecke_eigenvalue(n, k, labels, mons, p, ap)
            assert not ramanujan_check(n, k, labels, mons, p, {l: complex(v) for l, v in ap.items()}, complex(x)), (n, k, p)


if __name__ == '__main__':
    for name, func in list(globals().items()):
        if name.startswith('test_'):
            func()
            print(name, 'ok', flush=True)
