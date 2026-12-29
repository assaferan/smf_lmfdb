"""
Checks of the normalization of add_hecke_cc by the degree of the form; no database query (the
classical eigenvalues are Sage's).  From the lmfdb root (or any directory where smf_lmfdb imports):

    sage -python -m smf_lmfdb.db_tables.test_add_hecke_cc_degree

  * degree 3, weight 12 (Miyawaki's F_12, Sym^2 g + f[2], g = Delta, f in S_20):
    lambda_p = a_g(p) (a_f(p) + p^10 + p^9) (lambda_2 = -47808) is normalized by p^15,
    w = nk - n(n+1)/2 = 30, which makes it a_g(p)/p^(11/2) (a_f(p)/p^(19/2) + p^(1/2) + p^(-1/2)),
    the unitary normalization of the pieces of its Arthur parameter; no lambda_{p^2};
  * degree 2, weight (12, 0) (the Saito-Kurokawa lift of f in S_22): still p^(21/2), with lambda_{p^2};
  * the omf5 and CovariantsBinarySextics matching skips the forms of degree > 2.
"""
from sage.all import ZZ, QQ, CuspForms, prime_range

from smf_lmfdb.db_tables import add_hecke_cc as hcc

hcc.sage_imports()


def ap(wt):
    S = CuspForms(1, wt, prec=100)
    assert S.dimension() == 1, wt
    f = S.basis()[0].qexp(100)
    return {p: ZZ(f[p]) for p in prime_range(100)}


def newform(label, weight, degree=None):
    f = {'label': label, 'hecke_orbit_code': 1, 'family': 'K', 'level': 1, 'weight': weight, 'dim': 1,
         'char_orbit_index': 1, 'hecke_orbit': 1}
    if degree is not None:
        f['degree'] = degree
    return f


def hecke_nf(lam, lam2=None):
    """An smf_hecke_nf row of an orbit with field Q (basis [1])."""
    h = {'hecke_orbit_code': 1, 'field_poly': [0, 1], 'hecke_ring_numerators': None,
         'hecke_ring_denominators': None, 'lambda_p': [[lam[p]] for p in prime_range(100)]}
    if lam2 is not None:
        h['lambda_p_square'] = [[lam2[p]] for p in prime_range(10)]
    return h


def test_motivic_weight():
    assert hcc.motivic_weight(newform('3.K.1.12.0.a.a', [12, 0], 3)) == 30
    assert hcc.motivic_weight(newform('3.K.1.12.0.a.a', [12, 0])) == 30           # degree from the label
    assert hcc.motivic_weight(newform('4.K.1.8.0.a.a', [8, 0], 4)) == 22
    assert hcc.motivic_weight(newform('2.K.1.12.0.a.a', [12, 0], 2)) == 21
    assert hcc.motivic_weight(newform('2.K.61.3.2.a.a', [3, 2], 2)) == 5


def test_degree_3():
    k = 12
    g, f = ap(k), ap(2 * k - 4)
    lam = {p: g[p] * (f[p] + p ** (k - 2) + p ** (k - 3)) for p in prime_range(100)}
    assert lam[2] == -47808
    for degree in (3, None):
        rows = hcc.exact_rows(newform('3.K.1.12.0.a.a', [k, 0], degree), hecke_nf(lam, lam))
        assert len(rows) == 1 and rows[0]['label'] == '3.K.1.12.0.a.a.1.1'
        lp = rows[0]['lambda_p_normalized']
        assert abs(lp[0][0] - (-47808 / 2 ** 15)) < 1e-12 and lp[0][1] == 0, lp[0]
        for p, (re, im) in zip(prime_range(100), lp):
            unit = (g[p] / p ** 5.5) * (f[p] / p ** 9.5 + p ** 0.5 + p ** -0.5)
            assert abs(re - float(QQ(lam[p]) / p ** 15)) < 1e-12 * max(1, abs(re)) and im == 0, p
            assert abs(re - unit) < 1e-9 * max(1, abs(unit)), (p, re, unit)
        # no lambda_{p^2} in degree > 2, even if the row has some
        assert rows[0]['lambda_p_square_normalized'] is None


def test_degree_2():
    k = 12
    f = ap(2 * k - 2)
    # Saito-Kurokawa: lambda(p) = a_f(p) + p^(k-1) + p^(k-2)
    lam = {p: f[p] + p ** (k - 1) + p ** (k - 2) for p in prime_range(100)}
    lam2 = {p: p ** 20 for p in prime_range(10)}
    rows = hcc.exact_rows(newform('2.K.1.12.0.a.a', [k, 0], 2), hecke_nf(lam, lam2))
    lp, lp2 = rows[0]['lambda_p_normalized'], rows[0]['lambda_p_square_normalized']
    for p, (re, _) in zip(prime_range(100), lp):
        assert abs(re - float(QQ(lam[p]) / p ** 10) / p ** 0.5) < 1e-12 * max(1, abs(re)), p
    assert lp2 is not None and all(abs(re - p ** -1) < 1e-15 for p, (re, _) in zip(prime_range(10), lp2))


def test_degree_2_sources_only():
    big = dict(newform('3.K.1.18.0.a.a', [18, 0], 3), dim=21, hecke_orbit_code=5)
    B = hcc.ball_part([], [big], {5: big})
    assert not B['rows'] and not B['problems'] and not B['unmatched']
    # the CovariantsBinarySextics data (here a directory that does not exist) is not looked up
    L = hcc.level1_part('/nonexistent', [big])
    assert not L['rows'] and not L['problems'], L['problems']
    two = dict(newform('2.K.1.18.0.a.a', [18, 0], 2), dim=21, hecke_orbit_code=6)
    L = hcc.level1_part('/nonexistent', [two])
    assert len(L['problems']) == 1 and 'no CovariantsBinarySextics data' in L['problems'][0][1], L['problems']


if __name__ == '__main__':
    for name, func in list(globals().items()):
        if name.startswith('test_'):
            func()
            print(name, 'ok', flush=True)
