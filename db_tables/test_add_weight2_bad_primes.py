"""
Checks of add_weight2_bad_primes.py; no database query.
From the lmfdb root (lmfdb must import; any config):

    sage -python -m smf_lmfdb.db_tables.test_add_weight2_bad_primes
"""
from sage.all import QQ, PolynomialRing, prime_range

from smf_lmfdb.db_tables.add_weight2_bad_primes import PROVEN_PARAMODULAR, local_k2


def test_lift_factor():
    """A Gritsenko lift of f (weight 2, a_p(f) = -eps): Q_p = (1 - x)(1 - p x)(1 + eps x)."""
    x = PolynomialRing(QQ, 'x').gen()
    for p in prime_range(50):
        for eps in (1, -1):
            lam, mu, fac = local_k2(p, eps, 1 + p - eps)
            assert sum(c * x**i for i, c in enumerate(fac)) == (1 - x) * (1 - p * x) * (1 + eps * x)
            assert lam == QQ((p + 1) * (p - eps)) / p and mu == -eps * QQ(p + 1) / p


def test_proven_g():
    """The three proven paramodular orbits: the bad factors of g2c 277.a, 353.a, 587.a."""
    assert sorted(PROVEN_PARAMODULAR.values()) == ['277.a', '353.a', '587.a']
    for p, eps, fac in [(277, 1, [1, -7, 269, 277]), (353, 1, [1, 10, 362, 353]), (587, -1, [1, 35, 551, -587])]:
        lam, mu, mine = local_k2(p, eps, -fac[1])
        assert [int(c) for c in mine] == fac
    assert str(local_k2(277, 1, 7)[0]) == '1938/277'


if __name__ == "__main__":
    test_lift_factor()
    test_proven_g()
    print("ok")
