"""
Checks of add_twists.py on made-up rows; no database query.
From the lmfdb root (lmfdb must import; any config):

    sage -python -m smf_lmfdb.db_tables.test_add_twists
"""
from sage.all import QQ, kronecker_symbol, prime_range

from smf_lmfdb.db_tables.add_twists import (Eigen, build, classes, discriminants, find_twists, hecke_orbit_index,
                                            incomplete_levels, twist_level_possible)

PS = prime_range(100)


def form(label, level, traces, dim=1, T='G', family='K', weight=(3, 0)):
    return {'id': hash(label) % 10**6, 'label': label, 'level': level, 'weight': list(weight), 'family': family,
            'dim': dim, 'aut_rep_type': T, 'char_order': 1, 'trace_lambda_p': traces}


def hnf(poly, vals):
    """ vals: list of coordinate lists in the power basis, one per prime of PS """
    return {'field_poly': poly, 'hecke_ring_power_basis': True, 'hecke_ring_numerators': None,
            'hecke_ring_denominators': None, 'lambda_p': vals}


def test_helpers():
    assert [hecke_orbit_index(l) for l in ['2.K.5.3.0.a.a', '2.K.5.3.0.a.z', '2.K.5.3.0.a.ba']] == [1, 26, 27]
    assert discriminants(1) == [-4, -8, 8]
    assert discriminants(3) == [-3, -4, -8, 8, 12, -24, 24]
    sp = [{'family': 'K', 'weight': [3, 0], 'level': N, 'num_forms': None if N == 5 else 1, 'new_cusp_dim': 1}
          for N in range(1, 8)]
    assert incomplete_levels(sp) == {('K', (3, 0)): {5}}
    assert twist_level_possible(3, 27) and twist_level_possible(5, 5 * 81) and twist_level_possible(1, 256)
    assert not twist_level_possible(9, 18) and not twist_level_possible(4, 12) and not twist_level_possible(5, 5 * 27)


def test_twist_pair_and_self_twist():
    # f over Q(sqrt 5) at level 3 and g = f (x) chi_-3 at level 27, with the conjugate embedding;
    # h at level 7 with lambda_p = 0 at the p inert in Q(sqrt -7): a self-twist by chi_-7
    a = [(p % 7 + 1, (p % 3) + 1) for p in PS]       # lambda_p(f) = x + y sqrt5 (power basis of x^2 - 5)
    lf = [None if p == 3 else [x, y] for p, (x, y) in zip(PS, a)]
    lg = [None if p == 3 else [kronecker_symbol(-3, p) * x, -kronecker_symbol(-3, p) * y] for p, (x, y) in zip(PS, a)]
    lh = [None if p == 7 else ([0] if kronecker_symbol(-7, p) == -1 else [p + 1]) for p in PS]
    rows = [form('2.K.3.3.0.a.a', 3, [None if v is None else 2 * v[0] for v in lf], dim=2),
            form('2.K.27.3.0.a.b', 27, [None if v is None else 2 * v[0] for v in lg], dim=2),
            form('2.K.7.3.0.a.a', 7, [None if v is None else v[0] for v in lh])]
    data = {'2.K.3.3.0.a.a': (hnf([-5, 0, 1], lf), 3), '2.K.27.3.0.a.b': (hnf([-5, 0, 1], lg), 27),
            '2.K.7.3.0.a.a': (hnf([0, 1], lh), 7)}
    eig = {l: Eigen(h, N) for l, (h, N) in data.items()}
    confirmed, unconfirmed, rejected = find_twists(rows, eig.get)
    assert confirmed[('2.K.3.3.0.a.a', '2.K.27.3.0.a.b', -3)] == 'other'
    assert confirmed[('2.K.27.3.0.a.b', '2.K.3.3.0.a.a', -3)] == 'other'
    assert confirmed[('2.K.7.3.0.a.a', '2.K.7.3.0.a.a', -7)] == 'id'
    assert not unconfirmed, unconfirmed
    complete = {('K', (3, 0)): set()}
    cls = classes(rows, confirmed, unconfirmed, complete)
    assert cls['2.K.27.3.0.a.b'] == (False, '2.K.3.3.0.a.a', 3), cls
    assert cls['2.K.3.3.0.a.a'] == (True, '2.K.3.3.0.a.a', 3)
    chars = {1: ('1.a', 1), -3: ('3.b', 2), -7: ('7.b', 2)}
    twists, nf = build(rows, confirmed, unconfirmed, cls, chars)
    assert len(twists) == 3 + 2 + 1
    h = nf['2.K.7.3.0.a.a']
    assert (h['inner_twist_count'], h['self_twist_discs'], h['is_cm'], h['self_twist_type'], h['has_non_self_twist']) \
        == (2, [-7], True, 1, 0), h
    assert h['inner_twists'] == [[1, 1, 1, 1, 1, 1, 1], [0, 1, 7, 2, -1, 2, -7]]
    # without eigenvalues the pair is only a candidate, and nothing is claimed about the forms
    confirmed, unconfirmed, rejected = find_twists(rows[:2], lambda l: None)
    assert not confirmed and len(unconfirmed) == 1
    cls = classes(rows[:2], confirmed, unconfirmed, complete)
    assert cls['2.K.27.3.0.a.b'] == (None, None, None)
    # incomplete lower levels where no twist can be (exponent 0 against 1 at 3 and at 7): known
    cls = classes(rows, *find_twists(rows, eig.get)[:2], {('K', (3, 0)): {1, 2, 4, 6}})
    assert cls['2.K.3.3.0.a.a'] == (True, '2.K.3.3.0.a.a', 3) and cls['2.K.7.3.0.a.a'] == (True, '2.K.7.3.0.a.a', 7)
    # an incomplete level where the minimal twist can be (level 9 < 27, exponents 2 and 3): not known
    rows27 = [rows[1]]
    cls = classes(rows27, {}, [], {('K', (3, 0)): {9}})
    assert cls['2.K.27.3.0.a.b'] == (None, None, None), cls
    cls = classes(rows27, {}, [], {('K', (3, 0)): set()})
    assert cls['2.K.27.3.0.a.b'] == (True, '2.K.27.3.0.a.b', 27), cls

def test_equal_traces_not_twist():
    # the same traces, different eigenvalues (as 2.K.748.3.0.a.b and .c): rejected
    lf = [[1, 1] for p in PS]
    lg = [[1, 3] for p in PS]
    rows = [form('2.K.5.3.0.a.a', 5, [2] * len(PS), dim=2), form('2.K.5.3.0.a.b', 5, [2] * len(PS), dim=2)]
    eig = {'2.K.5.3.0.a.a': Eigen(hnf([-3, 0, 1], lf), 5), '2.K.5.3.0.a.b': Eigen(hnf([-3, 0, 1], lg), 5)}
    confirmed, unconfirmed, rejected = find_twists(rows, eig.get)
    assert not confirmed and ('2.K.5.3.0.a.a', '2.K.5.3.0.a.b', 1) in rejected, (confirmed, rejected)


if __name__ == "__main__":
    test_helpers()
    test_twist_pair_and_self_twist()
    test_equal_traces_not_twist()
    print("3 tests passed")
