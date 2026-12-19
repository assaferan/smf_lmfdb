"""
Checks of the labelling in add_paramodular_weights.py (--old-labels, --complete) on made-up rows;
no database query.  From the lmfdb root (lmfdb must import; any config):

    sage -python -m smf_lmfdb.db_tables.test_add_paramodular_weights
"""
from smf_lmfdb.db_tables.add_paramodular_weights import (completion_numbering, label_scheme, match_stored,
                                                         merge_space_lists, relabel)
from smf_lmfdb.db_tables.common_populate import make_orbit_code, number_by_type, old_numbering

K, J, N = 16, 0, 2
SPACE = '2.K.2.16.0.a'


def row(tmp, T, dim, tl):
    return {'label': tmp, 'space_label': SPACE, 'aut_rep_type': T, 'dim': dim, 'trace_lambda_p': tl,
            'traces': None, 'degree': 2, 'family': 'K', 'level': N, 'weight': [K, J], 'char_orbit_index': 1}


# a G orbit and a P orbit, as level_rows makes them (populate labels); NULL at p = 2 | N
G = row('tmp.a', 'G', 1, [None, 5, 7])
P = row('tmp.b', 'P', 1, [None, 9, 11])
ROWS = [G, P]
# the stored P row, in the old scheme, with its value at p = 2 from add_bad_primes
CODE_P = make_orbit_code(2, 'K', N, K, J, 1, 1)
STORED_P = {'label': SPACE + '.a', 'aut_rep_type': 'P', 'dim': 1, 'trace_lambda_p': [3, 9, 11],
            'hecke_orbit': 1, 'hecke_orbit_code': CODE_P}


def test_label_scheme():
    assert label_scheme('2.K.2.16.0.a.a') == 'old'
    assert label_scheme('2.K.2.16.0.G.a.a') == 'type'


def test_old_numbering():
    old = old_numbering(ROWS, K, J)
    # numbered together by (dim, traces), then type: 7-part labels, codes without type bits
    assert old['tmp.a'] == (SPACE + '.a', 1, make_orbit_code(2, 'K', N, K, J, 1, 1))
    assert old['tmp.b'] == (SPACE + '.b', 2, make_orbit_code(2, 'K', N, K, J, 1, 2))
    new = number_by_type(ROWS)
    assert new['tmp.a'][0] == '2.K.2.16.0.G.a.a' and new['tmp.b'][0] == '2.K.2.16.0.P.a.a'


def test_match_stored():
    m, why = match_stored([STORED_P], ROWS, N)
    assert why is None and m == {SPACE + '.a': 1}
    # a stored trace at a good prime that differs: no match
    bad = dict(STORED_P, trace_lambda_p=[3, 9, 13])
    m, why = match_stored([bad], ROWS, N)
    assert m is None and 'matches 0' in why
    # two identical regenerated forms: ambiguous
    m, why = match_stored([STORED_P], ROWS + [row('tmp.c', 'P', 1, [None, 9, 11])], N)
    assert m is None and 'matches 2' in why


def test_completion_old_labels():
    # the missing G orbit goes after the stored P row (.a): .b, and the P row keeps .a
    mp = completion_numbering([STORED_P], [G], K, J, True)
    assert mp == {'tmp.a': (SPACE + '.b', 2, make_orbit_code(2, 'K', N, K, J, 1, 2))}
    rows, hrows = relabel([dict(G), dict(P)], [{'label': 'tmp.a', 'hecke_orbit_code': None}], mp)
    assert [r['label'] for r in rows] == [SPACE + '.b'] and hrows[0]['label'] == SPACE + '.b'
    assert hrows[0]['hecke_orbit_code'] != CODE_P


def test_completion_type_labels():
    stored = dict(STORED_P, label='2.K.2.16.0.P.a.a', hecke_orbit_code=make_orbit_code(2, 'K', N, K, J, 1, 1, 'P'))
    mp = completion_numbering([stored], [G], K, J, False)
    assert mp['tmp.a'][0] == '2.K.2.16.0.G.a.a' and mp['tmp.a'][1] == 1


def test_merge_space_lists():
    # the regenerated P sums are NULL at p | N: the stored value stays
    out, why = merge_space_lists({'cusp_P_lambda_p': [None, 9, 11], 'num_forms': 2},
                                 {'cusp_P_lambda_p': [3, 9, 11], 'num_forms': None})
    assert why is None and out == {'cusp_P_lambda_p': [3, 9, 11], 'num_forms': 2}
    out, why = merge_space_lists({'cusp_G_lambda_p': [None, 5, 7]}, {'cusp_G_lambda_p': None})
    assert why is None and out == {'cusp_G_lambda_p': [None, 5, 7]}
    out, why = merge_space_lists({'cusp_P_lambda_p': [None, 9, 12]}, {'cusp_P_lambda_p': [3, 9, 11]})
    assert out is None and 'cusp_P_lambda_p[2]' in why


if __name__ == '__main__':
    tests = [v for k, v in sorted(globals().items()) if k.startswith('test_')]
    for t in tests:
        t()
    print("%d tests passed" % len(tests))
