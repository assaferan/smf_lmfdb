"""
Checks of the labelling in add_paramodular_weights.py (--old-labels, --complete) on made-up rows;
no database query.  From the lmfdb root (lmfdb must import; any config):

    sage -python -m smf_lmfdb.db_tables.test_add_paramodular_weights
"""
import json
import os
import tempfile

from smf_lmfdb.db_tables.add_paramodular_weights import (completion_numbering, label_scheme, level_label_map,
                                                         load_powerful_g_dims, match_stored, merge_space_lists,
                                                         new_G_dim, powerful_lifts_only, relabel, SkipLevel)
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


def test_label_map_old_labels():
    # old labels: the stored P keeps .a, the new G is .b; the type labels are number_by_type's
    rows = [dict(G), dict(P)]
    new, old = number_by_type(rows), old_numbering(rows, K, J)
    m, _ = match_stored([STORED_P], rows, N)
    mp = completion_numbering([STORED_P], [rows[0]], K, J, True)
    lm = level_label_map(rows, new, old, mp, True, m, [STORED_P])
    assert lm == {'2.K.2.16.0.P.a.a': [SPACE + '.a', CODE_P, new['tmp.b'][2]],
                  '2.K.2.16.0.G.a.a': [SPACE + '.b', mp['tmp.a'][2], new['tmp.a'][2]]}


def test_label_map_type_labels():
    # type labels: the stored G.a.a is the orbit with the larger sort key (number_by_type would call
    # it G.a.b), and the missing orbit, with the smaller key, is written as G.a.b; the map must follow
    # the labels and codes as stored and written, not number_by_type
    small = row('tmp.s', 'G', 1, [None, 1, 1])
    large = row('tmp.l', 'G', 1, [None, 5, 7])
    rows = [small, large]
    new, old = number_by_type(rows), old_numbering(rows, K, J)
    assert new['tmp.l'][0] == '2.K.2.16.0.G.a.b'
    code_ga = make_orbit_code(2, 'K', N, K, J, 1, 1, 'G')
    stored = [{'label': '2.K.2.16.0.G.a.a', 'aut_rep_type': 'G', 'dim': 1, 'trace_lambda_p': [3, 5, 7],
               'hecke_orbit': 1, 'hecke_orbit_code': code_ga}]
    m, why = match_stored(stored, rows, N)
    assert why is None and m == {'2.K.2.16.0.G.a.a': 1}
    mp = completion_numbering(stored, [small], K, J, False)
    assert mp['tmp.s'][0] == '2.K.2.16.0.G.a.b'
    lm = level_label_map(rows, new, old, mp, False, m, stored)
    assert lm == {'2.K.2.16.0.G.a.a': [old['tmp.l'][0], old['tmp.l'][2], code_ga],
                  '2.K.2.16.0.G.a.b': [old['tmp.s'][0], old['tmp.s'][2], mp['tmp.s'][2]]}


def test_label_map_new_level():
    # a level with nothing stored: the map is number_by_type <-> old_numbering, as written
    rows = [dict(G), dict(P)]
    new, old = number_by_type(rows), old_numbering(rows, K, J)
    assert level_label_map(rows, new, old, old, True) == level_label_map(rows, new, old, new, False) == {
        new[t][0]: [old[t][0], old[t][2], new[t][2]] for t in ('tmp.a', 'tmp.b')}


def test_merge_space_lists():
    # the regenerated P sums are NULL at p | N: the stored value stays
    out, why = merge_space_lists({'cusp_P_lambda_p': [None, 9, 11], 'num_forms': 2},
                                 {'cusp_P_lambda_p': [3, 9, 11], 'num_forms': None})
    assert why is None and out == {'cusp_P_lambda_p': [3, 9, 11], 'num_forms': 2}
    out, why = merge_space_lists({'cusp_G_lambda_p': [None, 5, 7]}, {'cusp_G_lambda_p': None})
    assert why is None and out == {'cusp_G_lambda_p': [None, 5, 7]}
    out, why = merge_space_lists({'cusp_P_lambda_p': [None, 9, 12]}, {'cusp_P_lambda_p': [3, 9, 11]})
    assert out is None and 'cusp_P_lambda_p[2]' in why


def test_powerful_g_dims():
    # a powerful divisor comes from the file only: a missing one is a skip, never 0 (omf5_data has
    # '[]' placeholder files there); the shipped file leaves out the open levels
    fd, fn = tempfile.mkstemp(suffix='.json')
    with os.fdopen(fd, 'w') as F:
        json.dump({'_comment': 'x', '4,0': {'4': 0, '8': 1}}, F)
    pg = load_powerful_g_dims(fn)
    os.remove(fn)
    assert pg == {(4, 0): {4: 0, 8: 1}}
    assert new_G_dim(4, 0, 4, pg) == 0 and new_G_dim(4, 0, 8, pg) == 1
    for k, j, M in ((4, 0, 49), (3, 2, 4), (4, 2, 9)):
        try:
            new_G_dim(k, j, M, pg)
        except SkipLevel as e:
            assert 'powerful divisor %d' % M in str(e)
        else:
            raise AssertionError((k, j, M))
    shipped = load_powerful_g_dims(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                'paramodular_powerful_G_dims.json'))
    assert set(shipped) == {(3, 0), (4, 0), (3, 2), (4, 2)} | {(k, 0) for k in range(5, 11)}
    assert set(shipped[(3, 0)]) == {4, 8, 9, 16, 25, 27, 32, 36, 49, 64, 81, 100}
    assert not set(shipped[(3, 0)].values()) - {0} and not {121, 144, 169} & set(shipped[(3, 0)])
    assert set(shipped[(8, 0)]) == {4, 8} and set(shipped[(9, 0)]) == set(shipped[(10, 0)]) == {4}
    assert 49 not in shipped[(4, 0)] and not {27, 32, 49} & set(shipped[(3, 2)])



def test_powerful_lifts_only():
    # a powerful level is created only with new G dimension 0 given for the level itself
    pg = {(3, 0): {25: 0, 121: 1}}
    import smf_lmfdb.db_tables.add_paramodular_weights as apw
    parse = apw.parse_omf5
    apw.parse_omf5 = lambda k, j, N: []          # the '[]' placeholder files
    try:
        powerful_lifts_only(3, 0, 25, pg)
        for N, msg in ((121, 'new G dimension 1'), (169, 'not in --powerful-g-dims')):
            try:
                powerful_lifts_only(3, 0, N, pg)
            except SkipLevel as e:
                assert msg in str(e), e
            else:
                raise AssertionError(N)
        apw.parse_omf5 = lambda k, j, N: [{'aut_rep_type': 'G'}]
        try:
            powerful_lifts_only(3, 0, 25, pg)
        except SkipLevel as e:
            assert 'omf5_data has G forms' in str(e)
        else:
            raise AssertionError('G forms in omf5_data')
    finally:
        apw.parse_omf5 = parse


if __name__ == '__main__':
    tests = [v for k, v in sorted(globals().items()) if k.startswith('test_')]
    for t in tests:
        t()
    print("%d tests passed" % len(tests))
