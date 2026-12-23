"""
Checks of the classification in add_sato_tate.py on made-up rows; no database query.
From the lmfdb root (lmfdb must import; any config):

    sage -python -m smf_lmfdb.db_tables.test_add_sato_tate
"""
from smf_lmfdb.db_tables.add_sato_tate import classify

CMF = 'ModularForm/GL2/Q/holomorphic/'


def row(label, T, weight, srcs):
    return {'label': label, 'level': 2, 'weight': weight, 'aut_rep_type': T, 'family': 'P', 'dim': 1,
            'char_order': 1, 'related_objects': [CMF + s for s in srcs], 'trace_lambda_p': None}


def test_yoshida():
    cm = {'2/14/a/b': False, '2/14/a/a': False, '4/22/a/a': False}
    cm = {k.replace('/', '.'): v for k, v in cm.items()}
    res = classify([row('2.P.2.2.12.a.a', 'Y', [2, 12], ['2/14/a/b', '2/14/a/a']),
                    row('2.P.2.2.20.a.a', 'Y', [2, 20], ['4/22/a/a'])], cm)
    two = res['2.P.2.2.12.a.a']
    assert (two['group'], two['status']) == ('13.4.B.1.1a', 'write'), two
    one = res['2.P.2.2.20.a.a']
    assert one['group'] is None and one['status'] == 'unconfirmed', one
    assert '1 source forms' in one['note'], one


def test_conjugate_yoshida():
    # 2.P.2.2.20.a.a: lambda_p = a_p(f) + a_p(f^sigma) for the orbit 4.22.a.a of dimension 2
    tr = [0] * 100
    lam = [0, 65640, 13689324, -260508080, 145435963320, 1428900417340, 1840620576420, -16780743928568,
           -319691925426960, 3742111775766492, 112042353462592]
    for p, v in zip([2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31], lam):
        tr[p - 1] = v
    r = row('2.P.2.2.20.a.a', 'Y', [2, 20], ['4/22/a/a'])
    r['trace_lambda_p'] = lam
    orbit = {'dim': 2, 'inner_twist_count': 1, 'traces': tr}
    cm = {'4.22.a.a': False}
    res = classify([r], cm, {'4.22.a.a': orbit})['2.P.2.2.20.a.a']
    assert (res['group'], res['status']) == ('21.4.B.1.1a', 'write'), res
    for bad in [dict(orbit, dim=1), dict(orbit, inner_twist_count=2), dict(orbit, traces=tr[:20])]:
        res = classify([r], cm, {'4.22.a.a': bad})['2.P.2.2.20.a.a']
        assert res['group'] is None and res['status'] == 'unconfirmed', (bad['dim'], res)
    r['trace_lambda_p'] = lam[:-1] + [lam[-1] + 1]
    assert classify([r], cm, {'4.22.a.a': orbit})['2.P.2.2.20.a.a']['group'] is None
    assert classify([r], {'4.22.a.a': True}, {'4.22.a.a': orbit})['2.P.2.2.20.a.a']['group'] is None


def test_provisional_types():
    # P, Q, F are written with the provisional groups of LMFDB/lmfdb #7300
    cm = {'1.20.a.a': False, '9.20.a.a': True, '1.12.a.a': False}
    rows = [row('2.K.1.10.0.a.a', 'P', [10, 0], ['1/20/a/a']),
            row('2.K.9.10.0.a.a', 'P', [10, 0], ['9/20/a/a']),
            row('2.K.1.8.0.a.q', 'Q', [8, 0], ['1/12/a/a']),
            row('2.P.2.4.0.a.f', 'F', [4, 0], [])]
    res = classify(rows, cm)
    got = {k: (v['group'], v['status']) for k, v in res.items()}
    assert got == {'2.K.1.10.0.a.a': ('17.4.G.1.1a', 'write'), '2.K.9.10.0.a.a': ('17.4.H.2.1a', 'write'),
                   '2.K.1.8.0.a.q': ('13.4.E.1.1a', 'write'), '2.P.2.4.0.a.f': ('5.4.I.1.1a', 'write')}, got


if __name__ == '__main__':
    test_yoshida()
    test_conjugate_yoshida()
    test_provisional_types()
    print("3 tests passed")
