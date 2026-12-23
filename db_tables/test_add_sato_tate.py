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


if __name__ == '__main__':
    test_yoshida()
    print("1 test passed")
