"""
Checks of the numbering by type (common_populate.number_by_type) and of relabel_by_type.new_url,
revert_urls and cc_check on made-up rows; no database query.  From the lmfdb root (lmfdb must import; any config):

    sage -python -m smf_lmfdb.db_tables.test_relabel_by_type
"""
from smf_lmfdb.db_tables.common_populate import TYPES, make_orbit_code, number_by_type
from smf_lmfdb.db_tables.relabel_by_type import cc_check, new_url, revert_urls, url_of


def form(label, T, dim, traces, degree=2, level=61, weight=(3, 0)):
    return {'label': label, 'space_label': '.'.join(label.split('.')[:-1]), 'aut_rep_type': T, 'dim': dim,
            'traces': traces, 'trace_lambda_p': None, 'degree': degree, 'family': 'K', 'level': level,
            'weight': list(weight), 'char_orbit_index': 1}


def test_types_order():
    # the place of a type is in the codes: the degree 2 types keep their places
    assert TYPES[:5] == ('G', 'Y', 'P', 'Q', 'F') and TYPES[5:] == ('I', 'M')


def test_number_by_type_degree2():
    fs = [form('2.K.61.3.0.a.a', 'G', 1, [1, -7]), form('2.K.61.3.0.a.b', 'P', 1, [1, 2]),
          form('2.K.61.3.0.a.c', 'G', 1, [1, -9]), form('2.K.61.3.0.a.d', 'G', 2, [2, 0])]
    new = number_by_type(fs)
    assert new['2.K.61.3.0.a.c'][:2] == ('2.K.61.3.0.G.a.a', 1)
    assert new['2.K.61.3.0.a.a'][:2] == ('2.K.61.3.0.G.a.b', 2)
    assert new['2.K.61.3.0.a.d'][:2] == ('2.K.61.3.0.G.a.c', 3)
    assert new['2.K.61.3.0.a.b'][:2] == ('2.K.61.3.0.P.a.a', 1)
    assert new['2.K.61.3.0.a.b'][2] == make_orbit_code(2, 'K', 61, 3, 0, 1, 1, 'P')
    assert (new['2.K.61.3.0.a.b'][2] >> 4) % 16 == 3


def test_number_by_type_higher_degree():
    fs = [form('4.K.1.12.0.a.a', 'I', 1, [1, 5], degree=4, level=1, weight=(12, 0)),
          form('4.K.1.12.0.a.b', 'M', 1, [1, 3], degree=4, level=1, weight=(12, 0))]
    new = number_by_type(fs)
    assert new['4.K.1.12.0.a.a'][:2] == ('4.K.1.12.0.I.a.a', 1)
    assert new['4.K.1.12.0.a.b'][:2] == ('4.K.1.12.0.M.a.a', 1)
    assert (new['4.K.1.12.0.a.b'][2] >> 4) % 16 == 7 and new['4.K.1.12.0.a.b'][2] % 16 == 4


def test_unknown_type_refused():
    for T in [None, 'X']:
        try:
            number_by_type([form('2.K.61.3.0.a.a', T, 1, [1])])
        except AssertionError:
            continue
        raise AssertionError('type %r accepted' % T)


def test_tie_refused():
    try:
        number_by_type([form('2.K.61.3.0.a.a', 'G', 1, [1, 2]), form('2.K.61.3.0.a.b', 'G', 1, [1, 2])])
    except AssertionError:
        return
    raise AssertionError('tie accepted')


def test_urls():
    assert url_of('2.K.61.3.0.a.b') == 'ModularForm/GSp/Q/2/K/61/3.0/a/b'
    assert url_of('4.K.1.12.0.I.a.a') == 'ModularForm/GSp/Q/4/K/1/12.0/I/a/a'
    um = {url_of('2.K.61.3.0.a.a'): url_of('2.K.61.3.0.G.a.b'), url_of('2.K.61.3.0.a.aa'): url_of('2.K.61.3.0.G.a.z')}
    # a URL is replaced whole, not as a prefix of a longer one
    assert new_url('ModularForm/GSp/Q/2/K/61/3.0/a/aa', um) == 'ModularForm/GSp/Q/2/K/61/3.0/G/a/z'
    assert new_url('{ModularForm/GSp/Q/2/K/61/3.0/a/a,ModularForm/GL2/Q/holomorphic/61/2/a/a}', um) == \
        '{ModularForm/GSp/Q/2/K/61/3.0/G/a/b,ModularForm/GL2/Q/holomorphic/61/2/a/a}'
    assert new_url('ModularForm/GSp/Q/Sp4Z/specimen/10/a/1', um) is None


# the revert map of two forms: new label -> old label
REV = {'2.K.61.3.0.G.a.b': '2.K.61.3.0.a.a', '2.K.61.3.0.P.a.a': '2.K.61.3.0.a.b'}
INV = {url_of(l): url_of(o) for l, o in REV.items()}


def test_revert_urls_rescans():
    gsp = 'ModularForm/GSp/Q/2/K/61/3.0/'
    backup = [[1, gsp + 'a/a', gsp + 'G/a/b']]
    # row 1 from the backup, row 2 written after --apply (not in the backup), row 3 a text[]
    rows = [(1, gsp + 'G/a/b'), (2, gsp + 'P/a/a'), (3, '{%sP/a/a,ModularForm/GL2/Q/holomorphic/61/2/a/a}' % gsp)]
    out, bad = revert_urls(rows, INV, backup)
    assert not bad, bad
    assert out == [(1, gsp + 'G/a/b', gsp + 'a/a'), (2, gsp + 'P/a/a', gsp + 'a/b'),
                   (3, rows[2][1], '{%sa/b,ModularForm/GL2/Q/holomorphic/61/2/a/a}' % gsp)]


def test_revert_urls_refuses():
    gsp = 'ModularForm/GSp/Q/2/K/61/3.0/'
    # an old-format URL, a new URL of no form of the map, a URL twice, a new URL as a prefix only
    for v in [gsp + 'a/a', gsp + 'G/a/c', '{%sG/a/b,%sG/a/b}' % (gsp, gsp), gsp + 'G/a/bb']:
        out, bad = revert_urls([(7, v)], INV)
        assert not out and len(bad) == 1, (v, out, bad)
    # the row still holds its value of the --apply, but the backup restores another old value
    out, bad = revert_urls([(1, gsp + 'G/a/b')], INV, [[1, gsp + 'a/z', gsp + 'G/a/b']])
    assert not out and len(bad) == 1
    # a row changed since the --apply is reverted by the map, not from the backup
    out, bad = revert_urls([(1, gsp + 'P/a/a')], INV, [[1, gsp + 'a/a', gsp + 'G/a/b']])
    assert out == [(1, gsp + 'P/a/a', gsp + 'a/b')] and not bad


def test_cc_check():
    by_code = {101: '2.K.61.3.0.G.a.b', 102: '2.K.61.3.0.P.a.a'}
    rows = [('2.K.61.3.0.G.a.b.1.1', 101), ('2.K.61.3.0.P.a.a.1.2', 102),   # good
            ('2.K.61.3.0.a.a.1.1', 101),      # the old label: a table written before the relabel
            ('2.K.61.3.0.G.a.b.1', 101),      # no .n.i
            ('2.K.61.3.0.G.a.b.1.1', 999)]    # a code of no form
    orphan, mismatch = cc_check(rows, by_code)
    assert orphan == rows[4:] and mismatch == rows[2:4]


if __name__ == '__main__':
    for name, f in sorted(globals().items()):
        if name.startswith('test_') and callable(f):
            f()
            print('ok', name)
