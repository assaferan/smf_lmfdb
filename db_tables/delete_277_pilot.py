"""
Remove the 2023 pilot Fourier coefficients of S_2(K(277)) before the weight-2 load replaces them.

The pilot used the hecke_orbit_code encoding from before 2023-11-18
(N + (k << 20) + (j << 28) + (char << 36) + (orbit << 52)), which no smf_newforms or smf_hecke_nf
row carries: the codes 2097429 (orbit a, the nonlift), 4503599629467925 (b) and 9007199256838421 (c),
7613 rows of smf_qexp_coeffs, and the 2556 classes of level 277, family K, in smf_qexp_reduction,
which the pilot is the only user of.  (3146005, a copy at weight 3, was deleted on 2026-12-15.)

    sage -python -m smf_lmfdb.db_tables.delete_277_pilot PREFIX            # dry run (default)
    sage -python -m smf_lmfdb.db_tables.delete_277_pilot PREFIX --apply

Both modes check, read-only: the counts are the expected ones; no smf_newforms, smf_hecke_nf or
smf_qexp_short row has these codes; no other smf_qexp_coeffs row is at level 277 (any encoding),
so no stored coefficient uses the classes being deleted.  --apply then writes PREFIX_backup.json
(every row deleted, with its id) before any write, deletes in one transaction (DelayCommit: an
error rolls both deletes back), reads back inside the transaction (no row with these codes, no
K/277 class, the tables shrunk by exactly the counts), and once more after the commit.
To be run together with the load of the new level-277 rows (load_qexp asserts that the level
has no smf_qexp_reduction rows), from the lmfdb root with editor credentials.
"""
import json
import sys

from lmfdb import db
from psycodict.utils import DelayCommit
from psycopg import sql

OLD_CODES = [2097429, 4503599629467925, 9007199256838421]
EXPECTED = {'smf_qexp_coeffs': 7613, 'smf_qexp_reduction': 2556}
LEVEL, FAMILY = 277, 'K'


def exact_count(table):
    """COUNT(*) now, in the current transaction (table.count() with no query reads the stats)"""
    return db._execute(sql.SQL("SELECT COUNT(*) FROM {0}").format(sql.Identifier(table))).fetchone()[0]


def plan():
    C, R = db.smf_qexp_coeffs, db.smf_qexp_reduction
    out = {'coeffs_by_code': {c: C.count({'hecke_orbit_code': c}) for c in OLD_CODES},
           'reduction': R.count({'level': LEVEL, 'family': FAMILY}),
           'reduction_other_families_at_277': R.count({'level': LEVEL, 'family': {'$ne': FAMILY}}),
           'newforms_with_codes': db.smf_newforms.count({'hecke_orbit_code': {'$in': OLD_CODES}}),
           'hecke_nf_with_codes': db.smf_hecke_nf.count({'hecke_orbit_code': {'$in': OLD_CODES}}),
           'qexp_short_with_codes': db.smf_qexp_short.count({'hecke_orbit_code': {'$in': OLD_CODES}}),
           'totals': {t: exact_count(t) for t in EXPECTED}}
    codes = [r[0] for r in db._execute(sql.SQL("SELECT DISTINCT hecke_orbit_code FROM smf_qexp_coeffs"))]
    out['other_codes_at_277'] = sorted(c for c in codes if c not in OLD_CODES and
                                       ((c >> 16) & 0xFFFF == LEVEL or ((c & 0xFFFFF) == LEVEL and c >> 20 & 0xFF == 2)))
    out['coeffs'] = sum(out['coeffs_by_code'].values())
    ok = (out['coeffs'] == EXPECTED['smf_qexp_coeffs'] and out['reduction'] == EXPECTED['smf_qexp_reduction']
          and not out['newforms_with_codes'] and not out['hecke_nf_with_codes'] and not out['qexp_short_with_codes']
          and not out['other_codes_at_277'])
    out['ok'] = ok
    return out


def readback(before, where):
    C, R = db.smf_qexp_coeffs, db.smf_qexp_reduction
    left = (C.count({'hecke_orbit_code': {'$in': OLD_CODES}}), R.count({'level': LEVEL, 'family': FAMILY}))
    sizes = {t: exact_count(t) for t in EXPECTED}
    want = {t: before['totals'][t] - EXPECTED[t] for t in EXPECTED}
    print(where, 'rows left:', left, 'table sizes:', sizes, 'expected:', want, flush=True)
    assert left == (0, 0) and sizes == want, "read back failed (%s)" % where


def main(prefix, apply):
    p = plan()
    print(json.dumps(p, indent=1), flush=True)
    assert p['ok'], "unexpected state: nothing deleted"
    if not apply:
        print('dry run: would delete %d smf_qexp_coeffs rows and %d smf_qexp_reduction rows; nothing written'
              % (p['coeffs'], p['reduction']))
        return
    bk = {'smf_qexp_coeffs': list(db.smf_qexp_coeffs.search({'hecke_orbit_code': {'$in': OLD_CODES}},
                                                            ['id', 'hecke_orbit_code', 'qf_legendre', 'qf_tag', 'coeff'])),
          'smf_qexp_reduction': list(db.smf_qexp_reduction.search({'level': LEVEL, 'family': FAMILY},
                                                                  ['id', 'index', 'is_minimal', 'qf_legendre', 'qf_tag', 'qf_orbit_rep', 'family', 'level']))}
    assert {t: len(v) for t, v in bk.items()} == EXPECTED
    json.dump(bk, open(prefix + '_backup.json', 'w'), default=int)
    print('backup: %s_backup.json' % prefix, {t: len(v) for t, v in bk.items()}, flush=True)
    with DelayCommit(db):
        db._execute(sql.SQL("DELETE FROM smf_qexp_coeffs WHERE hecke_orbit_code = ANY(%s)"), [OLD_CODES])
        db._execute(sql.SQL("DELETE FROM smf_qexp_reduction WHERE level = %s AND family = %s"), [LEVEL, FAMILY])
        readback(p, 'in the transaction')
    readback(p, 'after the commit')
    for t in (db.smf_qexp_coeffs, db.smf_qexp_reduction):
        t.stats.refresh_stats(total=False)
    print('deleted; backup in %s_backup.json' % prefix)


if __name__ == '__main__':
    main(sys.argv[1], '--apply' in sys.argv)
