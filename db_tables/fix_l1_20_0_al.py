"""
Set the Fricke and Atkin-Lehner columns of 2.{K,P,S}.1.20.0.a.d.

These three forms were added by hand in smf_newforms_populate.py and are the only level-1 rows of
smf_newforms with fricke_eigenval, atkin_lehner_eigenvals and atkin_lehner_string NULL.  At level 1
there is no prime dividing the level, so they are 1, [] and '', as for the other 690 level-1 rows.

The script checks that exactly these three level-1 rows have the three columns NULL and that every
other level-1 row stores (1, [], '') before it writes anything.

Usage (from the lmfdb root):
    sage -python -m smf_lmfdb.db_tables.fix_l1_20_0_al [--datafile PREFIX]           # dry run
    sage -python -m smf_lmfdb.db_tables.fix_l1_20_0_al [--datafile PREFIX] --apply   # host grace only
--apply loads the file with update_from_file (undo with db.smf_newforms.reload_revert()) and reads
every value back.
"""
import argparse

from lmfdb import db
from smf_lmfdb.db_tables.fix_sk_traces import write_update_file

COLS = ['fricke_eigenval', 'atkin_lehner_eigenvals', 'atkin_lehner_string']
LEVEL1 = (1, [], '')
TARGETS = ['2.%s.1.20.0.a.d' % f for f in 'KPS']


def plan():
    rows = list(db.smf_newforms.search({'level': 1}, ['id', 'label'] + COLS))
    null = sorted(r['label'] for r in rows if all(r.get(c) is None for c in COLS))
    if not null and all(tuple(r.get(c) for c in COLS) == LEVEL1 for r in rows):
        print("nothing to do: all %d level-1 rows store %s" % (len(rows), LEVEL1))
        return []
    assert null == sorted(TARGETS), null
    other = [r for r in rows if r['label'] not in TARGETS]
    assert all(tuple(r.get(c) for c in COLS) == LEVEL1 for r in other), \
        [r['label'] for r in other if tuple(r.get(c) for c in COLS) != LEVEL1][:5]
    print("%d level-1 rows: %d store %s, %d NULL: %s" % (len(rows), len(other), LEVEL1, len(null), ", ".join(null)))
    return [dict(id=r['id'], **dict(zip(COLS, LEVEL1))) for r in rows if r['label'] in TARGETS]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--datafile", default="smf_l1_20_0_al")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    rows = plan()
    if not rows:
        return
    fname = args.datafile + '_newforms.txt'
    write_update_file(fname, db.smf_newforms, 'id', rows, COLS)
    if not args.apply:
        print("dry run; pass --apply to write")
        return
    assert db.conn.info.host == 'grace', db.conn.info.host
    db.smf_newforms.update_from_file(fname, label_col='id')
    bad = [x['id'] for x in rows
           if tuple(db.smf_newforms.lucky({'id': x['id']}, COLS).get(c) for c in COLS) != LEVEL1]
    print("read back: %d mismatches" % len(bad))
    assert not bad, bad


if __name__ == '__main__':
    main()
