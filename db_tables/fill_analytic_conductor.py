"""
Fill analytic_conductor where it is NULL but defined: the rows of smf_newforms and smf_newspaces
loaded after add_search_columns ran (family K at any level, families P and S at level 1).  The
value is add_search_columns.analytic_conductor; rows where it is NULL by definition (P at level 2,
S at level > 1, k + j/2 <= 1) are left alone.  A stored value that differs from the definition
(relative difference above 1e-9; 28 forms stored 0.0 in December 2026) is corrected too, and
listed in the summary.

    sage -python -m smf_lmfdb.db_tables.fill_analytic_conductor PREFIX [--apply]

Dry run: PREFIX_{newforms,newspaces}.txt (update_from_file format) and a summary.  --apply (on
grace only): loads the files and reads every value back.
"""
import sys
from collections import Counter

from lmfdb import db
from smf_lmfdb.db_tables.add_search_columns import analytic_conductor

TABLES = ['smf_newforms', 'smf_newspaces']


def plan(t):
    """([(label, family, value)] to write, [(label, stored, value)] of the corrected ones)"""
    out, wrong = [], []
    for r in db[t].search({}, ['label', 'family', 'level', 'weight', 'analytic_conductor']):
        k, j = r['weight']
        ac = analytic_conductor(r['family'], r['level'], k, j)
        old = r.get('analytic_conductor')
        if ac is None:
            continue
        if old is None:
            out.append((r['label'], r['family'], ac))
        elif abs(old - ac) > 1e-9 * ac:
            out.append((r['label'], r['family'], ac))
            wrong.append((r['label'], old, ac))
    return out, wrong


def main(prefix, apply):
    if apply:
        host = db.conn.info.host
        assert host == 'grace', 'writes go to grace only, not %s' % host
    data = {}
    for t in TABLES:
        rows, wrong = plan(t)
        data[t] = rows
        null = db[t].count({'analytic_conductor': None})
        print(t, 'NULL', null, '; to write', len(rows), dict(Counter(f for _, f, _ in rows)),
              '; of them corrections', len(wrong), '; left NULL', null - (len(rows) - len(wrong)), '; e.g.', rows[:2])
        for w in wrong:
            print('  correct', w)
        with open('%s_%s.txt' % (prefix, t), 'w') as f:
            f.write('label|analytic_conductor\ntext|double precision\n\n')
            for l, _, ac in rows:
                f.write('%s|%r\n' % (l, ac))
    if not apply:
        print('dry run: nothing written')
        return
    for t in TABLES:
        if not data[t]:
            continue
        T = db[t]
        before = T.count({'analytic_conductor': {'$exists': True}})
        T.update_from_file('%s_%s.txt' % (prefix, t), label_col='label')
        got = {r['label']: r.get('analytic_conductor') for r in T.search({'label': {'$in': [l for l, _, _ in data[t]]}}, ['label', 'analytic_conductor'])}
        bad = [l for l, _, ac in data[t] if got.get(l) is None or abs(got[l] - ac) > 1e-9 * ac]
        after = T.count({'analytic_conductor': {'$exists': True}})
        print(t, 'read back:', len(data[t]) - len(bad), 'of', len(data[t]), bad[:5], '; non-NULL', before, '->', after)


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    main(args[0], '--apply' in sys.argv)
