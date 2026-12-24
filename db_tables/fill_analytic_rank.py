"""
Fill smf_newforms.analytic_rank and analytic_rank_proved from the loaded L-functions: for every
lfunc_instances row of type SMF whose url is a newform page (ModularForm/GSp/Q/2/F/N/k.j/c/x), the
order_of_vanishing of its lfunc_lfunctions row (same Lhash).  The rows of lfunc_rows.py are certified
(the driver's certified rank, the root number and the zeros are rigorous), so analytic_rank_proved is
True.  Run it after each L-function load.

    sage -python -m smf_lmfdb.db_tables.fill_analytic_rank PREFIX [--apply]

Dry run: PREFIX_newforms.txt (update_from_file format) with the forms whose analytic_rank or
analytic_rank_proved would change, and a summary; a stored rank that differs from its L-function
is listed (and corrected with --apply).  Forms without an L-function are not touched.  --apply (on
grace only): loads the file and reads every value back.
"""
import sys
from collections import Counter

from lmfdb import db

URL_PREFIX = 'ModularForm/GSp/Q/'


def label_of(url):
    """2.K.61.3.0.a.a from ModularForm/GSp/Q/2/K/61/3.0/a/a (None for an embedding url)"""
    parts = url[len(URL_PREFIX):].split('/')
    if len(parts) != 6:
        return None
    g, F, N, w, c, x = parts
    k, j = w.split('.')
    return '.'.join([g, F, N, k, j, c, x])


def plan():
    inst = [r for r in db.lfunc_instances.search({'type': 'SMF'}, ['url', 'Lhash'])
            if r['url'].startswith(URL_PREFIX)]
    ranks = {}
    for r in inst:
        lab = label_of(r['url'])
        if lab is None:
            continue
        lf = list(db.lfunc_lfunctions.search({'Lhash': r['Lhash']}, ['label', 'order_of_vanishing']))
        assert len(lf) == 1, "%s: %d lfunc_lfunctions rows with Lhash %s" % (lab, len(lf), r['Lhash'])
        assert lab not in ranks, "%s: two L-functions" % lab
        ranks[lab] = (int(lf[0]['order_of_vanishing']), lf[0]['label'])
    stored = {r['label']: r for r in db.smf_newforms.search({'label': {'$in': list(ranks)}},
                                                            ['label', 'analytic_rank', 'analytic_rank_proved'])}
    missing = sorted(set(ranks) - set(stored))
    assert not missing, "L-functions of unknown newforms: %s" % missing[:5]
    out, wrong = [], []
    for lab, (r, lflabel) in sorted(ranks.items()):
        old = stored[lab]
        if old.get('analytic_rank') is not None and old['analytic_rank'] != r:
            wrong.append((lab, old['analytic_rank'], r, lflabel))
        if old.get('analytic_rank') != r or old.get('analytic_rank_proved') is not True:
            out.append((lab, r))
    return ranks, out, wrong


def main(prefix, apply):
    if apply:
        host = db.conn.info.host
        assert host == 'grace', 'writes go to grace only, not %s' % host
    ranks, out, wrong = plan()
    print('SMF L-functions of newforms:', len(ranks), '; ranks', dict(Counter(r for r, _ in ranks.values())),
          '; rows to write', len(out), '; stored ranks that differ', len(wrong), wrong[:5])
    fn = '%s_newforms.txt' % prefix
    with open(fn, 'w') as f:
        f.write('label|analytic_rank|analytic_rank_proved\ntext|smallint|boolean\n\n')
        for lab, r in out:
            f.write('%s|%d|t\n' % (lab, r))
    if not apply:
        print('dry run: nothing written;', fn)
        return
    if not out:
        print('nothing to write')
        return
    T = db.smf_newforms
    T.update_from_file(fn, label_col='label')
    got = {r['label']: r for r in T.search({'label': {'$in': [l for l, _ in out]}}, ['label', 'analytic_rank', 'analytic_rank_proved'])}
    bad = [l for l, r in out if got.get(l, {}).get('analytic_rank') != r or got.get(l, {}).get('analytic_rank_proved') is not True]
    print('read back:', len(out) - len(bad), 'of', len(out), bad[:5], '; forms with a rank:',
          T.count({'analytic_rank': {'$exists': True}}))


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    main(args[0], '--apply' in sys.argv)
