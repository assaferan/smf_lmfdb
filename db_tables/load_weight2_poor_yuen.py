"""
Load the weight (2, 0) paramodular rows that add_weight2_poor_yuen writes (it only does dry runs):
PREFIX_newspaces.json (new smf_newspaces rows), PREFIX_space_updates.json (the stored level 1 space),
PREFIX_newforms.json, PREFIX_hecke_nf.json and PREFIX_label_map.json.

The rows are inserted as the files hold them: no value is converted (the analytic conductors are
floats; fix_sk_invalid_lifts.jsonable would truncate them), and every row of a table gets the same
keys (a key a row lacks is NULL).  The files must carry the label scheme of the stored rows:
--old-labels files while smf_newforms is still in the scheme before the type labels.

Checks (dry run and --apply): one weight (2, 0) and family K; no label or hecke_orbit_code of the files
is stored in smf_newspaces, smf_newforms, smf_hecke_nf, smf_hecke_cc or the trace tables (a space shares
its code with its first orbit, as the stored rows do); every
key is a column; each space's num_forms is its number of newforms, the dimensions of its forms of
each type add up to new_cusp_{G,P}_dim, and its forms have its space_label; every smf_hecke_nf row
has a newform; the space update is of the row it names, with that label.

--apply (host grace only): inserts smf_newforms, then smf_hecke_nf, then smf_newspaces (the spaces
last: a failure leaves no space whose num_forms counts rows that are not there), then the update of
the level 1 space; reads every row back and refreshes the stats.  Undo: delete the rows of the files
by label (smf_newspaces, smf_newforms, smf_hecke_nf) and restore the update's columns with
db[table].update({'id': id}, set) for each entry of PREFIX_space_updates_before.json, which --apply
writes first (every column of the update, NULL included).

After it: add_hecke_cc append for the embeddings, fill_trace_tables for the trace tables.

Usage (from the lmfdb root):
    sage -python -m smf_lmfdb.db_tables.load_weight2_poor_yuen --datafile PREFIX            # checks only
    sage -python -m smf_lmfdb.db_tables.load_weight2_poor_yuen --datafile PREFIX --apply
"""
import argparse
import json
from collections import Counter, defaultdict

from lmfdb import db


def uniform(rows):
    keys = set().union(*rows) if rows else set()
    return [dict({c: None for c in keys}, **r) for r in rows]


def same(a, b):
    """Stored value a against file value b (psycodict returns no key for NULL, numerics as Decimal)."""
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(same(a[k], b[k]) for k in a)
    if a is None or b is None:
        return a is None and b is None
    if isinstance(b, float):
        return float(a) == b
    return a == b


def load(prefix):
    L = lambda n: json.load(open('%s_%s.json' % (prefix, n)))
    return L('newspaces'), L('space_updates'), L('newforms'), L('hecke_nf'), L('label_map')


def check(spaces, updates, nf, hnf, label_map):
    out = Counter()
    for rows, name in ((spaces, 'smf_newspaces'), (nf, 'smf_newforms'), (hnf, 'smf_hecke_nf')):
        assert all(r['family'] == 'K' and list(r['weight']) == [2, 0] for r in rows), name
        cols = set(db[name].search_cols) | set(getattr(db[name], 'extra_cols', None) or [])
        extra = set().union(*rows) - cols if rows else set()
        assert not extra, (name, extra)
        labels = [r['label'] for r in rows]
        assert len(set(labels)) == len(labels), name
        assert not db[name].count({'label': {'$in': labels}}), (name, 'label stored')
    # the label scheme: the files' labels are the old ones of the map exactly when the stored rows are old
    olds = {v[0] for v in label_map.values()}
    stored_old = 'smf_old_labels' not in db.tablenames
    files_old = all(r['label'] in olds for r in nf)
    assert files_old == stored_old, "the files have the %s labels, the stored rows the %s ones" % (
        'old' if files_old else 'type', 'old' if stored_old else 'type')
    out['label scheme: %s' % ('old' if files_old else 'type')] = len(nf)
    # a space shares its hecke_orbit_code with its first orbit (as the stored rows): check each kind apart
    codes = [r['hecke_orbit_code'] for r in nf]
    scodes = [r['hecke_orbit_code'] for r in spaces]
    assert len(set(codes)) == len(codes) and len(set(scodes)) == len(scodes)
    for t in ('smf_newforms', 'smf_hecke_nf', 'smf_hecke_cc', 'smf_hecke_traces'):
        assert not db[t].count({'hecke_orbit_code': {'$in': codes}}), (t, 'hecke_orbit_code stored')
    for t in ('smf_newspaces', 'smf_hecke_newspace_traces'):
        assert not db[t].count({'hecke_orbit_code': {'$in': scodes}}), (t, 'hecke_orbit_code stored')
    by_space = defaultdict(list)
    for r in nf:
        by_space[r['space_label']].append(r)
    space_labels = {s['label'] for s in spaces}
    assert set(by_space) <= space_labels, set(by_space) - space_labels
    for s in spaces:
        rows = by_space[s['label']]
        assert (s.get('num_forms') or 0) == len(rows), (s['label'], s.get('num_forms'), len(rows))
        for T, c in (('G', 'new_cusp_G_dim'), ('P', 'new_cusp_P_dim')):
            d = sum(r['dim'] * (r.get('multiplicity') or 1) for r in rows if r['aut_rep_type'] == T)
            assert d == (s.get(c) or 0), (s['label'], c, s.get(c), d)
        assert all(r['aut_rep_type'] in 'GP' for r in rows), s['label']
        out['spaces checked'] += 1
    assert {r['hecke_orbit_code'] for r in hnf} <= {r['hecke_orbit_code'] for r in nf}
    for u in updates:
        got = db[u['table']].lucky({'id': u['id']}, ['label'])
        assert got and got['label'] == u['label'], (u['id'], u['label'], got)
        # Table.update needs a non-empty set of search columns; checked here, before any write
        assert u['set'] and set(u['set']) <= set(db[u['table']].search_cols), (u['label'], sorted(u['set']))
        out['updates checked'] += 1
    return out


def main(prefix, apply=False):
    host = db.conn.info.host
    print("connected to", host)
    spaces, updates, nf, hnf, label_map = load(prefix)
    print("files: %d spaces, %d space updates, %d newforms %s, %d hecke_nf" % (
        len(spaces), len(updates), len(nf), dict(Counter(r['aut_rep_type'] for r in nf)), len(hnf)))
    print(dict(check(spaces, updates, nf, hnf, label_map)))
    if not apply:
        print("checks passed; dry run, pass --apply to write")
        return
    assert host == 'grace', "--apply needs the production host grace, not %s" % host
    # lucky() omits NULL columns: record every column of the update, NULL included, so that
    # db[table].update({'id': id}, before['set']) puts the row back
    before = []
    for u in updates:
        got = db[u['table']].lucky({'id': u['id']}, list(u['set'])) or {}
        before.append({'table': u['table'], 'id': u['id'], 'label': u['label'],
                       'set': {c: got.get(c) for c in u['set']}})
    with open(prefix + '_space_updates_before.json', 'w') as F:
        json.dump(before, F)
    db.smf_newforms.insert_many(uniform(nf), restat=False)
    db.smf_hecke_nf.insert_many(uniform(hnf), restat=False)
    db.smf_newspaces.insert_many(uniform(spaces), restat=False)
    for u in updates:
        db[u['table']].update({'id': u['id']}, u['set'], restat=False)
    bad = []
    for rows, name in ((nf, 'smf_newforms'), (hnf, 'smf_hecke_nf'), (spaces, 'smf_newspaces')):
        got = {r['label']: r for r in db[name].search({'label': {'$in': [x['label'] for x in rows]}}, 2)}
        assert len(got) == len(rows), (name, len(got), len(rows))
        for x in rows:
            bad += [(name, x['label'], c) for c, v in x.items() if not same(got[x['label']].get(c), v)]
    for u in updates:
        got = db[u['table']].lucky({'id': u['id']}, list(u['set']))
        bad += [(u['table'], u['label'], c) for c, v in u['set'].items() if not same(got.get(c), v)]
    print("read back: %d mismatches %s" % (len(bad), bad[:10]))
    assert not bad
    for t in (db.smf_newforms, db.smf_hecke_nf, db.smf_newspaces):
        t.stats.refresh_stats(total=False)
    print("written; stats refreshed")


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument('--datafile', required=True, help='prefix of the add_weight2_poor_yuen output files')
    ap.add_argument('--apply', action='store_true')
    a = ap.parse_args()
    main(a.datafile, a.apply)
