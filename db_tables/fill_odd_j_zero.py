"""
The degree 2 spaces of odd j are 0: -1_4 lies in K(N), Gamma[2] and Gamma_0(N), and acts on
M_{k,j} by (-1)^j (the weight det^k Sym^j at -1_4 is (-1)^{2k+j} = (-1)^j).  So every dimension
(cusp, Eisenstein, total; new and old; each type) is 0, the space has no newforms, and this is a
theorem: dims_proved = true.  As the classical modular forms do for the spaces whose weight parity
differs from the character's (mf_newspaces, e.g. 11.3.a: every dimension 0, num_forms 0).

1. The stored rows of odd j (all families): every dimension column that is NULL is set to 0,
   num_forms to 0 where NULL, dims_proved to true.  A dimension already stored must be 0.
2. --new FILE: new smf_newspaces rows of odd j (family K, P or S; e.g. the K levels with a square factor in
   the box N(2k+j-3)^2(j+1)^2 <= 9000, or level 2 of P and S, built by mk_level2_oddj.py): completed the same way and
   inserted.  Their labels must not be stored.

Output: PREFIX_update.txt (update_from_file, keyed by label), PREFIX_new.json, PREFIX_summary.json.
Usage (from the lmfdb root; read-only on grace: ro_run.py):
    sage -python -m smf_lmfdb.db_tables.fill_odd_j_zero [--new FILE] [--datafile PREFIX]          # dry run
    sage -python -m smf_lmfdb.db_tables.fill_odd_j_zero [--new FILE] [--datafile PREFIX] --apply
--apply (host grace only): inserts the new rows, then update_from_file (not in place: undo the update
with one db.smf_newspaces.reload_revert(), or from the _oldN table if that fails; the new rows by
label), reads every row back and refreshes the stats.
"""
import argparse
import json
from collections import Counter

from lmfdb import db
from smf_lmfdb.db_tables.fix_sk_traces import pg
from smf_lmfdb.db_tables.fix_s_p_new_dims import DIM_COLS

COLS = DIM_COLS + ['num_forms', 'dims_proved']


def zero(r):
    """The columns of COLS to set in the row r (a dict without its NULL columns)."""
    lab = r['label']
    assert r['weight'][1] % 2 == 1, lab
    bad = [c for c in DIM_COLS if r.get(c) not in (None, 0)]
    assert not bad, (lab, {c: r[c] for c in bad})
    assert r.get('num_forms') in (None, 0), (lab, r.get('num_forms'))
    assert r.get('dims_proved') in (None, True), (lab, r.get('dims_proved'))
    u = {c: 0 for c in DIM_COLS if r.get(c) is None}
    if r.get('num_forms') is None:
        u['num_forms'] = 0
    if r.get('dims_proved') is None:
        u['dims_proved'] = True
    return u


def main(datafile='fill_odd_j_zero', new_file=None, apply=False):
    t = db.smf_newspaces
    host = db.conn.info.host
    print("connected to", host)
    missing = [c for c in COLS if c not in t.search_cols]
    assert not missing, missing
    rows = [r for r in t.search({'degree': 2}, ['label', 'family', 'weight'] + COLS) if r['weight'][1] % 2 == 1]
    print("stored rows of odd j: %d %s" % (len(rows), dict(Counter(r['family'] for r in rows))))
    P = {}
    for r in rows:
        u = zero(r)
        if u:
            P[r['label']] = u
    per = Counter(c for u in P.values() for c in u)
    print("stored rows to update: %d; per column: %s" % (len(P), dict(sorted(per.items()))))
    new = []
    if new_file:
        new = json.load(open(new_file))
        labels = [r['label'] for r in new]
        assert len(set(labels)) == len(labels)
        assert all(r['family'] in ('K', 'P', 'S') and r['degree'] == 2 for r in new)
        stored = t.count({'label': {'$in': labels}})
        assert stored == 0, "%d of the new labels are stored" % stored
        codes = [r['hecke_orbit_code'] for r in new]
        assert len(set(codes)) == len(codes) and not t.count({'hecke_orbit_code': {'$in': codes}})
        extra = set().union(*new) - set(t.search_cols)
        assert not extra, extra
        for r in new:
            r.update(zero({k: v for k, v in r.items() if v is not None}))
        keys = set().union(*new)
        new = [dict({c: None for c in keys}, **r) for r in new]
        print("new rows: %d (weights %s)" % (len(new), dict(Counter(tuple(r['weight']) for r in new))))
    cols = [c for c in COLS if any(c in v for v in P.values())]
    with open(datafile + '_update.txt', 'w') as F:
        F.write("|".join(['label'] + cols) + "\n" + "|".join(t.col_type[c] for c in ['label'] + cols) + "\n\n")
        for lab in sorted(P):
            F.write("|".join([lab] + [pg(P[lab].get(c)) for c in cols]) + "\n")
    with open(datafile + '_new.json', 'w') as F:
        json.dump(new, F)
    with open(datafile + '_summary.json', 'w') as F:
        json.dump({'update': len(P), 'per_column': per, 'new': len(new)}, F, indent=1)
    print("wrote %s_update.txt, %s_new.json" % (datafile, datafile))
    if not apply:
        print("dry run; pass --apply to write")
        return
    assert host == 'grace', "--apply needs the production host grace, not %s" % host
    if new:
        t.insert_many(new, restat=False)
    if P:
        t.update_from_file(datafile + '_update.txt', label_col='label', restat=False)
    labs = sorted(P) + [r['label'] for r in new]
    got = {r['label']: r for r in t.search({'label': {'$in': labs}}, ['label', 'weight'] + COLS)}
    assert len(got) == len(labs), (len(got), len(labs))
    bad = [(l, c, got[l].get(c)) for l in labs for c in DIM_COLS if got[l].get(c) != 0]
    bad += [(l, c, got[l].get(c)) for l in labs for c, v in (('num_forms', 0), ('dims_proved', True)) if got[l].get(c) != v]
    print("read back: %d rows, %d mismatches %s" % (len(labs), len(bad), bad[:10]))
    assert not bad
    t.stats.refresh_stats(total=False)
    print("written; stats refreshed")


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument('--datafile', default='fill_odd_j_zero')
    ap.add_argument('--new', help='json list of new smf_newspaces rows of odd j')
    ap.add_argument('--apply', action='store_true')
    a = ap.parse_args()
    main(a.datafile, a.new, a.apply)
