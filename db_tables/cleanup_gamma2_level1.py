"""
Remove the eigensystems of level 1 from the spaces 2.P.2.k.j.a (Gamma[2], family P, level 2): each level
stores only its new eigenforms.  A stored row of such a space whose eigenvalues at the odd primes are
those of a form of level 1 (gamma2_level1.match_level1: Saito-Kurokawa lifts P, Siegel F and Klingen Q
Eisenstein series, non-lifts G) is deleted with everything that refers to it, and its dimension,
multiplicity * dim, moves from new_*_dim to old_*_dim of its space (gamma2_level1.dims_after).

    sage -python -m smf_lmfdb.db_tables.cleanup_gamma2_level1 PREFIX [--spaces 2.P.2.12.0.a,...]   # dry run
    sage -python -m smf_lmfdb.db_tables.cleanup_gamma2_level1 PREFIX [--spaces ...] --apply

Default: every space of family P and level 2 that stores such a row.  Per space:
- the rows: smf_newforms (by label), smf_hecke_nf, smf_hecke_traces, smf_qexp_coeffs, smf_qexp_short
  (by hecke_orbit_code), smf_hecke_cc (if the table exists); the L-functions (lfunc_instances.url,
  lfunc_lfunctions.origin, lfunc_search.instance_urls naming the newform) are counted, and --apply
  refuses if there are any;
- smf_newspaces: the dimension columns (gamma2_level1.DIM_COLUMNS); for a complete space (num_forms
  set) also num_forms and traces (the sum of multiplicity * traces over the remaining rows, which must
  be the stored traces less those of the deleted rows), and the rows of smf_hecke_newspace_traces are
  updated to it (same n, new trace_an).
Checks: new + old = total per type before and after; the old dimension of each type whose eigensystems
are all stored (every type for a complete space, the Eisenstein types for the others) is after the
cleanup that of the level 1 forms (their s[6] part) plus the multiplicity * dim of the rows moved
(gamma2_level1.check_old).

Labels: the remaining rows keep their labels (old scheme, before relabel_by_type), so the deleted ones
leave gaps (2.P.2.12.0.a.a, .b, .e for instance); relabel_by_type numbers each type of each space
afresh from the rows present (common_populate.number_by_type), so the gaps close when it runs.  The
summary shows the labels relabel_by_type would give the remaining rows of each space.

Output: PREFIX_summary.json, and with --apply PREFIX_backup.json (every row touched, written before any
write).  --apply: the plan, the backup, then in one transaction (DelayCommit: an error rolls everything
back) the deletes and updates, the read-back inside the transaction (a mismatch rolls back), then
refresh_stats.  To undo: reinsert the rows of the backup and restore the smf_newspaces and
smf_hecke_newspace_traces values from it.
"""
import json
import sys
from collections import Counter

from psycopg.sql import SQL, Identifier
from psycodict.utils import DelayCommit

from lmfdb import db
from smf_lmfdb.db_tables.common_populate import number_by_type
from smf_lmfdb.db_tables.fix_sk_invalid_lifts import jsonable
from smf_lmfdb.db_tables.gamma2_level1 import (
    DIM_COLUMNS, TYPE_COLS, level1_forms, match_level1, assert_distinct, dims_after, check_old, space_traces)

NF_COLS = ['label', 'space_label', 'aut_rep_type', 'dim', 'multiplicity', 'traces', 'trace_lambda_p', 'degree',
           'family', 'level', 'weight', 'char_orbit_index', 'hecke_orbit', 'hecke_orbit_code', 'related_objects']
CODE_TABLES = ['smf_hecke_nf', 'smf_hecke_traces', 'smf_qexp_coeffs', 'smf_qexp_short']
CC = 'smf_hecke_cc'
URL_COLS = [('lfunc_instances', 'url'), ('lfunc_lfunctions', 'origin'), ('lfunc_search', 'instance_urls')]


class Rollback(Exception):
    pass


def url_of(label):
    g, F, N, k, j = label.split('.')[:5]
    return 'ModularForm/GSp/Q/%s/%s/%s/%s.%s/%s' % (g, F, N, k, j, '/'.join(label.split('.')[5:]))


def code_tables():
    return CODE_TABLES + ([CC] if CC in db.tablenames else [])


def count_codes(t, codes):
    return list(db._execute(SQL('SELECT COUNT(*) FROM {} WHERE hecke_orbit_code = ANY(%s)').format(Identifier(t)), [codes]))[0][0]


def count_urls(labels):
    """The number of L-function rows naming one of the newforms (one scan per table: the values with a
    Gamma[2] newform URL, then the labels)."""
    urls = [url_of(l) for l in labels]
    out = {}
    for t, c in URL_COLS:
        vals = [v for (v,) in db._execute(SQL('SELECT {}::text FROM {} WHERE {}::text LIKE %s').format(
            Identifier(c), Identifier(t), Identifier(c)), ['%ModularForm/GSp/Q/2/P/2/%'])]
        out['%s.%s' % (t, c)] = sum(1 for v in vals if any(
            u in v and (v.find(u) + len(u) == len(v) or not v[v.find(u) + len(u)].isalnum()) for u in urls))
    return out


def plan_space(s):
    lab = s['label']
    k, j = s['weight']
    stored = list(db.smf_newforms.search({'space_label': lab}, NF_COLS))
    L1 = level1_forms(k, j)
    hits = []
    for r in stored:
        m = match_level1(r['trace_lambda_p'] or [], r['dim'], r['aut_rep_type'], L1, r['label'])
        if m:
            hits.append((r, m))
    if not hits:
        return None
    assert_distinct([(r['label'], m['label']) for r, m in hits], lab)
    moved = Counter()
    for r, _ in hits:
        moved[r['aut_rep_type']] += r['dim'] * (r['multiplicity'] or 1)
    after = dims_after(s, moved)
    complete = s.get('num_forms') is not None
    if complete:
        assert s['num_forms'] == len(stored), "%s: num_forms %s, %d rows stored" % (lab, s['num_forms'], len(stored))
    # the types whose eigensystems are all stored
    full = [T for T, (cn, _, _) in TYPE_COLS.items()
            if sum(r['dim'] * (r['multiplicity'] or 1) for r in stored if r['aut_rep_type'] == T) == (s.get(cn) or 0)]
    old_check = check_old(after, L1, moved, types=full)
    gone = {r['label'] for r, _ in hits}
    rest = [r for r in stored if r['label'] not in gone]
    rep = {'space': lab, 'id': s['id'], 'hecke_orbit_code': s['hecke_orbit_code'], 'complete': complete,
           'level1_forms': [f['label'] for f in L1],
           'delete': [{'label': r['label'], 'type': r['aut_rep_type'], 'dim': r['dim'], 'multiplicity': r['multiplicity'],
                       'level1': m['label'], 'related_objects': r['related_objects'], 'hecke_orbit_code': r['hecke_orbit_code']}
                      for r, m in hits],
           'remaining': sorted(r['label'] + ':' + r['aut_rep_type'] for r in rest),
           'dims_before': {c: s.get(c) for c in DIM_COLUMNS}, 'dims_after': after,
           'types_all_stored': full, 'old_dims_check': old_check,
           'level1_unmatched': sorted({f['label'] for f in L1 if f['aut_rep_type'] in full} - {m['label'] for _, m in hits}),
           'old_dims_ok': all(a == b for a, b in old_check.values())}
    upd = dict(after)
    rep['_nst'], rep['_nst_delete'] = {}, False
    nst = {int(r['n']): int(r['trace_an']) for r in db.smf_hecke_newspace_traces.search(
        {'hecke_orbit_code': s['hecke_orbit_code']}, ['n', 'trace_an'])}
    if complete and not rest:
        # nothing new remains: num_forms 0, traces NULL, no smf_hecke_newspace_traces rows (as the other empty newspaces)
        upd['num_forms'], upd['traces'] = 0, None
        rep['num_forms'] = [s['num_forms'], 0]
        rep['traces_consistent'] = True
        rep['newspace_traces'] = {'rows': len(nst), 'same_n': True, 'changed': 0, 'deleted': len(nst)}
        rep['_nst_delete'] = bool(nst)
    elif complete:
        num_forms, traces = space_traces(rest)
        old_tr = s['traces']
        # the stored traces less those of the deleted rows
        expect = []
        for n in range(len(traces)):
            vals = [old_tr[n]] + [r['traces'][n] for r, _ in hits]
            expect.append(None if any(v is None or v == 'NULL' for v in vals)
                          else int(old_tr[n]) - sum((r['multiplicity'] or 1) * int(r['traces'][n]) for r, _ in hits))
        rep['traces_consistent'] = all(t == e for t, e in zip(traces, expect) if t is not None) and len(traces) == len(old_tr)
        upd['num_forms'], upd['traces'] = num_forms, traces
        new_nst = {n: x for n, x in enumerate(traces, 1) if x is not None}
        rep['newspace_traces'] = {'rows': len(nst), 'same_n': set(nst) == set(new_nst) or not nst,
                                  'changed': sum(1 for n in nst if nst[n] != new_nst.get(n))}
        rep['num_forms'] = [s['num_forms'], num_forms]
        rep['traces_1_3_5'] = [[old_tr[i] for i in (0, 2, 4)], [traces[i] for i in (0, 2, 4)]]
        rep['_nst'] = new_nst if nst else {}
    rep['_upd'] = upd
    # what relabel_by_type would give the remaining rows
    rep['relabel_by_type'] = {l: v[0] for l, v in number_by_type(rest).items()} if rest else {}
    return rep


def main(prefix, spaces=None, apply=False):
    q = {'family': 'P', 'level': 2}
    if spaces:
        q['label'] = {'$in': spaces}
    reps = []
    for s in db.smf_newspaces.search(q, projection=3, sort=['weight']):
        r = plan_space(s)
        if r:
            reps.append(r)
    codes = [int(d['hecke_orbit_code']) for r in reps for d in r['delete']]
    labels = [d['label'] for r in reps for d in r['delete']]
    counts = {t: count_codes(t, codes) for t in code_tables()} if codes else {}
    counts['smf_newforms'] = len(labels)
    urls = count_urls(labels) if labels else {}
    ok = all(r['old_dims_ok'] for r in reps) and all(r.get('traces_consistent', True) for r in reps) \
        and all(r.get('newspace_traces', {}).get('same_n', True) for r in reps) and not any(urls.values())
    S = {'host': db.conn.info.host, 'user': db.conn.info.user, 'spaces': len(reps), 'rows': len(labels),
         'by_type': dict(Counter(d['type'] for r in reps for d in r['delete'])),
         'rows_per_table': counts, 'lfunctions': urls, 'ok': ok,
         'plan': [{k: v for k, v in r.items() if not k.startswith('_')} for r in reps]}
    json.dump(jsonable(S), open(prefix + '_summary.json', 'w'), indent=1)
    print("host %s user %s" % (S['host'], S['user']))
    for r in reps:
        ch = {c: [r['dims_before'][c], v] for c, v in r['dims_after'].items() if r['dims_before'][c] != v}
        print("%s%s: delete %s; dims %s; old check %s%s" % (
            r['space'], '' if r['complete'] else ' (incomplete)',
            [(d['label'], d['type'], d['dim'], d['multiplicity'], d['level1']) for d in r['delete']], ch,
            r['old_dims_check'], '; num_forms %s, traces consistent %s, newspace_traces %s' % (
                r['num_forms'], r['traces_consistent'], r['newspace_traces']) if r['complete'] else ''))
    print("rows to delete: %s; per table %s; L-functions %s; checks ok: %s" % (S['by_type'], counts, urls, ok))
    print("wrote %s_summary.json" % prefix)
    if not apply:
        print("dry run: nothing written")
        return
    assert ok, "a check failed: nothing written"
    # backup of every row touched
    backup = {'smf_newspaces': list(db.smf_newspaces.search({'id': {'$in': [r['id'] for r in reps]}}, projection=3)),
              'smf_newforms': list(db.smf_newforms.search({'label': {'$in': labels}}, projection=3)),
              'smf_hecke_newspace_traces': list(db.smf_hecke_newspace_traces.search(
                  {'hecke_orbit_code': {'$in': [r['hecke_orbit_code'] for r in reps if r['_nst'] or r['_nst_delete']]}}, projection=3))}
    for t in code_tables():
        if counts.get(t):
            backup[t] = list(db[t].search({'hecke_orbit_code': {'$in': codes}}, projection=3))
    json.dump(jsonable(backup), open(prefix + '_backup.json', 'w'))
    print("wrote %s_backup.json: %s" % (prefix, {t: len(v) for t, v in backup.items()}), flush=True)
    try:
        with DelayCommit(db):
            n = {}
            n['smf_newforms'] = db._execute(SQL('DELETE FROM smf_newforms WHERE label = ANY(%s)'), [labels]).rowcount
            for t in code_tables():
                if counts.get(t):
                    n[t] = db._execute(SQL('DELETE FROM {} WHERE hecke_orbit_code = ANY(%s)').format(Identifier(t)), [codes]).rowcount
            for r in reps:
                u = r['_upd']
                cols = [c for c in u if c != 'traces']
                sets = [SQL('{} = %s').format(Identifier(c)) for c in cols]
                vals = [u[c] for c in cols]
                if 'traces' in u:
                    sets.append(SQL('traces = %s::numeric[]'))
                    vals.append(None if u['traces'] is None else '{' + ','.join('NULL' if x is None else str(x) for x in u['traces']) + '}')
                db._execute(SQL('UPDATE smf_newspaces SET {} WHERE id = %s').format(SQL(', ').join(sets)), vals + [r['id']])
                if r['_nst_delete']:
                    db._execute(SQL('DELETE FROM smf_hecke_newspace_traces WHERE hecke_orbit_code = %s'), [r['hecke_orbit_code']])
                for nn, x in r['_nst'].items():
                    db._execute(SQL('UPDATE smf_hecke_newspace_traces SET trace_an = %s::numeric WHERE hecke_orbit_code = %s AND n = %s'),
                                [str(x), r['hecke_orbit_code'], nn])
            print("deleted:", n, flush=True)
            # read back inside the transaction
            bad = []
            if n['smf_newforms'] != len(labels):
                bad.append(('smf_newforms deleted', n['smf_newforms'], len(labels)))
            for t in code_tables():
                if counts.get(t) and n.get(t) != counts[t]:
                    bad.append((t + ' deleted', n.get(t), counts[t]))
                if count_codes(t, codes):
                    bad.append((t, 'rows remain'))
            if db.smf_newforms.count({'label': {'$in': labels}}):
                bad.append(('smf_newforms', 'rows remain'))
            for r in reps:
                u = r['_upd']
                got = db.smf_newspaces.lucky({'id': r['id']}, list(u))
                for c, v in u.items():
                    g = got.get(c)
                    if c == 'traces':
                        g = None if g is None else [None if x is None else int(x) for x in g]
                    elif g is not None:
                        g = int(g)
                    if g != v:
                        bad.append((r['space'], c))
                if r['_nst'] or r['_nst_delete']:
                    got = {int(x['n']): int(x['trace_an']) for x in db.smf_hecke_newspace_traces.search(
                        {'hecke_orbit_code': r['hecke_orbit_code']}, ['n', 'trace_an'])}
                    if got != r['_nst']:
                        bad.append((r['space'], 'smf_hecke_newspace_traces'))
            if bad:
                print("read back FAILED, rolling back:", bad, flush=True)
                raise Rollback()
            print("read back: ok; committing", flush=True)
    except Rollback:
        print("rolled back: nothing written")
        return
    for t in ['smf_newforms', 'smf_newspaces', 'smf_hecke_newspace_traces'] + [t for t in code_tables() if counts.get(t)]:
        db[t].stats.refresh_stats(total=False)
    print("done; backup in %s_backup.json" % prefix)


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    sp = None
    for a in sys.argv[1:]:
        if a.startswith('--spaces='):
            sp = a.split('=', 1)[1].split(',')
    if '--spaces' in sys.argv:
        sp = sys.argv[sys.argv.index('--spaces') + 1].split(',')
        args = [a for a in args if a != sys.argv[sys.argv.index('--spaces') + 1]]
    main(args[0], spaces=sp, apply='--apply' in sys.argv)
