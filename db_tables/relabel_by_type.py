"""
Relabel every Siegel newform by type (common_populate.number_by_type): 2.K.N.k.j.c.x becomes
2.K.N.k.j.T.c.x, T the automorphic type, the orbits of each type ordered by dimension and then by
the traces of the Dirichlet coefficients.  Every hecke_orbit_code changes (the type goes into bits
4-7); the space labels and the codes of the spaces do not.

    sage -python -m smf_lmfdb.db_tables.relabel_by_type PREFIX            # dry run
    sage -python -m smf_lmfdb.db_tables.relabel_by_type PREFIX --test     # apply to temporary copies, roll back
    sage -python -m smf_lmfdb.db_tables.relabel_by_type PREFIX --apply    # apply to the database
    sage -python -m smf_lmfdb.db_tables.relabel_by_type PREFIX --revert   # undo --apply from its files

Dry run (a read-only session: the server refuses any write, even of a temporary table; only
the local files are written): PREFIX_map.json, {old label: [new label, hecke_orbit, old code,
new code]}, and PREFIX_summary.json with the checks and the number of rows each table would
change:

  smf_newforms        label, hecke_orbit, hecke_orbit_code
  smf_hecke_nf        label, hecke_orbit_code
  smf_hecke_traces, smf_qexp_coeffs, smf_qexp_short
                      hecke_orbit_code
  smf_hecke_cc        label (the orbit's label, then .n.i), hecke_orbit, hecke_orbit_code; only if the
                      table exists, so that it can be created before the relabel
  lfunc_instances.url, lfunc_lfunctions.origin, lfunc_search.instance_urls
                      the newform URL ModularForm/GSp/Q/g/F/N/k.j/c/x -> .../N/k.j/T/c/x (every degree g)
  smf_newforms.minimal_twist, smf_twists_nf.source_label (and source_hecke_orbit),
  smf_twists_nf.target_label (and target_hecke_orbit), smf_twists_nf.twist_class_label,
  hmf_newforms_test.siegel_lift
                      newform labels, by the map (LABEL_COLS; a table or column that does not
                      exist is skipped).  The representative of a twist class keeps its form: it
                      was the least label in the old scheme, and add_twists --refresh may choose
                      another form under the new labels.

Checks: every form has one of the types common_populate.TYPES; the new labels and codes are distinct; every code of smf_hecke_nf and smf_hecke_traces is
that of a newform; every row of smf_hecke_cc has a newform's code and its label starts with that
newform's label; no new code equals the code of a space (smf_newspaces) or an old code.  Rows of
smf_qexp_coeffs whose code is no newform's (4 codes, 10114 rows, from an older encoding) are left
as they are.  Every value of a label column is a newform label of the map.

--apply: the dry run, then PREFIX_backup.json (the old label, hecke_orbit and code of every
smf_newforms and smf_hecke_nf row, and the old value of every URL changed); then, in one
transaction (DelayCommit: any error rolls everything back), a mapping table (old code -> new
code, new label, new hecke_orbit) and one UPDATE ... FROM per table, the URLs by id; then the
read-back (verify) inside the same transaction; then refresh_stats; then the table smf_old_labels
(old label -> new label) that the site uses to redirect the old URLs.  The map is a bijection, so
the relabel is undone by applying it backwards: --revert.

--revert: from PREFIX_map.json and PREFIX_backup.json of the --apply, the inverse map (new code ->
old code, old label, old hecke_orbit), with the same statements and read-back in one transaction.
Every table is reverted by the map against its current contents: the URL columns are scanned again
(new URL -> old URL, as the dry run does forwards) and smf_hecke_cc is relabelled whenever it exists,
so rows written after --apply go back too.  A row that cannot be mapped back (a URL of no form of
the map, a cc row of no form or whose label disagrees with its code) stops the revert before any
write.  It leaves smf_old_labels (the old site does not read it; drop it by hand if the
relabel is not redone).

--test: the same statements and the same read-back on session-local temporary copies (full
copies of smf_newforms, smf_hecke_nf and the L-function rows with a Siegel URL; for the three
large tables the rows of 200 codes and of the orphan codes), then a rollback.  The database is
only read.
"""
import json
import random
import re
import sys
from collections import Counter

from lmfdb import db
from psycodict.utils import DelayCommit
from psycopg.sql import SQL, Identifier

from smf_lmfdb.db_tables.common_populate import number_by_type, TYPES

NF_COLS = ['label', 'space_label', 'aut_rep_type', 'dim', 'traces', 'trace_lambda_p', 'degree', 'family',
           'level', 'weight', 'char_orbit_index', 'hecke_orbit', 'hecke_orbit_code']
CODE_TABLES = ['smf_hecke_nf', 'smf_hecke_traces', 'smf_qexp_coeffs', 'smf_qexp_short']
BIG = ['smf_hecke_traces', 'smf_qexp_coeffs', 'smf_qexp_short']
CC = 'smf_hecke_cc'          # the complex embeddings: label g.C.N.k.j.c.x.n.i, relabelled when the table exists
CC_SUFFIX = r'\.[0-9]+\.[0-9]+$'   # the .n.i that follows the orbit's label
URL_COLS = [('lfunc_instances', 'url'), ('lfunc_lfunctions', 'origin'), ('lfunc_search', 'instance_urls')]
# columns holding newform labels: (table, label column, hecke_orbit column of that form or None)
LABEL_COLS = [('smf_newforms', 'minimal_twist', None),
              ('smf_twists_nf', 'source_label', 'source_hecke_orbit'),
              ('smf_twists_nf', 'target_label', 'target_hecke_orbit'),
              ('smf_twists_nf', 'twist_class_label', None),
              ('hmf_newforms_test', 'siegel_lift', None)]
# the URLs of newforms of every degree (the degree 3/4 forms of add_higher_degree too), not the
# legacy URLs ModularForm/GSp/Q/Sp4Z/...
URL_RE = 'ModularForm/GSp/Q/[0-9]+/'


class Rollback(Exception):
    pass


def url_of(label):
    g, F, N, k, j = label.split('.')[:5]
    return 'ModularForm/GSp/Q/%s/%s/%s/%s.%s/%s' % (g, F, N, k, j, '/'.join(label.split('.')[5:]))


def present_label_cols():
    """The LABEL_COLS whose table and columns exist"""
    out = []
    for t, c, o in LABEL_COLS:
        have = {r[0] for r in db._execute(SQL('SELECT column_name FROM information_schema.columns WHERE '
                                              "table_schema = 'public' AND table_name = %s"), [t])}
        if c in have and (o is None or o in have):
            out.append((t, c, o))
    return out


def label_col_values(table, c, o):
    """{value: rows} of the non-NULL values of the column c (with o: {(value, orbit): rows})"""
    cols = SQL(', ').join([Identifier(c)] + ([Identifier(o)] if o else []))
    cur = db._execute(SQL('SELECT {}, COUNT(*) FROM {} WHERE {} IS NOT NULL GROUP BY {}').format(cols, Identifier(table), Identifier(c), cols))
    return {(tuple(r[:-1]) if o else r[0]): int(r[-1]) for r in cur}


def distinct_codes(table):
    cur = db._execute(SQL('SELECT hecke_orbit_code, COUNT(*) FROM {} GROUP BY hecke_orbit_code').format(Identifier(table)))
    return {int(c): int(n) for c, n in cur}


def new_url(v, url_map):
    """The value v (a URL, or a text[] as text) with each newform URL replaced; None if none is."""
    out, changed = v, False
    for u in sorted((u for u in url_map if u in v), key=len, reverse=True):
        i = out.find(u)
        end = i + len(u)
        if i >= 0 and (end == len(out) or not out[end].isalnum()):
            out = out[:i] + url_map[u] + out[end:]
            changed = True
    return out if changed else None


def scan_urls():
    """{(table, column): [(id, value as text)]} of the rows of URL_COLS whose value matches URL_RE"""
    out = {}
    for t, c in URL_COLS:
        rows = db._execute(SQL('SELECT id, {}::text FROM {} WHERE {}::text ~ %s').format(Identifier(c), Identifier(t), Identifier(c)), [URL_RE])
        out[(t, c)] = [(int(i), v) for i, v in rows]
    return out


def cc_check(rows, by_code):
    """The rows (label, hecke_orbit_code, ...) of smf_hecke_cc whose code is no code of by_code
    ({code: orbit label}), and those whose label is not that orbit's label followed by .n.i"""
    orphan = [r for r in rows if int(r[1]) not in by_code]
    mismatch = [r for r in rows if int(r[1]) in by_code and not re.fullmatch(re.escape(by_code[int(r[1])]) + CC_SUFFIX, r[0])]
    return orphan, mismatch


def revert_urls(rows, inv, backup_rows=()):
    """The URL changes of --revert for one column: rows [(id, value)] as scan_urls gives them now,
    inv {new URL: old URL}, backup_rows [[id, old value, new value]] of the --apply.  Returns
    ([(id, value, value to restore)], problems): a row with no URL of inv, a row with a URL of inv
    left after the replacement, and a row that still holds its value of the --apply but whose
    restored value differs from the one in the backup are problems."""
    was = {int(i): (v, w) for i, v, w in backup_rows}
    out, bad = [], []
    for i, v in rows:
        w = new_url(v, inv)
        if w is None:
            bad.append((i, v, 'no newform URL of the map'))
        elif new_url(w, inv) is not None:
            bad.append((i, v, 'a newform URL of the map is left', w))
        elif i in was and was[i][1] == v and was[i][0] != w:
            bad.append((i, v, 'the backup has another old value', was[i][0], w))
        else:
            out.append((i, v, w))
    return out, bad


def plan():
    forms = list(db.smf_newforms.search({}, NF_COLS))
    bad_types = Counter(f['aut_rep_type'] for f in forms if f['aut_rep_type'] not in TYPES)
    if bad_types:
        raise ValueError('forms whose type is none of %s: %s, e.g. %s' % (TYPES, dict(bad_types),
                         [f['label'] for f in forms if f['aut_rep_type'] not in TYPES][:5]))
    new = number_by_type(forms)
    old_code = {f['label']: int(f['hecke_orbit_code']) for f in forms}
    m = {l: (v[0], v[1], old_code[l], v[2]) for l, v in new.items()}
    S = {'newforms': len(forms), 'by_type': dict(Counter(f['aut_rep_type'] for f in forms)),
         'by_degree_family_type': {'%s.%s.%s' % k: n for k, n in sorted(Counter((f['degree'], f['family'], f['aut_rep_type']) for f in forms).items())},
         'moved_by_type': dict(Counter(f['aut_rep_type'] for f in forms if new[f['label']][1] != f['hecke_orbit']))}
    labels = [v[0] for v in m.values()]
    codes = [v[3] for v in m.values()]
    space_codes = {int(c) for c in db.smf_newspaces.search({}, 'hecke_orbit_code')}
    S['new_labels_distinct'] = len(set(labels)) == len(labels)
    S['new_codes_distinct'] = len(set(codes)) == len(codes)
    S['codes_fit_bigint'] = all(0 < c < 2**63 for c in codes)
    S['new_codes_equal_to_a_space_code'] = len(space_codes & set(codes))
    S['new_codes_equal_to_an_old_code'] = len(set(old_code.values()) & set(codes))
    S['new_labels_equal_to_an_old_label'] = len(set(old_code) & set(labels))
    S['old_codes_equal_to_a_space_code'] = len(space_codes & set(old_code.values()))
    S['moved_within_type'] = sum(1 for f in forms if m[f['label']][1] != f['hecke_orbit'])
    code_map = {v[2]: v[3] for v in m.values()}
    old_orbit = {f['label']: f['hecke_orbit'] for f in forms}
    S['tables'] = {}
    orphans = {}
    for t in CODE_TABLES:
        dc = distinct_codes(t)
        orphans[t] = sorted(c for c in dc if c not in code_map)
        S['tables'][t] = {'rows': sum(dc.values()), 'codes': len(dc),
                          'rows_to_change': sum(n for c, n in dc.items() if c in code_map),
                          'orphan_codes': len(orphans[t]), 'orphan_rows': sum(dc[c] for c in orphans[t]),
                          'orphan_examples': orphans[t][:5]}
    hnf = list(db.smf_hecke_nf.search({}, ['label', 'hecke_orbit_code']))
    S['hecke_nf_rows'] = len(hnf)
    S['hecke_nf_label_matches_newform'] = sum(1 for r in hnf if r['label'] in m and m[r['label']][2] == int(r['hecke_orbit_code']))
    S['cc'] = None
    if CC in db.tablenames:
        cc = list(db._execute(SQL('SELECT label, hecke_orbit_code FROM {}').format(Identifier(CC))))
        orphan, mismatch = cc_check(cc, {v[2]: l for l, v in m.items()})
        S['cc'] = {'rows': len(cc), 'orphan_rows': len(orphan), 'label_mismatches': len(mismatch)}
    S['label_cols'] = {}
    for t, c, o in present_label_cols():
        vals = label_col_values(t, c, o)
        labs = Counter()
        for k, n in vals.items():
            labs[k[0] if o else k] += n
        S['label_cols']['%s.%s' % (t, c)] = {
            'rows': sum(labs.values()), 'labels': len(labs),
            'rows_to_change': sum(n for l, n in labs.items() if l in m),
            'unknown_labels': sorted(l for l in labs if l not in m)[:10],
            'unknown_rows': sum(n for l, n in labs.items() if l not in m),
            'orbit_mismatches': (sum(n for (l, x), n in vals.items() if l in m and x != old_orbit[l]) if o else None)}
    url_map = {url_of(l): url_of(v[0]) for l, v in m.items()}
    urls = {k: [(i, v, new_url(v, url_map)) for i, v in rows] for k, rows in scan_urls().items()}
    S['urls'] = {'%s.%s' % k: [[i, v, w] for i, v, w in rows] for k, rows in urls.items()}
    S['urls_unmatched'] = sum(1 for rows in urls.values() for _, _, w in rows if w is None)
    ok = (S['new_labels_distinct'] and S['new_codes_distinct'] and S['codes_fit_bigint']
          and not S['new_codes_equal_to_a_space_code'] and not S['new_codes_equal_to_an_old_code']
          and not S['new_labels_equal_to_an_old_label'] and not S['urls_unmatched']
          and S['hecke_nf_label_matches_newform'] == S['hecke_nf_rows']
          and all(S['tables'][t]['orphan_codes'] == 0 for t in ('smf_hecke_nf', 'smf_hecke_traces', 'smf_qexp_short'))
          and (S['cc'] is None or (S['cc']['orphan_rows'] == 0 and S['cc']['label_mismatches'] == 0))
          and all(v['unknown_rows'] == 0 and not v['orbit_mismatches'] for v in S['label_cols'].values()))
    S['ok'] = ok
    return m, S, urls, orphans


def make_map_table(m, name):
    db._execute(SQL('CREATE TEMP TABLE {} (old bigint PRIMARY KEY, new bigint NOT NULL, new_label text NOT NULL, '
                    'new_orbit integer NOT NULL, old_label text NOT NULL UNIQUE) ON COMMIT DROP').format(Identifier(name)))
    rows = [(v[2], v[3], v[0], v[1], l) for l, v in m.items()]
    for i in range(0, len(rows), 2000):
        chunk = rows[i:i + 2000]
        db._execute(SQL('INSERT INTO {} VALUES ' + ','.join(['(%s,%s,%s,%s,%s)'] * len(chunk))).format(Identifier(name)),
                    [x for r in chunk for x in r])


def updates(names, mp, urls, label_cols=()):
    """The UPDATE statements, on the tables names[t] (the real ones or temporary copies)."""
    n = {}
    cur = db._execute(SQL('UPDATE {} t SET label = m.new_label, hecke_orbit = m.new_orbit, hecke_orbit_code = m.new '
                          'FROM {} m WHERE t.hecke_orbit_code = m.old').format(Identifier(names['smf_newforms']), Identifier(mp)))
    n['smf_newforms'] = cur.rowcount
    cur = db._execute(SQL('UPDATE {} t SET label = m.new_label, hecke_orbit_code = m.new '
                          'FROM {} m WHERE t.hecke_orbit_code = m.old').format(Identifier(names['smf_hecke_nf']), Identifier(mp)))
    n['smf_hecke_nf'] = cur.rowcount
    for t in BIG:
        cur = db._execute(SQL('UPDATE {} t SET hecke_orbit_code = m.new FROM {} m WHERE t.hecke_orbit_code = m.old')
                          .format(Identifier(names[t]), Identifier(mp)))
        n[t] = cur.rowcount
    if CC in names:
        cur = db._execute(SQL('UPDATE {} t SET label = m.new_label || substring(t.label from %s), hecke_orbit = m.new_orbit, '
                              'hecke_orbit_code = m.new FROM {} m WHERE t.hecke_orbit_code = m.old')
                          .format(Identifier(names[CC]), Identifier(mp)), [CC_SUFFIX])
        n[CC] = cur.rowcount
    for t, c, o in label_cols:
        sets = SQL('{} = m.new_label').format(Identifier(c))
        if o:
            sets = SQL('{}, {} = m.new_orbit').format(sets, Identifier(o))
        cur = db._execute(SQL('UPDATE {} t SET {} FROM {} m WHERE t.{} = m.old_label')
                          .format(Identifier(names[t]), sets, Identifier(mp), Identifier(c)))
        n['%s.%s' % (t, c)] = cur.rowcount
    for (t, c), rows in urls.items():
        k = 0
        for i, v, w in rows:
            if w is None:
                continue
            if c == 'instance_urls':
                cur = db._execute(SQL('UPDATE {} SET {} = %s::text[] WHERE id = %s AND {}::text = %s')
                                  .format(Identifier(names[t]), Identifier(c), Identifier(c)), [w, i, v])
            else:
                cur = db._execute(SQL('UPDATE {} SET {} = %s WHERE id = %s AND {} = %s')
                                  .format(Identifier(names[t]), Identifier(c), Identifier(c)), [w, i, v])
            assert cur.rowcount == 1, (t, c, i)
            k += 1
        n['%s.%s' % (t, c)] = k
    return n


def verify(names, m, urls, expect, label_cols=()):
    """Read back, in the same transaction: the rows each table should have changed carry new codes,
    no row carries an old code, labels agree with codes; raises on any difference."""
    new_codes = {v[3]: (v[0], v[1]) for v in m.values()}
    old_codes = {v[2] for v in m.values()}
    bad = []
    for t in ['smf_newforms', 'smf_hecke_nf']:
        cols = 'label, hecke_orbit_code' + (', hecke_orbit' if t == 'smf_newforms' else '')
        rows = list(db._execute(SQL('SELECT ' + cols + ' FROM {}').format(Identifier(names[t]))))
        for r in rows:
            c = int(r[1])
            if c not in new_codes or new_codes[c][0] != r[0] or (t == 'smf_newforms' and new_codes[c][1] != r[2]):
                bad.append((t, r))
        if len(rows) != expect[t]:
            bad.append((t, 'rows', len(rows), expect[t]))
    for t in BIG:
        dc = {int(c): int(k) for c, k in db._execute(SQL('SELECT hecke_orbit_code, COUNT(*) FROM {} GROUP BY hecke_orbit_code').format(Identifier(names[t])))}
        if any(c in old_codes for c in dc):
            bad.append((t, 'old codes remain', sorted(c for c in dc if c in old_codes)[:5]))
        if sum(k for c, k in dc.items() if c in new_codes) != expect[t]:
            bad.append((t, 'rows with new codes', sum(k for c, k in dc.items() if c in new_codes), expect[t]))
    if CC in names:
        rows = list(db._execute(SQL('SELECT label, hecke_orbit, hecke_orbit_code FROM {}').format(Identifier(names[CC]))))
        for r in rows:
            c = int(r[2])
            if c not in new_codes or new_codes[c][1] != r[1] or not re.fullmatch(re.escape(new_codes[c][0]) + CC_SUFFIX, r[0]):
                bad.append((CC, r))
        if len(rows) != expect[CC]:
            bad.append((CC, 'rows', len(rows), expect[CC]))
    new_labels = {v[0]: v[1] for v in m.values()}
    old_labels = set(m)
    for t, c, o in label_cols:
        vals = label_col_values(names[t], c, o)
        for k, n in vals.items():
            l = k[0] if o else k
            if l in old_labels or l not in new_labels or (o and k[1] != new_labels[l]):
                bad.append((t, c, k, n))
        if sum(vals.values()) != expect['%s.%s' % (t, c)]:
            bad.append((t, c, 'rows', sum(vals.values()), expect['%s.%s' % (t, c)]))
    for (t, c), rows in urls.items():
        for i, v, w in rows:
            got = list(db._execute(SQL('SELECT {}::text FROM {} WHERE id = %s').format(Identifier(c), Identifier(names[t])), [i]))
            if not got or got[0][0] != (w if w is not None else v):
                bad.append((t, c, i, got))
    if bad:
        raise AssertionError('read back: %d differences, e.g. %s' % (len(bad), bad[:5]))


def copy_tables(orphans):
    """Temporary copies (ON COMMIT DROP) for --test; returns the names and the expected counts."""
    names, expect = {}, {}
    for t in ['smf_newforms', 'smf_hecke_nf']:
        names[t] = 'tmp_' + t
        db._execute(SQL('CREATE TEMP TABLE {} ON COMMIT DROP AS SELECT * FROM {}').format(Identifier(names[t]), Identifier(t)))
    nf_codes = [int(c) for c in db.smf_newforms.search({}, 'hecke_orbit_code')]
    random.seed(1)
    sample = random.sample(nf_codes, 200)
    for t in BIG:
        names[t] = 'tmp_' + t
        codes = sample + orphans[t]
        db._execute(SQL('CREATE TEMP TABLE {} ON COMMIT DROP AS SELECT * FROM {} WHERE hecke_orbit_code = ANY(%s)')
                    .format(Identifier(names[t]), Identifier(t)), [codes])
        expect[t] = list(db._execute(SQL('SELECT COUNT(*) FROM {} WHERE hecke_orbit_code = ANY(%s)').format(Identifier(names[t])), [sample]))[0][0]
    if CC in db.tablenames:
        names[CC] = 'tmp_' + CC
        db._execute(SQL('CREATE TEMP TABLE {} ON COMMIT DROP AS SELECT * FROM {}').format(Identifier(names[CC]), Identifier(CC)))
    for t in sorted({t for t, _, _ in present_label_cols()} - set(names)):
        names[t] = 'tmp_' + t
        db._execute(SQL('CREATE TEMP TABLE {} ON COMMIT DROP AS SELECT * FROM {}').format(Identifier(names[t]), Identifier(t)))
    for t, c in URL_COLS:
        names[t] = 'tmp_' + t
        db._execute(SQL('CREATE TEMP TABLE {} ON COMMIT DROP AS SELECT * FROM {} WHERE {}::text ~ %s')
                    .format(Identifier(names[t]), Identifier(t), Identifier(c)), [URL_RE])
    return names, expect


OLD_LABELS = 'smf_old_labels'


def old_label_table(m):
    """smf_old_labels: old newform label -> new label, so that the site redirects the old URLs.
    Written after the relabel has committed; if this step fails, rerun it from PREFIX_map.json."""
    if OLD_LABELS not in db.tablenames:
        db.create_table(OLD_LABELS, {'text': ['old_label', 'label']}, 'old_label',
                        table_description='Siegel newform labels before the type was added to them (2026-12), and the labels now',
                        col_description={'old_label': 'the label 2.K.N.k.j.c.x before the relabel by type',
                                         'label': 'the label 2.K.N.k.j.T.c.x now'},
                        sort=['old_label'], force_description=True)
    T = db[OLD_LABELS]
    have = {r['old_label']: r['label'] for r in T.search({}, ['old_label', 'label'])}
    rows = [{'old_label': l, 'label': v[0]} for l, v in m.items() if l not in have]
    clash = [l for l, v in m.items() if l in have and have[l] != v[0]]
    assert not clash, 'smf_old_labels disagrees with the map: %s' % clash[:5]
    if rows:
        T.insert_many(rows)
    got = {r['old_label']: r['label'] for r in T.search({}, ['old_label', 'label'])}
    assert all(got.get(l) == v[0] for l, v in m.items()), 'smf_old_labels not read back'
    print('%s: %d rows (%d new)' % (OLD_LABELS, len(got), len(rows)), flush=True)


def read_only_session():
    """Make every later transaction of this connection read only (the server refuses any INSERT,
    UPDATE, DELETE, CREATE, including of temporary tables), and check that it is."""
    db._execute(SQL('SET SESSION CHARACTERISTICS AS TRANSACTION READ ONLY'))
    ro = list(db._execute(SQL('SHOW default_transaction_read_only')))[0][0]
    assert ro == 'on', ro
    print('read-only session on %s (default_transaction_read_only = %s)' % (db.conn.info.host, ro), flush=True)


def main(prefix, mode):
    if mode == 'revert':
        return revert(prefix)
    if mode == 'dry':
        # a dry run only reads: no write transaction, no temporary tables (unlike --test)
        read_only_session()
    m, S, urls, orphans = plan()
    json.dump({l: list(v) for l, v in m.items()}, open(prefix + '_map.json', 'w'))
    json.dump(S, open(prefix + '_summary.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in S.items() if k != 'urls'}, indent=1), flush=True)
    for k, v in S['urls'].items():
        print(k, len(v), v[:2])
    assert S['ok'], "a check failed: nothing written"
    label_cols = present_label_cols()
    if mode == 'dry':
        print('dry run: nothing written; map in %s_map.json' % prefix)
        return
    if mode == 'test':
        try:
            with DelayCommit(db):
                names, expect = copy_tables(orphans)
                expect['smf_newforms'] = S['newforms']
                expect['smf_hecke_nf'] = S['hecke_nf_rows']
                if S['cc'] is not None:
                    expect[CC] = S['cc']['rows']
                expect.update({k: v['rows'] for k, v in S['label_cols'].items()})
                make_map_table(m, 'tmp_relabel_map')
                n = updates(names, 'tmp_relabel_map', urls, label_cols)
                print('test updates:', n, flush=True)
                verify(names, m, urls, expect, label_cols)
                print('test read back: ok', flush=True)
                raise Rollback()
        except Rollback:
            print('test: rolled back; the database was only read')
        return
    # apply
    backup = {'smf_newforms': list(db.smf_newforms.search({}, ['id', 'label', 'hecke_orbit', 'hecke_orbit_code'])),
              'smf_hecke_nf': list(db.smf_hecke_nf.search({}, ['id', 'label', 'hecke_orbit_code'])),
              'urls': S['urls'], 'label_cols': {}}
    if S['cc'] is not None:
        backup[CC] = list(db._execute(SQL('SELECT id, label, hecke_orbit, hecke_orbit_code FROM {}').format(Identifier(CC))))
    for t, c, o in label_cols:
        cols = SQL(', ').join([Identifier('id'), Identifier(c)] + ([Identifier(o)] if o else []))
        backup['label_cols']['%s.%s' % (t, c)] = [list(r) for r in db._execute(
            SQL('SELECT {} FROM {} WHERE {} IS NOT NULL').format(cols, Identifier(t), Identifier(c)))]
    json.dump(backup, open(prefix + '_backup.json', 'w'), default=int)
    names = {t: t for t in ['smf_newforms', 'smf_hecke_nf'] + BIG + [t for t, _ in URL_COLS] + [t for t, _, _ in label_cols]}
    expect = {'smf_newforms': S['newforms'], 'smf_hecke_nf': S['hecke_nf_rows']}
    if S['cc'] is not None:
        names[CC] = CC
        expect[CC] = S['cc']['rows']
    expect.update({t: S['tables'][t]['rows_to_change'] for t in BIG})
    expect.update({k: v['rows'] for k, v in S['label_cols'].items()})
    with DelayCommit(db):
        make_map_table(m, 'relabel_map')
        n = updates(names, 'relabel_map', urls, label_cols)
        print('updates:', n, flush=True)
        verify(names, m, urls, expect, label_cols)
        print('read back: ok; committing', flush=True)
    refresh(S['cc'] is not None, label_cols)
    old_label_table(m)
    print('relabelled; backup in %s_backup.json, map in %s_map.json' % (prefix, prefix))


def refresh(cc, label_cols):
    tables = ['smf_newforms', 'smf_hecke_nf'] + ([CC] if cc else []) + [t for t, _, _ in label_cols]
    for t in sorted(set(tables)):
        if t in db.tablenames:
            db[t].stats.refresh_stats(total=False)


def revert(prefix):
    """Undo --apply: the inverse of PREFIX_map.json (new -> old code, old label, old hecke_orbit from
    PREFIX_backup.json) and the old URLs, in one transaction with the read-back."""
    fwd = json.load(open(prefix + '_map.json'))
    backup = json.load(open(prefix + '_backup.json'))
    old_orbit = {r['label']: int(r['hecke_orbit']) for r in backup['smf_newforms']}
    assert set(old_orbit) == set(fwd), 'the backup and the map have different forms'
    # m[current label] = (label to restore, its hecke_orbit, current code, code to restore)
    m = {v[0]: (l, old_orbit[l], int(v[3]), int(v[2])) for l, v in fwd.items()}
    # the URLs and smf_hecke_cc by the map, against the current contents (like every other table),
    # not only the rows of the backup: rows written after --apply are reverted too
    inv = {url_of(l): url_of(v[0]) for l, v in m.items()}
    problems = []
    urls = {}
    for (t, c), rows in scan_urls().items():
        urls[(t, c)], bad = revert_urls(rows, inv, backup['urls'].get('%s.%s' % (t, c), []))
        problems += [(t, c) + b for b in bad]
    label_cols = present_label_cols()
    names = {t: t for t in ['smf_newforms', 'smf_hecke_nf'] + BIG + [t for t, _ in URL_COLS] + [t for t, _, _ in label_cols]}
    expect = {'smf_newforms': len(m), 'smf_hecke_nf': len(backup['smf_hecke_nf'])}
    code_map = {v[2] for v in m.values()}
    for t in BIG:
        expect[t] = sum(n for c, n in distinct_codes(t).items() if c in code_map)
    if CC in db.tablenames:
        cc = list(db._execute(SQL('SELECT label, hecke_orbit_code FROM {}').format(Identifier(CC))))
        orphan, mismatch = cc_check(cc, {v[2]: l for l, v in m.items()})
        problems += [(CC, 'code of no newform') + tuple(r) for r in orphan] + [(CC, 'label') + tuple(r) for r in mismatch]
        names[CC] = CC
        expect[CC] = len(cc)
    for t, c, o in label_cols:
        expect['%s.%s' % (t, c)] = sum(label_col_values(t, c, o).values())
    if problems:
        raise ValueError('revert: %d rows cannot be mapped back, nothing written; e.g. %s' % (len(problems), problems[:5]))
    print('revert: %d forms; expected rows %s' % (len(m), expect), flush=True)
    with DelayCommit(db):
        make_map_table(m, 'relabel_revert_map')
        n = updates(names, 'relabel_revert_map', urls, label_cols)
        print('revert updates:', n, flush=True)
        verify(names, m, urls, expect, label_cols)
        print('revert read back: ok; committing', flush=True)
    refresh(CC in names, label_cols)
    print('reverted; %s is left as it is' % OLD_LABELS)


if __name__ == '__main__':
    mode = ('apply' if '--apply' in sys.argv else 'test' if '--test' in sys.argv
            else 'revert' if '--revert' in sys.argv else 'dry')
    main(sys.argv[1], mode)
