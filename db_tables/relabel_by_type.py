"""
Relabel every Siegel newform by type (common_populate.number_by_type): 2.K.N.k.j.c.x becomes
2.K.N.k.j.T.c.x, T the automorphic type, the orbits of each type ordered by dimension and then by
the traces of the Dirichlet coefficients.  Every hecke_orbit_code changes (the type goes into bits
4-7); the space labels and the codes of the spaces do not.

    sage -python -m smf_lmfdb.db_tables.relabel_by_type PREFIX            # dry run

Dry run (nothing is written): PREFIX_map.json, {old label: [new label, hecke_orbit, old code,
new code]}, and PREFIX_summary.json with the checks and the number of rows each table would
change:

  smf_newforms        label, hecke_orbit, hecke_orbit_code
  smf_hecke_nf        label, hecke_orbit_code
  smf_hecke_traces, smf_qexp_coeffs, smf_qexp_short
                      hecke_orbit_code
  lfunc_instances.url, lfunc_lfunctions.origin, lfunc_search.instance_urls
                      the newform URL ModularForm/GSp/Q/2/F/N/k.j/c/x -> .../N/k.j/T/c/x

Checks: the new labels and codes are distinct; every code of the other tables is that of a
newform (no orphans); no new code equals the code of a space (smf_newspaces, whose codes are
those of smf_hecke_newspace_traces).
"""
import json
import sys
from collections import Counter

from lmfdb import db
from psycopg.sql import SQL

from smf_lmfdb.db_tables.common_populate import number_by_type

NF_COLS = ['label', 'space_label', 'aut_rep_type', 'dim', 'traces', 'trace_lambda_p', 'degree', 'family',
           'level', 'weight', 'char_orbit_index', 'hecke_orbit', 'hecke_orbit_code']
CODE_TABLES = ['smf_hecke_nf', 'smf_hecke_traces', 'smf_qexp_coeffs', 'smf_qexp_short']
URL_COLS = [('lfunc_instances', 'url'), ('lfunc_lfunctions', 'origin'), ('lfunc_search', 'instance_urls')]


def url_of(label):
    g, F, N, k, j = label.split('.')[:5]
    rest = label.split('.')[5:]
    return 'ModularForm/GSp/Q/%s/%s/%s/%s.%s/%s' % (g, F, N, k, j, '/'.join(rest))


def distinct_codes(table):
    cur = db._execute(SQL('SELECT hecke_orbit_code, COUNT(*) FROM "%s" GROUP BY hecke_orbit_code' % table))
    return {int(c): int(n) for c, n in cur}


def main(prefix):
    forms = list(db.smf_newforms.search({}, NF_COLS))
    new = number_by_type(forms)
    old_code = {f['label']: int(f['hecke_orbit_code']) for f in forms}
    summary = {'newforms': len(forms), 'by_type': dict(Counter(f['aut_rep_type'] for f in forms))}

    labels = [v[0] for v in new.values()]
    codes = [v[2] for v in new.values()]
    summary['new_labels_distinct'] = len(set(labels)) == len(labels)
    summary['new_codes_distinct'] = len(set(codes)) == len(codes)
    summary['codes_fit_bigint'] = all(0 < c < 2**63 for c in codes)
    space_codes = {int(c) for c in db.smf_newspaces.search({}, 'hecke_orbit_code')}
    summary['new_codes_equal_to_a_space_code'] = len(space_codes & set(codes))
    summary['old_codes_equal_to_a_space_code'] = len(space_codes & set(old_code.values()))
    summary['moved_within_type'] = sum(1 for f in forms if new[f['label']][1] != f['hecke_orbit'])

    code_map = {old_code[l]: v[2] for l, v in new.items()}
    summary['tables'] = {}
    for t in CODE_TABLES:
        dc = distinct_codes(t)
        orphans = sorted(c for c in dc if c not in code_map)
        summary['tables'][t] = {'rows': sum(dc.values()), 'codes': len(dc),
                                'rows_to_change': sum(n for c, n in dc.items() if c in code_map),
                                'orphan_codes': len(orphans), 'orphan_rows': sum(dc[c] for c in orphans),
                                'orphan_examples': orphans[:5]}
    hnf = list(db.smf_hecke_nf.search({}, ['label', 'hecke_orbit_code']))
    summary['hecke_nf_label_matches_newform'] = sum(1 for r in hnf if r['label'] in new and old_code[r['label']] == int(r['hecke_orbit_code']))
    summary['hecke_nf_rows'] = len(hnf)

    url_map = {url_of(l): url_of(v[0]) for l, v in new.items()}
    summary['urls'] = {}
    for t, c in URL_COLS:
        rows = list(db._execute(SQL('SELECT id, "%s"::text FROM "%s" WHERE "%s"::text LIKE %%s' % (c, t, c)), ['%ModularForm/GSp/Q/2/%']))
        changes = []
        for i, v in rows:
            hits = [u for u in url_map if u in v and (v.find(u) + len(u) == len(v) or not v[v.find(u) + len(u)].isalnum())]
            changes.append([int(i), v, hits and url_map[max(hits, key=len)]])
        summary['urls']['%s.%s' % (t, c)] = changes

    json.dump({l: [v[0], v[1], old_code[l], v[2]] for l, v in new.items()}, open(prefix + '_map.json', 'w'))
    json.dump(summary, open(prefix + '_summary.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != 'urls'}, indent=1))
    for k, v in summary['urls'].items():
        print(k, len(v), v[:2])
    print('dry run: nothing written; map in %s_map.json' % prefix)


if __name__ == '__main__':
    main(sys.argv[1])
