"""
Fill the Eisenstein and total dimensions of the degree 2 spaces of family S (Gamma_0(p), p prime) of
weight k = 3, 4 in smf_newspaces, which are NULL: the generator gave them only for k >= 5.

The values (smf_newspaces_populate.smf_gamma0p_space, gamma_0_p_eis_dims):
    k = 3: no Eisenstein series; total = cusp.
    k = 4, j = 0: eis_F = 3 (all old: 3 copies of the level 1 E_4), eis_Q = 2 dim S_4(Gamma_0(p)).
    k = 4, j > 0: eis_F = 0, eis_Q = 2 dim S_{4+j}(Gamma_0(p)); old_eis_Q = 4 dim S_{4+j}(1).
Proofs: Boecherer-Ibukiyama, Surjectivity of Siegel Phi-operator for square free level and small
weight, Ann. Inst. Fourier 62 (2012) 121-144: Thm 1.1 and Cor. 1.2 (k = 4, j = 0), Thm 6.1 (k = 4,
j > 0), and the remark after Cor. 1.2 (k odd).  The boundary of Gamma_0(p) has 3 zero-dimensional
cusps and 2 one-dimensional cusps, each a copy of X_0(p).
total_dim = cusp_dim + eis_dim, and the new/old parts likewise (old part: Dimension_formulas/old_dims.py,
3 F + 4 Q of level 1).  The cusp dimensions are as stored (checked equal to the generator).

dims_proved: for j > 0 the stored cusp dimension is Wakatsuki's formula, proved for k >= 5 only, so
these rows (and so their totals) get dims_proved = false; the site marks their dimensions as
conjectural.  For j = 0 the cusp dimension is Ibukiyama's (k = 3, Thm 2.2; k = 4, Thm 2.6 as corrected
by Hashimoto) and dims_proved stays NULL (proved).

Checks: every row's stored cusp and old cusp dimensions equal the generator's; the level 1 dimensions
used equal the stored level 1 rows; at p = 2, total, eis_F and eis_Q equal the Gamma_0(2)-invariants
of the S_6-decomposition of M_{k,j}(Gamma[2]); a column already stored is not changed.

Output: PREFIX.txt (update_from_file, keyed by label), PREFIX_summary.json.

Usage (from the lmfdb root; read-only on grace: ro_run.py):
    sage -python -m smf_lmfdb.db_tables.fill_s_k34_eis [--datafile PREFIX]             # dry run
    sage -python -m smf_lmfdb.db_tables.fill_s_k34_eis [--datafile PREFIX] --apply
--apply requires the host grace, writes the file with update_from_file (not in place: undo with one
db.smf_newspaces.reload_revert()), reads back every row and refreshes the stats.
"""
import argparse
import json
from collections import Counter, defaultdict

from lmfdb import db
from smf_lmfdb.db_tables.fix_sk_traces import pg
from smf_lmfdb.db_tables.fix_s_p_new_dims import DIM_COLS, EIS_TOTAL_COLS, level1_dims, gamma0_2_invariants
from smf_lmfdb.db_tables.smf_newspaces_populate import smf_gamma0p_space, smf_gamma0p_dims_proved

COLS = EIS_TOTAL_COLS + ['dims_proved']


def plan(rows, level1_rows, summary):
    by_weight = defaultdict(list)
    for r in level1_rows:
        by_weight[tuple(r['weight'])].append(r)
    out, checks, checked = {}, Counter(), set()
    for r in sorted(rows, key=lambda r: (r['weight'], r['level'])):
        k, j = r['weight']
        p, lab = r['level'], r['label']
        assert k in (3, 4) and p > 1, lab
        if (k, j) not in checked:
            level1_dims(k, j, by_weight[(k, j)])
            checked.add((k, j))
        e = smf_gamma0p_space(k, j, p)
        for c in DIM_COLS:
            if c.startswith(('cusp', 'new_cusp', 'old_cusp')) and c in e:
                assert r.get(c) in (None, e[c]), (lab, c, r.get(c), e[c])
        assert r.get('cusp_dim') == e['cusp_dim'], (lab, r['cusp_dim'], e['cusp_dim'])
        checks['stored cusp dims = generator'] += 1
        if p == 2:
            inv = gamma0_2_invariants(k, j)
            assert (e['total_dim'], e['eis_F_dim'], e['eis_Q_dim']) == (inv['total'], inv['eis_F'], inv['eis_Q']), (lab, e, inv)
            checks['p = 2: total, eis_F, eis_Q = Gamma_0(2)-invariants of M(Gamma[2])'] += 1
        u = {}
        for c in EIS_TOTAL_COLS:
            assert c in e, (lab, c)
            assert r.get(c) in (None, e[c]), (lab, c, r.get(c), e[c])
            if r.get(c) is None:
                u[c] = int(e[c])
        assert e['total_dim'] == e['cusp_dim'] + e['eis_dim'], lab
        assert e['new_total_dim'] + e['old_total_dim'] == e['total_dim'], lab
        assert e['eis_dim'] == e['eis_F_dim'] + e['eis_Q_dim'], lab
        assert min(e[c] for c in EIS_TOTAL_COLS) >= 0, (lab, e)
        dp = smf_gamma0p_dims_proved(k, j)
        if dp is not None and r.get('dims_proved') is None:
            u['dims_proved'] = dp
        if u:
            out[lab] = u
    summary['checks'] = dict(checks)
    return out


def write_file(fname, table, rows):
    cols = [c for c in COLS if any(c in v for v in rows.values())]
    types = [table.col_type[c] for c in ['label'] + cols]
    with open(fname, 'w') as F:
        F.write("|".join(['label'] + cols) + "\n" + "|".join(types) + "\n\n")
        for lab in sorted(rows):
            F.write("|".join([lab] + [pg(rows[lab].get(c)) for c in cols]) + "\n")
    print("wrote %s (%d rows, columns %s)" % (fname, len(rows), ", ".join(cols)))


def main(datafile='fill_s_k34_eis', apply=False):
    t = db.smf_newspaces
    host = db.conn.info.host
    print("connected to", host)
    if apply:
        assert host == 'grace', "--apply needs the production host grace, not %s" % host
    proj = ['label', 'family', 'level', 'weight', 'dims_proved'] + DIM_COLS
    rows = list(t.search({'degree': 2, 'family': 'S', 'level': {'$gt': 1}}, proj))
    rows = [r for r in rows if r['weight'][0] in (3, 4)]
    L1 = list(t.search({'degree': 2, 'level': 1, 'family': {'$in': ['S', 'P']}}, proj))
    print("S rows of weight k = 3, 4: %d (total_dim NULL: %d)" % (len(rows), sum(r.get('total_dim') is None for r in rows)))
    summary = {}
    P = plan(rows, L1, summary)
    stored = {r['label']: r for r in rows}
    per = Counter()
    for lab, u in P.items():
        for c in u:
            per[c] += 1
    print(json.dumps(summary, indent=1))
    print("rows to update: %d; per column: %s" % (len(P), dict(per)))
    by = Counter((stored[l]['weight'][0], stored[l]['weight'][1] > 0, u.get('dims_proved')) for l, u in P.items())
    print("by (k, j > 0, dims_proved set to):", dict(by))
    for lab in ['2.S.2.4.0.a', '2.S.2.4.2.a', '2.S.2.4.4.a', '2.S.2.4.6.a', '2.S.5.4.0.a', '2.S.2.4.8.a', '2.S.7.4.2.a']:
        if lab in P:
            print("  e.g. %s: %s" % (lab, P[lab]))
    write_file(datafile + '.txt', t, P)
    summary['plan'] = P
    with open(datafile + '_summary.json', 'w') as F:
        json.dump(summary, F, indent=1)
    if not apply:
        print("\ndry run; pass --apply to write")
        return
    if P:
        t.update_from_file(datafile + '.txt', label_col='label', restat=False)
    labs = sorted(P)
    now = {r['label']: r for r in t.search({'label': {'$in': labs}}, ['label'] + COLS)} if labs else {}
    assert len(now) == len(labs), (len(now), len(labs))
    bad = [(l, c, now[l].get(c), v) for l in labs for c, v in P[l].items() if now[l].get(c) != v]
    print("read back: %d rows, %d mismatches" % (len(labs), len(bad)))
    assert not bad, bad[:10]
    t.stats.refresh_stats(total=False)
    print("stats refreshed")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument('--datafile', default='fill_s_k34_eis', help='prefix of the output files')
    parser.add_argument('--apply', action='store_true', help='write to the database (host grace only)')
    a = parser.parse_args()
    main(a.datafile, a.apply)
