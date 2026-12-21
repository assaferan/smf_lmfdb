"""
Correct the new/old dimensions of the degree 2 spaces of family S (Gamma_0(p), p prime) and of family
P at level 2 (Gamma[2]) in smf_newspaces.

New means, as for classical modular forms and as add_gamma2_forms / gamma2_level1 already do for
Gamma[2], not coming from a lower level, here level 1.  The old part is a fixed number of copies of
each level 1 eigensystem, by type (Dimension_formulas/old_dims.py):
    Gamma_0(p): 4 G + 3 P (old_cusp), 3 F + 4 Q (old_eis)  [Schmidt 2005, Table 3: type I, IIb]
    Gamma[2]:  45 G + 15 P,           15 F + 45 Q          [Sp(4,F_2)/Borel, /Siegel parabolic]
The K(p)-newforms (local types IIa, Vb, ...) count as new.  (Ibukiyama's stricter notion, which would
also exclude them, is not implemented.)  The new part is the stored dimension minus the old part.

Bugs corrected:
S  every S row of prime level stores new_cusp_dim = cusp_dim and old_cusp_dim = 0 (the generator never
   subtracted the level 1 forms), and no old_cusp_{G,P,Y}_dim or Eisenstein split.  The update sets
   old_cusp_dim, old_cusp_{G,P,Y}_dim, new_cusp_dim and, where total_dim is stored and right (k >= 5,
   j > 0 or k odd), eis_dim, eis_{F,Q}_dim and their new/old parts and new/old_total_dim.  The split of
   the new cuspidal part by type stays unknown (NULL).  Level 1 rows are not touched.
P  126 level 2 spaces with j > 0 and no forms of type G loaded store old_cusp_G_dim = G1 (the s[6] part
   only) instead of 45 G1, so new_cusp_G_dim, new_cusp_dim and new_total_dim are too big.  The rule must
   reproduce every j = 0 space and every space with G forms loaded (asserted), whose old parts were set
   by add_gamma2_forms / cleanup_gamma2_level1 from the eigenvalues.
Optional, kept apart (separate update files):
S_k3  cusp_dim of weight (3, 0): Wakatsuki's formula, proved for k >= 5, was used for every k; at k = 3
      it gives one less than Ibukiyama's Theorem 2.2 for every p (-1 for p <= 13).  The S update
      already computes new_cusp_dim from the corrected value, so apply S_k3 together with S.
S_j0  total_dim of weight (k, 0), k even >= 6: the generator left out the 3 Siegel Eisenstein series
      (the 0-dimensional cusps; Hashimoto's scalar formula, scalar_valued_form_gamma_0_p_mod_dim, has
      them), so total_dim is 3 short; with it the Eisenstein split and new/old_total_dim of these rows.

The expected values come from the corrected generators (smf_newspaces_populate.smf_gamma0p_space,
sage_functions.smf_dims_degree_2_level_2), checked against: the stored level 1 rows (the level 1 dims
used), the stored cusp_dim / total_dim (Wakatsuki, k = 4 Ibukiyama), and at p = 2 the Gamma_0(2)-invariants
of the S_6-decomposition of M_{k,j}(Gamma[2]) (multiplicities of s[6] + s[4,2] + s[2,2,2]).

Output: PREFIX_S.txt, PREFIX_P.txt, PREFIX_S_k3.txt, PREFIX_S_j0.txt (update_from_file, keyed by label;
\\N = leave the column as it is: the non-inplace update merges with COALESCE), PREFIX_summary.json.

Usage (from the lmfdb root; read-only on grace: ro_run.py):
    sage -python -m smf_lmfdb.db_tables.fix_s_p_new_dims [--datafile PREFIX]                      # dry run
    sage -python -m smf_lmfdb.db_tables.fix_s_p_new_dims [--datafile PREFIX] --apply [--parts S,P,S_k3]
--apply requires the host grace, runs the same checks, writes each selected file with update_from_file
(not in place: each non-empty part makes its own backup table, so undo with one
db.smf_newspaces.reload_revert() per part applied, most recent first), reads back every row and
refreshes the stats.
"""
import argparse
import json
from collections import Counter, defaultdict

from lmfdb import db
from smf_lmfdb.db_tables.fix_sk_traces import pg
import smf_lmfdb.db_tables.sage_functions as sf
from smf_lmfdb.db_tables.smf_newspaces_populate import smf_gamma0p_space
from smf_lmfdb.Dimension_formulas.old_dims import GAMMA0P_MULT
from smf_lmfdb.Dimension_formulas.Congruence_Subgroup_Gamma_0_p.DimensionFormulasGamma_0_p import cusp_form_gamma_0_p_chi_dim
from sage.all import ConstantFunction

TYPES = ['total', 'cusp', 'eis', 'eis_F', 'eis_Q', 'cusp_P', 'cusp_Y', 'cusp_G']
DIM_COLS = [p + t + '_dim' for t in TYPES for p in ('', 'new_', 'old_')]
EIS_TOTAL_COLS = [c for c in DIM_COLS if 'eis' in c or 'total' in c]
PARTS = ['S', 'P', 'S_k3', 'S_j0']
# the order of the S_6 irreps in All_List_Mult_Irrep_*; Gamma_0(2)/Gamma[2] fixes a line in each of these
IRREPS = ['6', '51', '42', '411', '33', '321', '3111', '222', '2211', '21111', '111111']
GAMMA0_2 = [IRREPS.index(x) for x in ('6', '42', '222')]


def level1_dims(k, j, stored):
    """The level 1 dims of the generator, checked against the stored row 2.S.1.k.j.a (and 2.P.1.k.j.a)."""
    e = sf.smf_dims_degree_2_level_1(j, k, 0)
    for r in stored:
        for c in DIM_COLS:
            if c in e and r.get(c) is not None:
                assert int(e[c]) == r[c], "%s: %s stored %s, generator %s" % (r['label'], c, r[c], e[c])
    return e


def gamma0_2_invariants(k, j):
    """{type: dim of the Gamma_0(2)-invariants of that part of M_{k,j}(Gamma[2])}."""
    L = sf.All_List_Mult_Irrep_VV(k, j)
    return {t: int(sum(L[i][0][x] for x in GAMMA0_2)) for i, t in enumerate(TYPES)}


def plan_S(rows, level1_rows, summary):
    """Returns {part: {label: {col: value}}} for parts S, S_k3, S_j0."""
    out = {p: {} for p in ('S', 'S_k3', 'S_j0')}
    checks = Counter()
    f1 = ConstantFunction(1)
    by_weight = defaultdict(list)
    for r in level1_rows:
        by_weight[tuple(r['weight'])].append(r)
    level1_checked = set()
    for r in sorted(rows, key=lambda r: (r['weight'], r['level'])):
        k, j = r['weight']
        p = r['level']
        lab = r['label']
        if (k, j) not in level1_checked:
            level1_dims(k, j, by_weight[(k, j)])
            level1_checked.add((k, j))
        e = smf_gamma0p_space(k, j, p)
        # the stored cusp_dim is Wakatsuki's value, or already the corrected one
        wak = cusp_form_gamma_0_p_chi_dim(k, j, p, f1)
        assert r['cusp_dim'] in (wak, e['cusp_dim']), (lab, r['cusp_dim'], wak, e['cusp_dim'])
        checks['stored cusp_dim = Wakatsuki' if r['cusp_dim'] == wak else 'stored cusp_dim = corrected'] += 1
        if p == 2:
            inv = gamma0_2_invariants(k, j)
            assert e['cusp_dim'] == inv['cusp'], (lab, e['cusp_dim'], inv)
            checks['p = 2: cusp_dim = Gamma_0(2)-invariants of S(Gamma[2])'] += 1
            if 'total_dim' in e:
                assert (e['total_dim'], e['eis_F_dim'], e['eis_Q_dim']) == (inv['total'], inv['eis_F'], inv['eis_Q']), (lab, e, inv)
                checks['p = 2: total, eis_F, eis_Q = Gamma_0(2)-invariants'] += 1
            # the level 1 part fits in each type
            for t in ('cusp_G', 'cusp_P', 'eis_F', 'eis_Q'):
                if 'old_%s_dim' % t in e:
                    assert e['old_%s_dim' % t] <= inv[t], (lab, t, e, inv)
        diff = {c: e[c] for c in DIM_COLS if c in e and e[c] != r.get(c)}
        if k < 5 and r.get('total_dim') is None:
            # the Eisenstein and total dims of k = 3, 4 are fill_s_k34_eis's
            diff = {c: v for c, v in diff.items() if c not in EIS_TOTAL_COLS}
        if not diff:
            continue
        unexpected = set(diff) - set(DIM_COLS)
        assert not unexpected
        if 'cusp_dim' in diff:
            assert (k, j) == (3, 0) and diff['cusp_dim'] == r['cusp_dim'] + 1, (lab, diff, r)
            out['S_k3'][lab] = {'cusp_dim': diff.pop('cusp_dim')}
        if 'total_dim' in diff:
            assert j == 0 and k % 2 == 0 and r.get('total_dim') is not None and diff['total_dim'] == r['total_dim'] + 3, (lab, diff, r)
            out['S_j0'][lab] = {c: diff.pop(c) for c in EIS_TOTAL_COLS if c in diff}
        if diff:
            out['S'][lab] = diff
    summary['S checks'] = dict(checks)
    return out


def plan_P(rows, level1_rows, g_spaces, summary):
    by_weight = defaultdict(list)
    for r in level1_rows:
        by_weight[tuple(r['weight'])].append(r)
    out, checks = {}, Counter()
    for r in sorted(rows, key=lambda r: (r['weight'][1], r['weight'][0])):
        k, j = r['weight']
        lab = r['label']
        l1 = level1_dims(k, j, by_weight[(k, j)])
        e = sf.smf_dims_degree_2_level_2(k, j)
        diff = {c: int(e[c]) for c in DIM_COLS if int(e[c]) != r.get(c)}
        validating = j == 0 or lab in g_spaces
        nontrivial = any(l1.get(c) for c in ('cusp_G_dim', 'cusp_P_dim', 'eis_F_dim', 'eis_Q_dim'))
        if validating:
            assert not diff, "%s (j = 0 or G forms loaded) is not reproduced: %s" % (lab, {c: (r.get(c), v) for c, v in diff.items()})
            checks['reproduced exactly (j = 0 or G forms loaded)'] += 1
            checks['  of which with a level 1 part'] += nontrivial
        elif not diff:
            checks['reproduced exactly (j > 0, no G forms)'] += 1
            checks['  of which with a level 1 part '] += nontrivial
        else:
            assert set(diff) <= {c for c in DIM_COLS if c.startswith(('new_', 'old_'))}, (lab, diff)
            out[lab] = {c: int(e[c]) for c in DIM_COLS if c.startswith(('new_', 'old_'))}
    summary['P checks'] = dict(checks)
    return out


def write_file(fname, table, rows):
    """rows: {label: {col: value}}; columns not given are \\N (left as they are)."""
    cols = [c for c in DIM_COLS if any(c in v for v in rows.values())]
    types = [table.col_type[c] for c in ['label'] + cols]
    with open(fname, 'w') as F:
        F.write("|".join(['label'] + cols) + "\n" + "|".join(types) + "\n\n")
        for lab in sorted(rows):
            F.write("|".join([lab] + [pg(rows[lab].get(c)) for c in cols]) + "\n")
    print("wrote %s (%d rows, columns %s)" % (fname, len(rows), ", ".join(cols)))


def report(name, plan, stored):
    """Per column: rows changed, sum before (NULL as 0, and how many NULL), sum after."""
    print("\n== %s: %d rows" % (name, len(plan)))
    per = {}
    for c in DIM_COLS:
        labs = [l for l, v in plan.items() if c in v]
        if not labs:
            continue
        before = [stored[l].get(c) for l in labs]
        after = [plan[l][c] for l in labs]
        changed = sum(1 for b, a in zip(before, after) if b != a)
        per[c] = {'rows': len(labs), 'changed': changed, 'before_sum': sum(b or 0 for b in before),
                  'before_null': sum(b is None for b in before), 'after_sum': sum(after)}
        print("  %-16s rows %5d changed %5d  before %12d (%d NULL)  after %12d" % (
            c, len(labs), changed, per[c]['before_sum'], per[c]['before_null'], per[c]['after_sum']))
    ex = sorted(plan, key=lambda l: -max([abs((plan[l].get(c) or 0) - (stored[l].get(c) or 0)) for c in plan[l]] + [0]))[:4]
    for l in ex:
        print("  e.g. %s: %s" % (l, ", ".join("%s %s -> %s" % (c, stored[l].get(c), v) for c, v in plan[l].items() if stored[l].get(c) != v)))
    return per


def main(datafile='fix_s_p_new_dims', apply=False, parts=('S', 'P')):
    t = db.smf_newspaces
    host = db.conn.info.host
    print("connected to", host)
    if apply:
        assert host == 'grace', "--apply needs the production host grace, not %s" % host
    proj = ['label', 'family', 'level', 'weight'] + DIM_COLS
    S = list(t.search({'degree': 2, 'family': 'S', 'level': {'$gt': 1}}, proj))
    P = list(t.search({'degree': 2, 'family': 'P', 'level': 2}, proj))
    L1 = list(t.search({'degree': 2, 'level': 1, 'family': {'$in': ['S', 'P']}}, proj))
    g_spaces = set(db.smf_newforms.distinct('space_label', {'degree': 2, 'family': 'P', 'level': 2, 'aut_rep_type': 'G'}))
    stored = {r['label']: r for r in S + P}
    print("rows: S %d, P level 2 %d, level 1 %d; P level 2 spaces with G forms: %d" % (len(S), len(P), len(L1), len(g_spaces)))
    summary = {}
    plans = plan_S(S, L1, summary)
    plans['P'] = plan_P(P, L1, g_spaces, summary)
    for k, v in summary.items():
        print(k, json.dumps(v, indent=1))
    for p in PARTS:
        summary[p] = report(p, plans[p], stored)
        write_file('%s_%s.txt' % (datafile, p), t, plans[p])
    summary['labels'] = {p: sorted(plans[p]) for p in PARTS}
    with open(datafile + '_summary.json', 'w') as F:
        json.dump(summary, F, indent=1)
    if not apply:
        print("\ndry run; pass --apply [--parts %s] to write" % ",".join(parts))
        return
    if 'S' in parts and 'S_k3' not in parts and plans['S_k3']:
        raise ValueError("S sets new_cusp_dim of weight (3, 0) from the corrected cusp_dim: apply S_k3 with it")
    if 'S_k3' in parts and 'S' not in parts and plans['S']:
        raise ValueError("S_k3 corrects cusp_dim of weight (3, 0), whose new/old dims are in S: apply S with it")
    for p in parts:
        if plans[p]:
            t.update_from_file('%s_%s.txt' % (datafile, p), label_col='label', restat=False)
    # read back
    bad = []
    for p in parts:
        labs = sorted(plans[p])
        cols = sorted({c for v in plans[p].values() for c in v})
        now = {r['label']: r for r in t.search({'label': {'$in': labs}}, ['label'] + cols)} if labs else {}
        assert len(now) == len(labs), (p, len(now), len(labs))
        for l in labs:
            for c, v in plans[p][l].items():
                if now[l].get(c) != v:
                    bad.append((p, l, c, now[l].get(c), v))
        print("read back %s: %d rows, %d mismatches" % (p, len(labs), sum(1 for b in bad if b[0] == p)))
    assert not bad, bad[:10]
    t.stats.refresh_stats(total=False)
    print("stats refreshed")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument('--datafile', default='fix_s_p_new_dims', help='prefix of the output files')
    parser.add_argument('--apply', action='store_true', help='write to the database (host grace only)')
    parser.add_argument('--parts', default='S,P', help='with --apply: which files to load, of %s' % ",".join(PARTS))
    a = parser.parse_args()
    parts = [x for x in a.parts.split(',') if x]
    assert set(parts) <= set(PARTS), parts
    main(a.datafile, a.apply, parts)
