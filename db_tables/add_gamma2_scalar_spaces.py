"""
Add the rows of smf_newspaces for the scalar-valued spaces 2.P.2.k.0.a (Gamma[2], family P,
level 2, weight (k, 0)) that are not stored yet, so that add_gamma2_forms.py can fill them.

The stored rows stop at k = 20.  A new row copies the columns that do not depend on the
weight from the stored row 2.P.2.20.0.a (character, level flags, ...) and sets:
- label, weight, Nk2 = N (2k + j - 3)^2 and hecke_orbit_code (common_populate.make_orbit_code);
- the dimension columns from sage_functions.smf_dims_degree_2_level_2(k, 0): the scalar-valued
  formulas (All_List_Mult_Irrep_SV), with old = 45 G + 15 P + 15 F + 45 Q copies of the level 1
  eigensystems (Dimension_formulas/old_dims.py) and new = total - old;
- num_forms and traces NULL (add_gamma2_forms sets them when it fills the space).

Checks, all before anything is written:
- the same construction reproduces every column of every stored row 2.P.2.k.0.a
  (3 <= k <= 20), apart from num_forms and traces (dims_proved stays NULL, as in these rows);
- total_dim = dim M_k(Gamma[2]) from Igusa's ring of theta constants: C(n+4, 4) - C(n, 4) for
  k = 2n, and dim M_{k-5} for k odd;
- k even: total_dim - cusp_dim = 15 + 15 dim S_k(Gamma_0(4)) (the 15 + 15 boundary components),
  k odd: no Eisenstein part;
- the old part is old_dims() of the stored level 1 rows 2.S.1.k.0.a / 2.P.1.k.0.a;
- the S_6 decomposition of the Saito-Kurokawa part is Conjecture 7.6 of
  Bergstrom-Faber-van der Geer (arXiv:0803.0917), from the classical newforms of weight 2k - 2
  and levels 1, 2 (by Atkin-Lehner sign) and 4 (fix_level2_scalar_dims.sk_conjecture);
- with --data DIR (the CovariantsBinarySextics Hecke data DIR/0_k.json of add_gamma2_forms):
  for every S_6 irreducible s[lam] other than s[6] in the file, the multiplicity m of s[lam]
  it lists is the multiplicity of s[lam] in the cusp forms given by the formulas.  The stored
  weights with a file check that this comparison is the right one.

Output: PREFIX_newspaces.json (the rows to insert) and PREFIX_summary.json.

Usage (from the lmfdb root; read-only on grace: ro_run.py):
    sage -python -m smf_lmfdb.db_tables.add_gamma2_scalar_spaces 21-25 [--data DIR] [--datafile PREFIX]   # dry run
    sage -python -m smf_lmfdb.db_tables.add_gamma2_scalar_spaces 21-25 [--data DIR] [--datafile PREFIX] --apply
--apply requires the host grace, re-runs every check, inserts the rows (insert_many, restat=False),
refreshes the statistics and reads every column back.  Undo: delete the inserted labels.
"""
import argparse
import json
import os

from lmfdb import db
import smf_lmfdb.db_tables.sage_functions as sf
from smf_lmfdb.db_tables.common_populate import make_orbit_code
from smf_lmfdb.db_tables.fix_level2_scalar_dims import (IRREPS, igusa, classical_S_Gamma0_4, sk_conjecture)
from smf_lmfdb.db_tables.fix_sk_invalid_lifts import jsonable
from smf_lmfdb.Dimension_formulas.old_dims import old_dims, GAMMA2_MULT

TYPES = ['total', 'cusp', 'eis', 'eis_F', 'eis_Q', 'cusp_P', 'cusp_Y', 'cusp_G']
DIM_COLS = [p + t + '_dim' for t in TYPES for p in ('', 'new_', 'old_')]
TEMPLATE = '2.P.2.20.0.a'
# set by add_gamma2_forms when it fills the space
LATER = ('num_forms', 'traces')
LEVEL1_COLS = ['cusp_G_dim', 'cusp_P_dim', 'cusp_Y_dim', 'eis_F_dim', 'eis_Q_dim']


def parse_weights(s):
    out = []
    for part in s.split(','):
        a, _, b = part.partition('-')
        out += list(range(int(a), int(b or a) + 1))
    return out


def label(k):
    return '2.P.2.%d.0.a' % k


def build(k, template, cols):
    """The smf_newspaces row of 2.P.2.k.0.a."""
    e = {c: template.get(c) for c in cols}
    dims = sf.smf_dims_degree_2_level_2(k, 0)
    e.update({c: int(dims[c]) for c in DIM_COLS})
    e['label'] = label(k)
    e['weight'] = [k, 0]
    e['Nk2'] = 2 * (2*k - 3)**2
    e['hecke_orbit_code'] = make_orbit_code(2, 'P', 2, k, 0, 1, 1)
    for c in LATER:
        e[c] = None
    return e


def checks(k, e, level1):
    """The independent checks of the dimensions of e; returns their names."""
    assert e['total_dim'] == igusa(k), "%s: total_dim %d, Igusa %d" % (e['label'], e['total_dim'], igusa(k))
    if k % 2:
        assert e['eis_dim'] == 0 and e['total_dim'] == e['cusp_dim'], e['label']
    else:
        want = 15 + 15 * classical_S_Gamma0_4(k)
        assert e['total_dim'] - e['cusp_dim'] == want, "%s: %d Eisenstein dimensions, 15 + 15 dim S_k(Gamma_0(4)) = %d" % (
            e['label'], e['total_dim'] - e['cusp_dim'], want)
    l1 = {}
    for c in LEVEL1_COLS:
        vals = {r[c] for r in level1 if r.get(c) is not None}
        assert len(vals) <= 1, "level 1 rows of weight %d disagree on %s: %s" % (k, c, vals)
        l1[c] = vals.pop() if vals else 0
    old = old_dims(l1, GAMMA2_MULT)
    bad = {c: (e[c], v) for c, v in old.items() if e[c] != v}
    assert not bad, "%s: old part (row, from the stored level 1 rows) %s" % (e['label'], bad)
    L = sf.All_List_Mult_Irrep_SV(k)
    assert list(L[5][0]) == sk_conjecture(k), "%s: SK multiplicities %s, Conjecture 7.6 %s" % (e['label'], L[5][0], sk_conjecture(k))
    return ['Igusa', 'Eisenstein', 'old part (level 1 rows %s)' % sorted(r['label'] for r in level1), 'SK Conjecture 7.6']


def cbs_check(k, datadir):
    """Compare the multiplicities m of the s[lam] in DIR/0_k.json with the cusp form multiplicities
    of the formulas; None if there is no file."""
    fname = os.path.join(datadir, '0_%d.json' % k)
    if not os.path.exists(fname):
        return None
    d = json.load(open(fname))
    assert (d['j'], d['k']) == (0, k), fname
    cusp = sf.All_List_Mult_Irrep_SV(k)[1][0]
    out = {}
    for lam, piece in d['pieces'].items():
        i = IRREPS.index(lam.replace(',', ''))
        assert i != 0, "%s: s[6] in the file" % fname
        out[lam] = (int(piece['m']), int(cusp[i]))
    bad = {lam: v for lam, v in out.items() if v[0] != v[1]}
    assert not bad, "%s: multiplicities (file, formulas) differ: %s" % (fname, bad)
    return len(out)


def main(weights, datadir=None, datafile=None, apply=False):
    cols = [c for c in db.smf_newspaces.search_cols if c != 'id']
    # weight 2 has its own (conjectural) formula and dims_proved True; it is not built here
    stored = {r['label']: r for r in db.smf_newspaces.search({'level': 2, 'family': 'P', 'char_orbit_index': 1}, cols)
              if r['weight'][1] == 0 and r['weight'][0] >= 3}
    template = stored[TEMPLATE]
    level1 = {}
    for r in db.smf_newspaces.search({'level': 1, 'family': {'$in': ['S', 'P']}}, ['label', 'weight'] + LEVEL1_COLS):
        if r['weight'][1] == 0:
            level1.setdefault(r['weight'][0], []).append(r)
    summary = {'validated': {}, 'new': {}}

    # the construction against every stored row
    for lab, s in sorted(stored.items(), key=lambda x: x[1]['weight']):
        k = s['weight'][0]
        e = build(k, template, cols)
        diff = {c: (s.get(c), e[c]) for c in cols if c not in LATER and jsonable(s.get(c)) != jsonable(e[c])}
        assert not diff, "%s: the construction differs from the stored row (stored, built): %s" % (lab, diff)
        done = checks(k, e, level1.get(k, []))
        n = cbs_check(k, datadir) if datadir else None
        summary['validated'][lab] = {'checks': done, 'cbs irreps compared': n}
    print("%d stored rows reproduced (all columns but %s), each passing the checks; CovariantsBinarySextics multiplicities compared for %s"
          % (len(summary['validated']), "/".join(LATER),
             sorted(l for l, v in summary['validated'].items() if v['cbs irreps compared'])))

    rows = []
    for k in weights:
        lab = label(k)
        if lab in stored:
            print("%s: stored, left alone" % lab)
            continue
        assert k > 20, "%s: only weights above the stored ones are built here" % lab
        e = build(k, template, cols)
        done = checks(k, e, level1.get(k, []))
        n = cbs_check(k, datadir) if datadir else None
        rows.append(e)
        summary['new'][lab] = {'checks': done, 'cbs irreps compared': n, 'dims': {c: e[c] for c in DIM_COLS}}
        print("%s: total %d (cusp %d: G %d, P %d, Y %d; Eisenstein %d: F %d, Q %d); new cusp %d (G %d, P %d); "
              "CovariantsBinarySextics irreps compared: %s"
              % (lab, e['total_dim'], e['cusp_dim'], e['cusp_G_dim'], e['cusp_P_dim'], e['cusp_Y_dim'], e['eis_dim'],
                 e['eis_F_dim'], e['eis_Q_dim'], e['new_cusp_dim'], e['new_cusp_G_dim'], e['new_cusp_P_dim'], n))

    base = datafile or 'smf_gamma2_scalar_spaces'
    with open(base + '_newspaces.json', 'w') as F:
        json.dump(jsonable(rows), F)
    with open(base + '_summary.json', 'w') as F:
        json.dump(jsonable(summary), F, indent=1)
    print("%d rows to insert; wrote %s_{newspaces,summary}.json" % (len(rows), base))
    if not apply:
        print("dry run; pass --apply to write")
        return
    assert db.conn.info.host == 'grace', "--apply needs the production host grace, not %s" % db.conn.info.host
    if rows:
        db.smf_newspaces.insert_many(jsonable(rows), restat=False)
        db.smf_newspaces.stats.refresh_stats(total=False)
    got = {r['label']: r for r in db.smf_newspaces.search({'label': {'$in': [e['label'] for e in rows]}}, cols)}
    bad = [e['label'] for e in rows if e['label'] not in got or
           any(jsonable(got[e['label']].get(c)) != jsonable(e[c]) for c in cols)]
    assert len(got) == len(rows) and not bad, ("read back", len(got), len(rows), bad)
    print("inserted %d rows, read back every column; stats refreshed" % len(rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument('weights', help="the weights k, e.g. 21-25 or 22,24")
    parser.add_argument('--data', help="CovariantsBinarySextics Hecke data DIR/0_k.json (add_gamma2_forms --data)")
    parser.add_argument('--datafile', help="prefix for the output files (default: ./smf_gamma2_scalar_spaces)")
    parser.add_argument('--apply', action='store_true', help="write to the database")
    a = parser.parse_args()
    main(parse_weights(a.weights), a.data, a.datafile, a.apply)
