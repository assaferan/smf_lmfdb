"""
Add the spaces of Siegel modular forms of degree 2, level 1 and scalar weight (k, 0), k > 20,
with their lifts: the rows 2.{K,P,S}.1.k.0.a of smf_newspaces (level 1 is stored identically
in the three families), and the smf_newforms and smf_hecke_nf rows of
  F  the Siegel Eisenstein series E_k (k even, k >= 4),
  Q  the Klingen-Eisenstein series of the Galois orbits h of S_k(SL_2(Z)),
  P  the Saito-Kurokawa lifts of the Galois orbits f of S_{2k-2}(SL_2(Z)) (k even).
The forms of general type (G) are not made here: add_level1_cbs.py adds them afterwards from
the CovariantsBinarySextics decomposition of M_k(Sp(4, Z)) (it matches the F, Q, P rows made
here, numbers the G rows after them, and sets num_forms, traces and cusp_G_lambda_p* of the
spaces).

The rows are those of the stored weights k <= 20, made by the code that made (or later fixed)
them, reproduced column by column (--validate checks it):
  smf_newspaces  the dimensions of dim_splitting_smf_degree_2_level_1 (all new, old 0); the
                 traces of each type at p < 200 and p^2, p <= 13 (eis_F, eis_Q, cusp_P, cusp_Y:
                 the functions of smf_newspaces_populate.smf_level1_space), cusp_G_* NULL;
                 num_forms and traces (the trace form, add_search_columns) where the space has
                 no G forms, else NULL until add_level1_cbs; analytic_conductor,
                 level_is_powerful, level_is_prime_square (add_search_columns); dims_proved
                 true (the dimensions are Igusa's: proved; the stored rows k <= 20 have NULL).
  smf_newforms   F: Hecke_Eigenvalues_Siegel_Eisenstein_all_forms; Q: Gamma2_lifts.klingen_eisenstein
                 (= KE_all_forms); P: Gamma2_lifts.saito_kurokawa (= SK_all_forms); the columns of
                 smf_newforms_populate.entry_add_columns (traces of F by
                 Get_All_Dirichlet_Coeffs_Up_To), multiplicity 1, analytic_conductor and the level
                 flags; sato_tate_group NULL (add_sato_tate writes it for G and Y only).
  smf_hecke_nf   orbits of dimension 1: add_missing_hecke_nf.from_traces (lambda_p, p <= 97, a_n,
                 n <= 98, from the traces); dimension 2..20: the ring of the classical form (Q:
                 Gamma2_lifts.klingen_eisenstein = KE_all_evs, P: SK_all_evs, a power basis given as
                 the identity, as add_missing_hecke_nf.identity_basis); none above dimension 20.
Labels are those of the stored level-1 rows (7 parts, 2.K.1.k.0.a.x): the orbits of a space
numbered by type, F, Q, P, Y, G, then by (dim, trace_lambda_p); hecke_orbit_code without type
bits (add_level2_lifts.make_orbit_code).  For odd k < 35 every space is 0.

Checks before writing anything: the dimensions of the F, Q, P rows add up to new_eis_F_dim,
new_eis_Q_dim, new_cusp_P_dim of their space and their traces of lambda_p (p < 200) and
lambda_p^2 (p <= 13) to its eis_F_*, eis_Q_*, cusp_P_* columns; no label or hecke_orbit_code
is stored yet (k <= 20 is refused: those are stored).

    sage -python -m smf_lmfdb.db_tables.add_level1_scalar 21-34 [--datafile PREFIX] [--cbs DATADIR]   # dry run
    sage -python -m smf_lmfdb.db_tables.add_level1_scalar 21-34 [--datafile PREFIX] --apply
    sage -python -m smf_lmfdb.db_tables.add_level1_scalar 4-20 --validate [--cbs DATADIR]          # reads only

Output: PREFIX_newspaces.json, PREFIX_newforms.json, PREFIX_hecke_nf.json (the rows to insert)
and PREFIX_summary.json.  --cbs DATADIR: compare the dimensions with the CovariantsBinarySextics
decompositions DATADIR/k_0/dec_k_0.json (the dimension of M_k and the Hecke fields of its
eigenforms) where they exist.
--apply inserts the rows (insert_many, restat=False) and refreshes the statistics; undo by
deleting the labels.  Then run add_level1_cbs.py on the CovariantsBinarySextics data (the G
forms), fill_trace_tables.py and add_hecke_cc.py.

--validate (weights already stored): builds the rows of the stored weights, completes the spaces
with G forms by add_level1_cbs.space_plan on these in-memory rows (DATADIR/k_0 from --cbs, e.g.
k = 20), and compares every column of every row of smf_newspaces, smf_newforms and
smf_hecke_nf with the stored one (all three families; id is not compared).
"""
import argparse
import json
import os
from collections import Counter, defaultdict

from sage.all import ZZ, prime_range, prod

from lmfdb import db
from smf_lmfdb.db_tables.common_populate import (
    MAX_P, MAX_RING_DEGREE, common_entry_values, entry_add_common_columns, make_space_label, base_26)
from smf_lmfdb.db_tables.sage_functions import (
    smf_dims_degree_2_level_1, Hecke_Eigenvalues_Traces_Siegel_Eisenstein, Hecke_Eigenvalue_Traces_Klingen_Eisenstein,
    Hecke_Eigenvalue_Traces_Saito_Kurokawa, Hecke_Eigenvalue_Traces_Yoshida, Hecke_Eigenforms_Siegel_Eisenstein,
    Get_All_Dirichlet_Coeffs_Up_To)
from smf_lmfdb.db_tables.add_level2_lifts import make_orbit_code, nulls, sort_key
from smf_lmfdb.db_tables.add_missing_hecke_nf import from_traces, identity_basis
from smf_lmfdb.db_tables.add_search_columns import analytic_conductor, level_flags
from smf_lmfdb.db_tables.fix_sk_invalid_lifts import jsonable
from smf_lmfdb.Hecke_Eigenvalues.Gamma2_lifts import classical, klingen_eisenstein, saito_kurokawa
from smf_lmfdb.Hecke_Eigenvalues.paramodular.Hecke_Eigenvalues_Saito_Kurokawa import SK_query

FAMILIES = 'KPS'
TYPE_ORDER = 'FQPYG'
HECKE_TYPES = ['p', 'p_square', 'p_square_0', 'p_square_1', 'p_square_2']
DIM_PREFIXES = ['total', 'eis', 'cusp', 'eis_F', 'eis_Q', 'cusp_P', 'cusp_Y', 'cusp_G']
SUB_FUNCS = {'eis_F': Hecke_Eigenvalues_Traces_Siegel_Eisenstein,
             'eis_Q': Hecke_Eigenvalue_Traces_Klingen_Eisenstein,
             'cusp_P': Hecke_Eigenvalue_Traces_Saito_Kurokawa,
             'cusp_Y': Hecke_Eigenvalue_Traces_Yoshida}
TYPE_SUB = {'F': 'eis_F', 'Q': 'eis_Q', 'P': 'cusp_P'}
PRIMES = prime_range(MAX_P + 1)                     # p < 200: the space trace columns lambda_p
SQUARES = [p for p in PRIMES if p * p < MAX_P + 1]  # p <= 13: lambda_p_square*


def space_label(k, family):
    return '2.%s.1.%d.0.a' % (family, k)


# ---------- the newforms ----------

def lift_orbits(k):
    """[(type, smf_newforms fields, smf_hecke_nf fields of the classical ring or None)] of weight (k, 0)."""
    out = [('F', fields, None) for fields in Hecke_Eigenforms_Siegel_Eisenstein(k, 0, 0)]
    if k >= 4:
        for h in classical(1, k):
            row, ev = klingen_eisenstein(k, 0, h)
            out.append(('Q', row, ev))
    for f in db.mf_newforms.search(SK_query(k, 1), ['label']):
        row, ev = saito_kurokawa(k, {'label': f['label']})
        out.append(('P', row, ev))
    for typ, row, _ in out:
        assert row['aut_rep_type'] == typ
    return out


def newform_row(k, family, fields, X, cols, j=0):
    """A complete smf_newforms row of level 1, as smf_newforms_populate.entry_add_columns and the
    later scripts (add_search_columns, multiplicity) make it."""
    e = common_entry_values(k, j, 1, family)
    e.update(fields)
    e = entry_add_common_columns(e, {'id': None})
    e['space_label'] = make_space_label(e)
    e['hecke_orbit'] = X
    e['label'] = e['space_label'] + '.' + base_26(X)
    e['hecke_orbit_code'] = make_orbit_code(2, family, 1, k, j, 1, X)
    e['trace_hash'] = e['analytic_rank'] = e['qexp_display'] = None
    e['analytic_rank_proved'] = False
    e['embedded_related_objects'] = []
    if not e.get('atkin_lehner_eigenvals'):
        e['atkin_lehner_eigenvals'], e['atkin_lehner_string'] = [], ''
    e['fricke_eigenval'] = 1
    e['trace_display'] = e['trace_lambda_p'][:4]
    if 'traces' not in e:
        max_p = min(MAX_P, PRIMES[len(e['trace_lambda_p']) - 1])
        e['traces'] = Get_All_Dirichlet_Coeffs_Up_To(max_p + 1, e['trace_lambda_p'], e['trace_lambda_p_square'], e['weight'], 1, {})
    e['multiplicity'] = 1
    e['sato_tate_group'] = None
    e['analytic_conductor'] = analytic_conductor(family, 1, k, j)
    e['level_is_powerful'], e['level_is_prime_square'] = level_flags(1)
    fa = e.get('hecke_ring_index_factorization')
    e['hecke_ring_index'] = None if fa in (None, 'NULL') else int(prod([ZZ(p)**int(m) for p, m in fa], ZZ(1)))
    return {c: nulls(e.get(c)) for c in cols}


def hecke_nf_row(row, ev, cols):
    """The smf_hecke_nf row of the newform row (None above dimension MAX_RING_DEGREE)."""
    if row['dim'] > MAX_RING_DEGREE:
        return None
    if row['dim'] == 1:
        e = from_traces(row)
    else:
        assert ev is not None, "%s: no ring of the classical form" % row['label']
        e = dict(ev)
        if e.get('hecke_ring_power_basis'):
            e = identity_basis(e)
    for c in ['level', 'weight', 'degree', 'family', 'char_orbit_index', 'label', 'hecke_orbit_code']:
        e[c] = row[c]
    return {c: e.get(c) if c == 'an' else nulls(e.get(c)) for c in cols}


def number(orbits):
    """The orbits in the order of the labels: F, Q, P, Y, G, then (dim, trace_lambda_p)."""
    key = lambda o: [TYPE_ORDER.index(o[0])] + sort_key(o[1]['dim'], o[1]['trace_lambda_p'])
    orbits = sorted(orbits, key=key)
    keys = [key(o) for o in orbits]
    assert all(a != b for a, b in zip(keys, keys[1:])), "two orbits with the same type, dimension and traces"
    return orbits


# ---------- the space ----------

def type_traces(k):
    """The trace columns eis_F_lambda_*, eis_Q_*, cusp_P_*, cusp_Y_* (smf_level1_space)."""
    out = {}
    for sub, func in SUB_FUNCS.items():
        vals = func(k, 0, 0)
        for ht in HECKE_TYPES:
            ps = PRIMES if ht == 'p' else SQUARES
            out[sub + '_lambda_' + ht] = [vals['lambda_' + ht][p] for p in ps]
    return out


def trace_form(rows):
    """Sum over the rows of multiplicity * traces, n up to the shortest (add_search_columns)."""
    if not rows or any(not r.get('traces') for r in rows):
        return None
    out = []
    for n in range(min(len(r['traces']) for r in rows)):
        xs = [r['traces'][n] for r in rows]
        if any(x is None for x in xs):
            break
        out.append(int(sum((r.get('multiplicity') or 1) * x for r, x in zip(rows, xs))))
    return out or None


def space_row(k, family, dims, traces, forms, cols):
    e = dict(dims)
    e.update(common_entry_values(k, 0, 1, family))
    e.update(traces)
    for p in DIM_PREFIXES:
        e['new_%s_dim' % p] = e['%s_dim' % p]
        e['old_%s_dim' % p] = 0
    e = entry_add_common_columns(e, {'id': None})
    e['label'] = make_space_label(e)
    e['hecke_orbit_code'] = make_orbit_code(2, family, 1, k, 0, 1, 1)
    complete = e['cusp_G_dim'] == 0        # else add_level1_cbs adds the G forms, num_forms and traces
    e['num_forms'] = len(forms) if complete else None
    e['traces'] = trace_form(forms) if complete else None
    e['dims_proved'] = True
    e['analytic_conductor'] = analytic_conductor(family, 1, k, 0)
    e['level_is_powerful'], e['level_is_prime_square'] = level_flags(1)
    return {c: nulls(e.get(c)) for c in cols}


def weight_rows(k, cols):
    """{'newspaces': [...], 'newforms': [...], 'hecke_nf': [...]} of weight (k, 0), with checks."""
    dims = {'%s_dim' % p: int(smf_dims_degree_2_level_1(0, k, 0)['%s_dim' % p]) for p in DIM_PREFIXES}
    assert dims['total_dim'] == dims['eis_dim'] + dims['cusp_dim'] == sum(dims['%s_dim' % p] for p in DIM_PREFIXES[3:]), (k, dims)
    traces = type_traces(k)
    orbits = number(lift_orbits(k))
    # the lifts against the dimensions and the trace columns of their type
    for typ, sub in TYPE_SUB.items():
        mine = [o for o in orbits if o[0] == typ]
        assert sum(o[1]['dim'] for o in mine) == dims[sub + '_dim'], (k, typ, [o[1]['dim'] for o in mine], dims[sub + '_dim'])
        for ht in HECKE_TYPES:
            n = len(traces[sub + '_lambda_' + ht])
            got = [sum(o[1]['trace_lambda_' + ht][i] for o in mine) for i in range(n)]
            assert got == traces[sub + '_lambda_' + ht], (k, typ, ht)
    assert dims['cusp_Y_dim'] == 0 and not any(traces['cusp_Y_lambda_' + ht][i] for ht in HECKE_TYPES for i in range(len(traces['cusp_Y_lambda_' + ht])))
    out = {'newspaces': [], 'newforms': [], 'hecke_nf': []}
    for family in FAMILIES:
        rows = []
        for X, (typ, fields, ev) in enumerate(orbits, 1):
            row = newform_row(k, family, fields, X, cols['newforms'])
            rows.append(row)
            h = hecke_nf_row(row, ev, cols['hecke_nf'])
            if h is not None:
                out['hecke_nf'].append(h)
        out['newforms'] += rows
        out['newspaces'].append(space_row(k, family, dims, traces, rows, cols['newspaces']))
    return out


def columns():
    return {t: [c for c in db['smf_' + t].search_cols if c != 'id'] for t in ('newspaces', 'newforms', 'hecke_nf')}


# ---------- the CovariantsBinarySextics decompositions ----------

def cbs_dims(datadir, k):
    """(dim M_k, sorted degrees of its eigenforms) from DATADIR/k_0/dec_k_0.json, or None."""
    fname = os.path.join(datadir, '%d_0' % k, 'dec_%d_0.json' % k)
    if not os.path.exists(fname):
        return None
    d = json.load(open(fname))
    return d['dim'], sorted(len(f) - 1 for f in d['fields'])


# ---------- --validate ----------

def differing(a, b, cols):
    return [c for c in cols if jsonable(a.get(c)) != jsonable(b.get(c))]


def with_g_forms(k, built, datadir, cols):
    """The rows of weight (k, 0) completed with the G forms by add_level1_cbs.space_plan."""
    from smf_lmfdb.db_tables.add_level1_cbs import space_plan
    spaces = {r['family']: r for r in built['newspaces']}
    stored = {f: [r for r in built['newforms'] if r['family'] == f] for f in FAMILIES}
    rows, evs, upd, info = space_plan(datadir, k, 0, cols['newforms'], cols['hecke_nf'], spaces=spaces, stored=stored)
    print("   add_level1_cbs on the built rows:", info, flush=True)
    out = {'newforms': built['newforms'] + rows, 'hecke_nf': built['hecke_nf'] + evs, 'newspaces': []}
    for s in built['newspaces']:
        out['newspaces'].append(dict(s, **upd[s['label']]))
    return out, info


def validate(weights, datadir, cols):
    """Compare every column of the built rows with the stored rows of the weights (k, 0)."""
    diff = {t: Counter() for t in cols}
    examples = {}
    count = Counter()
    for k in weights:
        built = weight_rows(k, cols)
        if any(s['cusp_G_dim'] for s in built['newspaces']):
            assert datadir and os.path.isdir(os.path.join(datadir, '%d_0' % k)), "%d: G forms, and no --cbs DATADIR/%d_0" % (k, k)
            built, _ = with_g_forms(k, built, datadir, cols)
        labels = [space_label(k, f) for f in FAMILIES]
        stored = {'newspaces': {r['label']: r for r in db.smf_newspaces.search({'label': {'$in': labels}}, cols['newspaces'])},
                  'newforms': {r['label']: r for r in db.smf_newforms.search({'space_label': {'$in': labels}}, cols['newforms'])}}
        codes = [r['hecke_orbit_code'] for r in stored['newforms'].values()]
        stored['hecke_nf'] = {r['label']: r for r in db.smf_hecke_nf.search({'hecke_orbit_code': {'$in': codes}}, cols['hecke_nf'])}
        line = []
        for t in cols:
            mine = {r['label']: r for r in built[t]}
            assert len(mine) == len(built[t]), (k, t, 'repeated labels')
            only_mine, only_stored = sorted(set(mine) - set(stored[t])), sorted(set(stored[t]) - set(mine))
            if only_mine or only_stored:
                diff[t]['(rows: built only %s, stored only %s)' % (only_mine, only_stored)] += 1
            types = {r['label']: r['aut_rep_type'] for r in built['newforms']}
            for lab in sorted(set(mine) & set(stored[t])):
                count[t] += 1
                for c in differing(mine[lab], stored[t][lab], cols[t]):
                    x, y = jsonable(mine[lab].get(c)), jsonable(stored[t][lab].get(c))
                    # the CovariantsBinarySextics data of a G form can cover fewer p than stored
                    prefix = isinstance(x, list) and isinstance(y, list) and len(x) < len(y) and y[:len(x)] == x
                    x = [None if u == 'NULL' else u for u in x] if isinstance(x, list) else x     # an: 'NULL'
                    partial = (isinstance(x, list) and isinstance(y, list) and len(x) <= len(y) and None in x
                               and all(u is None or u == v for u, v in zip(x, y)))
                    key = '%s (rows of type %s)%s' % (c, types.get(lab, '-'), ': built = a prefix of stored' if prefix else
                                                       ': built = stored where built has a value (%d of %d)' % (
                                                           sum(1 for u in x if u is not None), len(x)) if partial else '')
                    diff[t][key] += 1
                    examples.setdefault((t, key), (lab, y, x))
            line.append('%s %d/%d' % (t, len(set(mine) & set(stored[t])), len(stored[t])))
        print("k = %d: compared %s" % (k, ', '.join(line)), flush=True)
    print("\nrows compared: %s; columns compared: %s" % (dict(count), {t: len(c) for t, c in cols.items()}))
    for t in cols:
        if not diff[t]:
            print("smf_%s: every column of every row equal" % t)
        for c, n in sorted(diff[t].items()):
            ex = examples.get((t, c))
            def cut(v):
                s = json.dumps(v)
                return s if len(s) < 160 else s[:160] + '...'
            print("smf_%s.%s differs in %d rows%s" % (t, c, n, '' if ex is None else
                  ', e.g. %s: stored %s, built %s' % (ex[0], cut(ex[1]), cut(ex[2]))))
    return diff


# ---------- main ----------

def parse_weights(s):
    out = []
    for part in s.split(','):
        a, _, b = part.partition('-')
        out += list(range(int(a), int(b or a) + 1))
    return out


def main(weights, datafile=None, datadir=None, apply=False, check=False):
    cols = columns()
    if check:
        validate(weights, datadir, cols)
        return
    assert min(weights) > 20, "the weights k <= 20 are stored (use --validate)"
    base = datafile or 'smf_level1_scalar'
    rows = {t: [] for t in cols}
    summary = {}
    for k in weights:
        r = weight_rows(k, cols)
        for t in cols:
            rows[t] += r[t]
        s = next(x for x in r['newspaces'] if x['family'] == 'K')
        forms = [x for x in r['newforms'] if x['family'] == 'K']
        info = {'dims': {p: s['%s_dim' % p] for p in DIM_PREFIXES},
                'forms': ['%s %s dim %d %s' % (x['label'].split('.')[-1], x['aut_rep_type'], x['dim'],
                                               ','.join(o.split('/')[-4] + '.' + '.'.join(o.split('/')[-3:]) for o in x['related_objects'] or []))
                          for x in forms],
                'num_forms': s['num_forms'], 'traces': None if s['traces'] is None else len(s['traces']),
                'hecke_nf': sum(1 for h in r['hecke_nf'] if h['family'] == 'K')}
        if datadir:
            c = cbs_dims(datadir, k)
            if c is not None:
                info['cbs'] = {'dim M_k': c[0], 'eigenform degrees': c[1]}
                assert c[0] == s['total_dim'], (k, c, s['total_dim'])
                lifts = Counter(x['dim'] for x in forms)
                assert not lifts - Counter(c[1]), (k, 'the lifts are not eigenforms of the decomposition', lifts, c[1])
                info['cbs']['G degrees'] = sorted((Counter(c[1]) - lifts).elements())
                assert sum(info['cbs']['G degrees']) == s['cusp_G_dim'], (k, info['cbs'], s['cusp_G_dim'])
                # a check only (add_level1_cbs adds the G forms): its matching of the eigenforms with the
                # rows built here, where the T(p) are computed
                if s['cusp_G_dim'] and os.path.exists(os.path.join(datadir, '%d_0' % k, 'ev_2.out')):
                    try:
                        done, cinfo = with_g_forms(k, r, datadir, cols)
                        g = [x for x in done['newforms'] if x['family'] == 'K' and x['aut_rep_type'] == 'G']
                        sp = next(x for x in done['newspaces'] if x['family'] == 'K')
                        info['add_level1_cbs check'] = dict(cinfo, labels=['%s dim %d' % (x['label'], x['dim']) for x in g],
                                                            num_forms=sp['num_forms'], traces=len(sp['traces'] or []),
                                                            cusp_G_lambda_p=len(sp.get('cusp_G_lambda_p') or []))
                    except (AssertionError, ValueError) as err:
                        info['add_level1_cbs check'] = 'FAILED %r' % err
        summary[k] = info
        info = jsonable(info)
        print(k, json.dumps(info), flush=True)
    # nothing of these labels or codes is stored
    for t in cols:
        key = 'label'
        stored = db['smf_' + t].count({key: {'$in': [x[key] for x in rows[t]]}})
        assert stored == 0, "%d rows of smf_%s with these labels are stored" % (stored, t)
        codes = [x['hecke_orbit_code'] for x in rows[t]]
        assert len(set(codes)) == len(codes), t
        stored = db['smf_' + t].count({'hecke_orbit_code': {'$in': codes}})
        assert stored == 0, "%d rows of smf_%s with these hecke_orbit_codes are stored" % (stored, t)
    counts = {t: len(v) for t, v in rows.items()}
    by_type = Counter(x['aut_rep_type'] for x in rows['newforms'])
    print("rows to insert: %s; newforms by type (3 families) %s" % (counts, dict(by_type)))
    for t in cols:
        with open('%s_%s.json' % (base, t), 'w') as F:
            json.dump(jsonable(rows[t]), F)
    with open(base + '_summary.json', 'w') as F:
        json.dump(jsonable({"weights": weights, "rows": counts, "newforms by type": dict(by_type), "spaces": summary}), F, indent=1)
    print("wrote %s_{newspaces,newforms,hecke_nf,summary}.json" % base)
    if not apply:
        print("dry run; pass --apply to write")
        return
    assert db.conn.info.host == 'grace', "--apply needs the production host grace, not %s" % db.conn.info.host
    # undo: delete the labels of the three files
    for t in ('newspaces', 'newforms', 'hecke_nf'):
        if rows[t]:
            db['smf_' + t].insert_many(jsonable(rows[t]), restat=False)
    for t in ('newspaces', 'newforms', 'hecke_nf'):
        db['smf_' + t].stats.refresh_stats(total=False)
    got = {t: db['smf_' + t].count({'label': {'$in': [x['label'] for x in rows[t]]}}) for t in cols}
    assert got == counts, (got, counts)
    print("inserted %s; stats refreshed" % got)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument('weights', help="the weights k, e.g. 21-34 or 22,24")
    parser.add_argument('--datafile', help="prefix for the output files (default: ./smf_level1_scalar)")
    parser.add_argument('--cbs', help="CovariantsBinarySextics job directory (DATADIR/k_0)")
    parser.add_argument('--validate', action='store_true', help="compare the rows of stored weights with the database")
    parser.add_argument('--apply', action='store_true', help="write to the database")
    a = parser.parse_args()
    assert not (a.apply and a.validate)
    main(parse_weights(a.weights), a.datafile, a.cbs, a.apply, a.validate)
