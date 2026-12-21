"""
Complete the level-1 weight (20, 0) form of general type 2.{K,P,S}.1.20.0.a.d: add its T(p^2)
and Dirichlet coefficients.

Its lambda_p, p < 100, were stored (c13a35b, from CovariantsBinarySextics' T(p)), but not
lambda_p_square*, maxp_square, an or traces: smf_newforms_populate hardcoded the form without
them.  Without traces, fill_trace_tables leaves out the form and its three spaces.

Source: CovariantsBinarySextics on SMF(20, 0) (DATADIR/20_0/ev_q.out, as read by
add_level1_cbs.eigenforms: the decomposition of M_20(Sp(4, Z)) into its 4 eigenforms, F, Q, P
of dimension 2 and G, and hecke_eigenvalues.exe q for q = p (T(p)) and q = p^2 (T_1(p^2))).
The q = p^2 must include those of SQUARES, the primes of maxp_square = 13 of the other forms of
the spaces.  Each stored form of 2.{K,P,S}.1.20.0.a is matched with the eigenform of its
dimension and traces of T(p) at the computed p (one each, a bijection); the matched T(p) and
T_1(p^2) must be the stored ones wherever stored.  Then for the G form, from the stored lambda_p
(p < 100) and the computed T_1(p^2) (p in SQUARES), as add_level1_cbs.hecke_values and
.dirichlet (mu = 2k + j - 3 = 37):

  lambda_p_square_1 = T_1(p^2), lambda_p_square_2 = p^(2k+j-6),
  lambda_p_square_0 = lambda_p^2 - (p+1) lambda_p_square_1 - (p^2+1)(p+1) lambda_p_square_2,
  lambda_p_square   = the sum of the three = T(p^2),
  a_n, n <= 100, from 1/Q_p(p^-s),
  Q_p(t) = 1 - l_p t + (l_p^2 - l_(p^2) - p^(mu-1)) t^2 - p^mu l_p t^3 + p^(2 mu) t^4.

Checks: |lambda_p| <= 4 p^(mu/2) at every p < 100 and the roots of Q_p at p in SQUARES have
absolute value p^(-mu/2) (600 bits); the same code regenerates the stored square columns,
traces and an of the other dimension-1 forms of the spaces (F and Q), the traces of T(p^2) of
the P orbit, the smf_newspaces.traces of complete spaces and the smf_hecke_cc row of a stored
form (validate()); the columns it fills must be NULL.

Writes (update_from_file files; it only fills NULL columns):
  PREFIX_newforms.txt   (id):    trace_lambda_p_square[_0,_1,_2], traces, trace_display
  PREFIX_hecke_nf.txt   (id):    lambda_p_square[_0,_1,_2], an, maxp_square
  PREFIX_newspaces.txt  (label): cusp_G_lambda_p_square[_0,_1,_2] (the sums over the G forms of
                                 the space: this one), traces (the sum over its num_forms forms,
                                 n <= 100)
  PREFIX_hecke_cc.txt   (id):    lambda_p_square_normalized (as add_hecke_cc.exact_rows)
for the three labels 2.K/P/S.1.20.0.a.d (separate rows and hecke_orbit_codes, the same values).

Usage (from the lmfdb root):
    sage -python -m smf_lmfdb.db_tables.fix_l1_20_0_tp2 DATADIR [--datafile PREFIX]          # dry run
    sage -python -m smf_lmfdb.db_tables.fix_l1_20_0_tp2 DATADIR [--datafile PREFIX] --apply
--apply loads the four files with update_from_file (smf_hecke_cc in place) and reads every value
back.  Undo: reload_revert() on smf_newforms, smf_hecke_nf and smf_newspaces; on smf_hecke_cc set
lambda_p_square_normalized back to NULL for the three rows.  Then run fill_trace_tables.py.
"""
import argparse
import json

from sage.all import QQ, ZZ, ComplexField, Integer, PolynomialRing, prime_range

from lmfdb import db
from smf_lmfdb.db_tables.add_level1_cbs import HECKE_TYPES, dirichlet, eigenforms, hecke_values
from smf_lmfdb.db_tables.add_hecke_cc import exact_rows, sage_imports
from smf_lmfdb.db_tables.fix_sk_traces import write_update_file

sage_imports()     # add_hecke_cc imports Sage on demand

K, J = 20, 0
MU = 2 * K + J - 3
FAMILIES = 'KPS'
PRIMES = prime_range(100)
SQUARES = [2, 3, 5, 7, 11, 13]
NUM_COEFFS = 100
TARGET = 'd'

SQ_COLS = ['trace_' + t for t in HECKE_TYPES[1:]]
NF_COLS = SQ_COLS + ['traces', 'trace_display']
HNF_COLS = HECKE_TYPES[1:] + ['an', 'maxp_square']
SP_COLS = ['cusp_G_' + t for t in HECKE_TYPES[1:]] + ['traces']
CC_COLS = ['lambda_p_square_normalized']
NF_READ = ['id', 'label', 'space_label', 'family', 'level', 'weight', 'char_orbit_index', 'hecke_orbit',
           'hecke_orbit_code', 'dim', 'aut_rep_type', 'multiplicity', 'trace_lambda_p'] + NF_COLS


def space_label(f):
    return '2.%s.1.%d.%d.a' % (f, K, J)


def tr(x, F):
    return ZZ(F(x).trace())


def stored(row, col):
    """A stored array, with search's missing key for NULL."""
    return row.get(col)


def match(forms, rows):
    """{label: (F, vals)}: each stored form of a space with the eigenform of its dimension and traces
    of T(p) at the computed p; a bijection."""
    out = {}
    used = set()
    for r in rows:
        cand = []
        for i, (F, vals) in enumerate(forms):
            ps = [p for p in PRIMES if p in vals]
            if F.degree() == r['dim'] and [tr(vals[p], F) for p in ps] == [r['trace_lambda_p'][PRIMES.index(p)] for p in ps]:
                cand.append(i)
        assert len(cand) == 1, "%s matches %d eigenforms" % (r['label'], len(cand))
        assert cand[0] not in used, r['label']
        used.add(cand[0])
        out[r['label']] = forms[cand[0]]
    assert len(used) == len(forms), "eigenforms with no stored form"
    return out


def square_traces(F, vals, sq):
    """{column: [traces]} of the square columns at the primes sq, from the computed T(p), T_1(p^2)."""
    ev = hecke_values(K, J, vals, [p for p in PRIMES if p in vals], sq)
    return {'trace_' + t: [tr(x, F) for x in ev[t]] for t in HECKE_TYPES[1:]}


def form_values(lam, t1):
    """The G form's columns from {p: lambda_p} (p < 100) and {p: T_1(p^2)} (p in SQUARES), integers."""
    vals = {p: QQ(lam[p]) for p in PRIMES}
    vals.update({p * p: QQ(t1[p]) for p in SQUARES})
    ev = hecke_values(K, J, vals, PRIMES, SQUARES)
    an = dirichlet(K, J, ev['lambda_p'], ev['lambda_p_square'], PRIMES, NUM_COEFFS)
    assert all(a is not None for a in an), "a_n not all computable"
    ev = {t: [ZZ(x) for x in v] for t, v in ev.items()}
    return ev, [ZZ(a) for a in an]


def ramanujan(ev):
    C = ComplexField(600)
    Cx = PolynomialRing(C, 'x')
    for p, l in zip(PRIMES, ev['lambda_p']):
        assert abs(C(l)) <= 4 * C(p)**(Integer(MU) / 2), ("|lambda_p| > 4 p^(mu/2)", p)
    worst = 0
    for p, l, l2 in zip(SQUARES, ev['lambda_p'], ev['lambda_p_square']):
        pol = Cx([1, -l, l**2 - l2 - p**(MU - 1), -p**MU * l, p**(2 * MU)])
        roots = pol.roots(multiplicities=False)
        assert len(roots) == 4, p
        for r in roots:
            dev = abs(abs(r) * C(p)**(Integer(MU) / 2) - 1)
            assert dev < C(2)**-200, ("Euler factor root off the circle", p, dev)
            worst = max(worst, dev)
    return float(worst)


def nf_update(ev, an, lam):
    out = {'trace_' + t: [int(x) for x in ev[t]] for t in HECKE_TYPES[1:]}
    out['traces'] = [int(a) for a in an]
    out['trace_display'] = [int(x) for x in lam[:4]]
    return out


def hnf_update(ev, an):
    out = {t: [[int(x)] for x in ev[t]] for t in HECKE_TYPES[1:]}
    out['an'] = [[int(a)] for a in an]
    out['maxp_square'] = SQUARES[-1]
    return out


def space_traces(forms):
    """Sum over the forms (with multiplicity) of traces, n up to the shortest; None if one has none."""
    if any(not f.get('traces') for f in forms):
        return None
    m = min(len(f['traces']) for f in forms)
    vals = []
    for n in range(m):
        xs = [f['traces'][n] for f in forms]
        vals.append(None if any(x is None for x in xs) else int(sum((f.get('multiplicity') or 1) * x for f, x in zip(forms, xs))))
    return vals


def cc_row(nf, hnf):
    rows = exact_rows(nf, hnf)
    assert rows and len(rows) == 1, nf['label']
    return rows[0]


def same_cc(a, b, cols):
    return all(a.get(c) == b.get(c) for c in cols)


CC_CHECK = ['label', 'hecke_orbit_code', 'family', 'level', 'weight', 'char_orbit_index', 'hecke_orbit', 'conrey_index',
            'embedding_index', 'embedding_m', 'embedding_root_real', 'embedding_root_imag', 'lambda_p_normalized',
            'lambda_p_square_normalized', 'exact', 'error_bound']


def validate(forms, report):
    """Regenerate stored data with the code above (the dimension-1 F and Q rows, the P orbit's square
    traces, complete spaces' traces and a hecke_cc row); every mismatch is fatal."""
    n = 0
    for f in FAMILIES:
        rows = list(db.smf_newforms.search({'space_label': space_label(f)}, NF_READ))
        m = match(forms, rows)
        for r in rows:
            F, vals = m[r['label']]
            sq = [p for p in SQUARES if p * p in vals]
            # the computed T(p) and T_1(p^2) are the stored ones (F, Q, P: also at p^2)
            ps = [p for p in PRIMES if p in vals]
            assert [tr(vals[p], F) for p in ps] == [r['trace_lambda_p'][PRIMES.index(p)] for p in ps], r['label']
            if r['aut_rep_type'] == 'G':
                continue
            st = square_traces(F, vals, sq)
            for c in SQ_COLS:
                assert st[c] == r[c][:len(sq)], (r['label'], c, st[c], r[c][:len(sq)])
                n += len(sq)
            if r['dim'] != 1:
                continue
            # a dimension-1 form: the whole pipeline from the stored lambda_p and the computed T_1(p^2)
            h = db.smf_hecke_nf.lucky({'label': r['label']}, ['id'] + HECKE_TYPES + ['an', 'maxp_square', 'field_poly',
                                                                                     'hecke_ring_numerators', 'hecke_ring_denominators'])
            lam = dict(zip(PRIMES, r['trace_lambda_p']))
            t1 = {p: r['trace_lambda_p_square_1'][i] for i, p in enumerate(SQUARES)}
            assert t1 == {p: tr(vals[p * p], F) for p in sq}, r['label']
            ev, an = form_values(lam, t1)
            new = nf_update(ev, an, r['trace_lambda_p'])
            for c in SQ_COLS:
                assert new[c] == r[c][:len(SQUARES)], (r['label'], c)
            assert new['traces'] == r['traces'][:NUM_COEFFS], (r['label'], 'traces')
            assert new['trace_display'] == r['trace_display'], (r['label'], 'trace_display')
            hn = hnf_update(ev, an)
            for c in HECKE_TYPES[1:]:
                assert hn[c] == h[c][:len(SQUARES)], (r['label'], c)
            k = min(len(h['an']), NUM_COEFFS)
            assert hn['an'][:k] == h['an'][:k], (r['label'], 'an')
            assert h['maxp_square'] == SQUARES[-1], (r['label'], h['maxp_square'])
            n += 1
            report.append('regenerated %s (%s): square columns, traces[:100], trace_display, hecke_nf squares, an[:%d]'
                          % (r['label'], r['aut_rep_type'], k))
    # smf_newspaces.traces of complete spaces with stored traces
    for lab in ['2.K.1.18.0.a', '2.P.1.18.0.a', '2.S.1.18.0.a', '2.K.1.14.10.a', '2.K.1.10.4.a']:
        s = db.smf_newspaces.lucky({'label': lab}, ['traces', 'num_forms'])
        fs = list(db.smf_newforms.search({'space_label': lab}, ['traces', 'multiplicity']))
        assert len(fs) == s['num_forms'] and s.get('traces'), lab
        t = space_traces(fs)
        assert t[:len(s['traces'])] == s['traces'], lab
        report.append('regenerated smf_newspaces.traces of %s (%d)' % (lab, len(s['traces'])))
    # an smf_hecke_cc row from smf_hecke_nf (a stored complete form)
    for lab in ['2.K.1.20.0.a.b', '2.P.1.20.0.a.a', '2.K.1.14.10.a.b']:
        nf = db.smf_newforms.lookup(lab, ['label', 'family', 'level', 'weight', 'char_orbit_index', 'hecke_orbit', 'hecke_orbit_code'])
        h = db.smf_hecke_nf.lookup(lab)
        old = list(db.smf_hecke_cc.search({'hecke_orbit_code': nf['hecke_orbit_code']}, CC_CHECK))
        assert len(old) == 1 and same_cc(cc_row(nf, h), old[0], CC_CHECK), lab
        report.append('regenerated the smf_hecke_cc row of %s' % lab)
    return n


def plan(datadir, report):
    forms = eigenforms(datadir, K, J)
    assert forms, datadir
    qs = set().union(*[set(v) for _, v in forms])
    assert all(p * p in qs for p in SQUARES), "T_1(p^2) missing for some p in %s" % SQUARES
    nchecked = validate(forms, report)
    nf_rows, hnf_rows, sp_rows, cc_rows, values = [], [], [], [], None
    for f in FAMILIES:
        rows = list(db.smf_newforms.search({'space_label': space_label(f)}, NF_READ))
        m = match(forms, rows)
        g = [r for r in rows if r['aut_rep_type'] == 'G']
        assert len(g) == 1 and g[0]['label'] == space_label(f) + '.' + TARGET and g[0]['dim'] == 1, f
        r = g[0]
        for c in NF_COLS:
            assert r.get(c) is None, (r['label'], c, 'already stored')
        F, vals = m[r['label']]
        assert F.degree() == 1
        assert len(r['trace_lambda_p']) == len(PRIMES)
        lam = dict(zip(PRIMES, r['trace_lambda_p']))
        ps = [p for p in PRIMES if p in vals]
        assert all(ZZ(vals[p]) == lam[p] for p in ps), "computed T(p) differs from the stored lambda_p"
        t1 = {p: ZZ(vals[p * p]) for p in SQUARES}
        ev, an = form_values(lam, t1)
        worst = ramanujan(ev)
        if values is None:
            values = {'T(p) checked at p': [int(p) for p in ps], 'T_1(p^2)': {int(p): int(x) for p, x in t1.items()},
                      'lambda_p_square': [int(x) for x in ev['lambda_p_square']],
                      'a_n (n <= 12)': [int(a) for a in an[:12]], 'Euler factor roots: max | |r| p^(mu/2) - 1 |': worst}
        else:
            assert values['T_1(p^2)'] == {int(p): int(x) for p, x in t1.items()}
        nf = nf_update(ev, an, r['trace_lambda_p'])
        nf['id'] = r['id']
        nf_rows.append(nf)
        h = db.smf_hecke_nf.lucky({'label': r['label']}, ['id'] + db.smf_hecke_nf.search_cols)
        assert h['hecke_orbit_code'] == r['hecke_orbit_code'] and h['maxp'] == 97 and h['hecke_ring_numerators'] == [[1]]
        assert h['lambda_p'] == [[x] for x in r['trace_lambda_p']]
        for c in HNF_COLS:
            assert h.get(c) is None, (r['label'], c, 'already stored')
        hn = hnf_update(ev, an)
        hn['id'] = h['id']
        hnf_rows.append(hn)
        # the space
        s = db.smf_newspaces.lucky({'label': space_label(f)}, ['label', 'num_forms', 'new_cusp_G_dim', 'cusp_G_lambda_p'] + SP_COLS)
        assert s['num_forms'] == len(rows) and s['new_cusp_G_dim'] == 1 and s['cusp_G_lambda_p'] == r['trace_lambda_p'], f
        for c in SP_COLS:
            assert s.get(c) is None, (s['label'], c, 'already stored')
        sp = {'label': s['label']}
        for t in HECKE_TYPES[1:]:
            sp['cusp_G_' + t] = nf['trace_' + t]
        new_rows = [dict(x, traces=nf['traces']) if x['id'] == r['id'] else x for x in rows]
        sp['traces'] = space_traces(new_rows)
        assert len(sp['traces']) == NUM_COEFFS and None not in sp['traces']
        sp_rows.append(sp)
        # its smf_hecke_cc row, from the new smf_hecke_nf row
        old = list(db.smf_hecke_cc.search({'hecke_orbit_code': r['hecke_orbit_code']}, ['id'] + CC_CHECK))
        assert len(old) == 1 and old[0].get('lambda_p_square_normalized') is None, r['label']
        new = cc_row(r, dict(h, **{c: hn[c] for c in HNF_COLS}))
        assert same_cc(new, old[0], [c for c in CC_CHECK if c != 'lambda_p_square_normalized']), r['label']
        assert len(new['lambda_p_square_normalized']) == 4
        cc_rows.append({'id': old[0]['id'], 'lambda_p_square_normalized': new['lambda_p_square_normalized']})
        report.append('%s: id %d, hecke_nf id %d, hecke_cc id %d; space %s traces[:3] %s'
                      % (r['label'], r['id'], h['id'], old[0]['id'], s['label'], sp['traces'][:3]))
    for rows in (nf_rows, hnf_rows, sp_rows, cc_rows):
        assert all(json.dumps({c: v for c, v in x.items() if c not in ('id', 'label')}, sort_keys=True)
                   == json.dumps({c: v for c, v in rows[0].items() if c not in ('id', 'label')}, sort_keys=True)
                   for x in rows), "the families differ"
    return nf_rows, hnf_rows, sp_rows, cc_rows, values, nchecked


def read_file(fname):
    with open(fname) as F:
        lines = F.read().split('\n')
    cols = lines[0].split('|')
    return cols, [dict(zip(cols, x.split('|'))) for x in lines[3:] if x]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("datadir", help="directory with 20_0/ev_q.out")
    parser.add_argument("--datafile", default="smf_l1_20_0_tp2")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    report = []
    nf_rows, hnf_rows, sp_rows, cc_rows, values, nchecked = plan(args.datadir, report)
    for x in report:
        print(x)
    print("validation: %d stored values regenerated" % nchecked)
    print(json.dumps(values, indent=1))
    base = args.datafile
    files = [(base + '_newforms.txt', db.smf_newforms, 'id', nf_rows, NF_COLS),
             (base + '_hecke_nf.txt', db.smf_hecke_nf, 'id', hnf_rows, HNF_COLS),
             (base + '_newspaces.txt', db.smf_newspaces, 'label', sp_rows, SP_COLS),
             (base + '_hecke_cc.txt', db.smf_hecke_cc, 'id', cc_rows, CC_COLS)]
    for fname, table, key, rows, cols in files:
        write_update_file(fname, table, key, rows, cols)
        fc, got = read_file(fname)
        assert fc == [key] + cols and [str(x[key]) for x in rows] == [g[key] for g in got], fname
    if not args.apply:
        print("dry run; pass --apply to write, then run fill_trace_tables.py")
        return
    # update_from_file builds replacement tables (undo with reload_revert()); smf_hecke_cc in place
    for fname, table, key, rows, cols in files:
        if table.search_table == 'smf_hecke_cc':
            table.update_from_file(fname, key, inplace=True, reindex=False, restat=False)
        else:
            table.update_from_file(fname, label_col=key)
    bad = 0
    for fname, table, key, rows, cols in files:
        for x in rows:
            y = table.lucky({key: x[key]}, cols)
            for c in cols:
                if y.get(c) != x[c]:
                    bad += 1
                    print("MISMATCH", table.search_table, x[key], c)
    print("read back: %d mismatches" % bad)
    assert not bad
    print("updated; now run fill_trace_tables.py")


if __name__ == '__main__':
    main()
