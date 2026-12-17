"""
The paramodular cusp forms of weight (2, 0) on K(N) for the 253 levels N where the space is
known: smf_newspaces, smf_newforms and smf_hecke_nf, family K, in the type-label scheme
(2.K.N.2.0.T.c.x, common_populate.make_orbit_code with the type).

Sources (the data and the proofs of the dimensions):
  [PY15]  C. Poor and D. S. Yuen, Paramodular cusp forms, Math. Comp. 84 (2015), 1401-1438:
          S_2(K(N)) for N < 600 prime, and for all N <= 60; the nonlifts at 277, 349, 353, 389,
          461, 523, 587 (two), with their Fourier coefficients.  Level 499 is done in its
          Appendix A (Proposition 9.3).
  [PSY17] C. Poor, J. Shurman and D. S. Yuen, Siegel paramodular forms of weight 2 and squarefree
          level, Int. J. Number Theory 13 (2017), 2627-2652: the composite squarefree N < 300, the
          nonlifts at 249 and 295; Proposition 3.1 (M_2(K(N)) = S_2(K(N)) for squarefree N and N = 4).
  [PSY20] C. Poor, J. Shurman and D. S. Yuen, Nonlift weight two paramodular eigenform
          constructions, J. Korean Math. Soc. 57 (2020), 507-522: the eigenvalues at 249 and 295
          (Lemma 4.4, bad primes).
  [BPY16] J. Breeding II, C. Poor and D. S. Yuen, Computations of spaces of paramodular forms of
          general level, J. Korean Math. Soc. 53 (2016), 645-689.
The Fourier coefficients, the proof logs and the dimension certificates are those of
siegelmodularforms.org (pages degree2/paramodular-wt2*), with thanks to its authors.

The levels: every N <= 60, the 101 composite squarefree N with 60 < N < 300, and the 92 primes
60 < p < 600.  At each of them S_2(K(N)) is spanned by the Gritsenko lifts and the nonlifts listed
in NONLIFTS (only at 249, 277, 295, 349, 353, 389, 461, 523, 587).

  Lifts (type P): the Saito-Kurokawa (Gritsenko) lifts of the classical newforms of weight 2,
    trivial character and Fricke sign +1, from mf_newforms and mf_hecke_nf, as for the other
    weights (Hecke_Eigenvalues_Saito_Kurokawa, add_paramodular_weights): lambda_p for p < 200 in
    smf_newforms, p < 100 in smf_hecke_nf; lambda_{p^2} by the Saito-Kurokawa formula; the
    components T(p^2, i) NULL (the formulas are not integral at k = 2; sk_funcs); NULL at p | N.
    An orbit of degree > 20 gets no smf_hecke_nf row (MAX_RING_DEGREE).
  Nonlifts (type G): one rational form each, with the eigenvalues of T(p) and T(p^2) that the
    Fourier coefficient tables determine (NONLIFTS), NULL elsewhere and at p | N; the Dirichlet
    coefficients a_n for n prime to N where the Euler factors determine them, NULL elsewhere; the
    Atkin-Lehner signs computed from the Fourier coefficients; field_poly x - lambda_{p0}, p0 the
    least prime not dividing N, as the other rational K rows of type G.
  Spaces: cusp_P_dim = dim J^cusp_{2,N} (Saito_Kurokawa_lift_dim, old lifts with their
    multiplicity), new_cusp_P_dim the number of lifted newforms, cusp_G_dim = new_cusp_G_dim the
    nonlifts (no level here has a proper divisor with a nonlift), no Yoshida forms;
    Eisenstein dimensions 0 at squarefree N and N = 4 ([PSY17, Proposition 3.1]), NULL at the 22
    non-squarefree levels 8..60; dims_proved True.  The level-1 space exists: it is updated.

Usage (from a directory whose lmfdb config.ini is the read-only one; dry run only):
    sage -python -m smf_lmfdb.db_tables.add_weight2_poor_yuen [--datafile PREFIX] [--old-labels] [N ...]
writes PREFIX_newspaces.json (new space rows), PREFIX_space_updates.json (level 1),
PREFIX_newforms.json, PREFIX_hecke_nf.json, PREFIX_label_map.json ({type label: [old label, old
code, type code]} for every orbit) and PREFIX_summary.json.  --old-labels: the rows carry the labels
and codes of the scheme before the type labels (old_numbering), for a load ahead of relabel_by_type,
which then moves them to the type labels of the map.  The Hecke traces tables
(smf_hecke_traces, smf_hecke_newspace_traces) come after a load, from fill_trace_tables.
"""
import argparse
import json

from lmfdb import db
from sage.all import QQ, ZZ, divisors, factor, is_prime, is_squarefree, prime_divisors, prime_range, PowerSeriesRing, PolynomialRing

from smf_lmfdb.db_tables.common_populate import (common_entry_values, fill_nulls, MAX_RING_DEGREE, number_by_type,
                                                 make_orbit_code, entry_add_common_columns, make_space_label,
                                                 type_sort_key, base_26)
from smf_lmfdb.db_tables.fix_sk_invalid_lifts import jsonable as _jsonable


def jsonable(x):
    """fix_sk_invalid_lifts.jsonable, keeping floats (analytic_conductor)"""
    if isinstance(x, float):
        return x
    if isinstance(x, (list, tuple)):
        return [jsonable(y) for y in x]
    if isinstance(x, dict):
        return {k: jsonable(v) for k, v in x.items()}
    return _jsonable(x)
from smf_lmfdb.db_tables.add_level2_lifts import nulls
from smf_lmfdb.db_tables.add_paramodular_weights import ring_basis
from smf_lmfdb.db_tables.add_search_columns import analytic_conductor, level_flags
from smf_lmfdb.db_tables import smf_newforms_populate, smf_hecke_nf_populate
from smf_lmfdb.Hecke_Eigenvalues.paramodular.Hecke_Eigenvalues_Saito_Kurokawa import SK_all_forms, SK_all_evs, SK_query
from smf_lmfdb.Dimension_formulas.paramodular.DimensionFormulas import (Saito_Kurokawa_lift_dim, Saito_Kurokawa_new_lift_dim,
                                                                       cmf_ALdims_index)

K_WT, J_WT = 2, 0
NUM_P = 46          # p < 200, as the other K rows of smf_newforms
HNF_MAXP = 97       # as the other smf_hecke_nf rows
NUM_AN_NF = 200     # smf_newforms.traces
NUM_AN_HNF = 98     # smf_hecke_nf.an (SK_all_evs: maxp + 1)
G_SATO_TATE = '1.4.A.1.1a'   # USp(4), w.4.A.1.1a with w = 2k + j - 3 as the other rational G rows

# The nonlifts: Atkin-Lehner signs, and the eigenvalues lambda_p of T(p), lambda_{p^2} of T(p^2)
# (Poor-Yuen normalization, which is the database's) at the good primes that the Fourier
# coefficient tables of siegelmodularforms.org determine; each value is consistent over all the
# Fourier coefficients in the tables that it can be checked on.  587 has two.
NONLIFTS = {
    249: [({3: -1, 83: -1}, {2: -2, 5: 0}, {2: 0})],
    277: [({277: 1}, {2: -2, 3: -1, 5: -1, 7: 1, 11: -2, 13: 3, 17: -4, 19: -1, 23: 3}, {2: -1, 3: -1, 5: 2})],
    295: [({5: 1, 59: 1}, {2: -2, 3: -1}, {2: 0})],
    349: [({349: 1}, {2: -2, 3: -1, 5: -1, 7: -2, 11: 1, 13: 2}, {2: 1, 3: 1})],
    353: [({353: 1}, {2: -1, 3: -2, 5: 1, 7: 0, 11: 2}, {2: -3, 3: -1})],
    389: [({389: 1}, {2: -1, 3: -2, 5: 1, 7: -3, 11: 4}, {2: -2, 3: 1})],
    461: [({461: 1}, {2: 0, 3: -3, 5: 1, 7: 0, 11: 2}, {2: -3, 3: 2})],
    523: [({523: 1}, {2: -1, 3: 0, 5: -4, 7: 2, 11: 2, 13: 1}, {2: -2, 3: -1})],
    587: [({587: 1}, {2: -1, 3: 0, 5: 0, 7: -2}, {2: -3}),
          ({587: -1}, {2: -3, 3: -4, 5: -2, 7: 0}, {2: 3})],
}

# the levels of the 22 spaces whose Eisenstein dimension is not known (non-squarefree, not 4)
def eis_known(N):
    return is_squarefree(N) or N == 4


def proven_levels():
    small = list(range(1, 61))
    sqfree = [N for N in range(61, 300) if is_squarefree(N) and not is_prime(N)]
    primes = list(prime_range(61, 600))
    assert (len(sqfree), len(primes)) == (101, 92)
    return small + sqfree + primes


def dirichlet(lam, lam2, k, N, nmax):
    """a_1..a_nmax of the spin L-function from {p: lambda_p}, {p: lambda_{p^2}} at good primes, with
    Q_p(x) = 1 - l x + (l^2 - l2 - p^(2k-4)) x^2 - l p^(2k-3) x^3 + p^(4k-6) x^4; None where they do
    not determine a_n (a_p needs lambda_p; a_{p^e}, e >= 2, both) and at n not prime to N."""
    R = PowerSeriesRing(QQ, 'x')
    x = R.gen()
    loc = {}
    for p in prime_range(nmax + 1):
        if N % p == 0 or p not in lam:
            continue
        e = 1
        while p**(e + 1) <= nmax:
            e += 1
        l = lam[p]
        if p in lam2:
            l2 = lam2[p]
            Q = 1 - l*x + (l*l - l2 - p**(2*k-4))*x**2 - l*p**(2*k-3)*x**3 + p**(4*k-6)*x**4
            s = (1 / Q).padded_list(e + 1)
            loc[p] = {i: ZZ(s[i]) for i in range(1, e + 1)}
        else:
            loc[p] = {1: ZZ(l)}
    out = []
    for n in range(1, nmax + 1):
        v = ZZ(1)
        for p, e in factor(n) if n > 1 else []:
            if N % p == 0 or e not in loc.get(p, {}):
                v = None
                break
            v *= loc[p][e]
        out.append(v)
    return out


def g_forms(N):
    """(smf_newforms entries, smf_hecke_nf entries) of the nonlifts of level N, before numbering."""
    forms, evs = [], []
    primes = prime_range(200)
    for al, lam, lam2 in NONLIFTS.get(N, []):
        assert sorted(al) == prime_divisors(N) and not any(N % p == 0 for p in list(lam) + list(lam2))
        al_evs = [[int(p), int(al[p])] for p in sorted(al)]
        # x - lambda_{p0}, p0 the least prime not dividing N, as the other rational K rows of type G
        p0 = next(p for p in prime_range(100) if N % p)
        fpoly = [-int(lam[p0]), 1]
        pol = PolynomialRing(QQ, 'x')(fpoly)   # flags as Hecke_Eigenforms_paramodular: x + 1 and x - 1 are cyclotomic
        tp = [lam.get(p, 'NULL') for p in primes][:NUM_P]
        tp2 = [lam2.get(p, 'NULL') for p in primes][:NUM_P]
        an = dirichlet(lam, lam2, K_WT, N, NUM_AN_NF)
        f = {'aut_rep_type': 'G', 'is_cuspidal': True, 'dim': 1, 'relative_dim': 1,
             'field_poly': fpoly, 'field_poly_is_cyclotomic': bool(pol.is_cyclotomic()), 'field_poly_is_real_cyclotomic': False,
             'field_poly_root_of_unity': int(pol.is_cyclotomic(certificate=True)), 'nf_label': '1.1.1.1', 'field_disc': 1, 'field_disc_factorization': [],
             'hecke_ring_index': 1, 'hecke_ring_index_factorization': [], 'hecke_ring_index_proved': False,
             'hecke_ring_generator_nbound': 1, 'related_objects': [], 'sato_tate_group': G_SATO_TATE,
             'atkin_lehner_eigenvals': al_evs, 'atkin_lehner_string': ''.join('+' if e == 1 else '-' for _, e in al_evs),
             'trace_lambda_p': tp, 'trace_lambda_p_square': tp2,
             'traces': ['NULL' if v is None else int(v) for v in an]}
        forms.append(f)
        hp = prime_range(HNF_MAXP + 1)
        maxp = max(lam)
        maxp2 = max(lam2)
        ev = {'field_poly': fpoly, 'hecke_ring_power_basis': True, 'hecke_ring_rank': 1,
              'hecke_ring_cyclotomic_generator': 0, 'hecke_ring_character_values': 'NULL',
              'maxp': maxp, 'maxp_square': maxp2,
              'lambda_p': [[int(lam[p])] if p in lam else 'NULL' for p in hp if p <= maxp],
              'lambda_p_square': [[int(lam2[p])] if p in lam2 else 'NULL' for p in hp if p <= maxp2],
              'an': [[int(v)] if v is not None else 'NULL' for v in an[:NUM_AN_HNF]],
              'atkin_lehner_eigenvals': al_evs}
        evs.append(ev)
    return forms, evs


def p_forms(N):
    """(smf_newforms entries, smf_hecke_nf entries or None) of the Saito-Kurokawa lifts of level N."""
    forms = SK_all_forms(K_WT, SK_query(K_WT, N), True)
    evs = []
    for f in forms:
        assert len(f['related_objects']) == 1
        cmf = '.'.join(f['related_objects'][0].split('/')[-4:])
        f['sato_tate_group'] = 'NULL'
        if f['dim'] > MAX_RING_DEGREE:
            evs.append(None)
            continue
        ev = SK_all_evs(K_WT, {'label': cmf})
        assert len(ev) == 1, cmf
        evs.append(ev[0])
    return forms, evs


def old_numbering(rows):
    """{current label: (label, hecke_orbit, hecke_orbit_code)} in the scheme before the type labels
    (2.K.N.k.j.c.x, code without type bits): the orbits of the space numbered together by
    (type_sort_key, aut_rep_type), so the numbering depends only on the rows."""
    fs = sorted(rows, key=lambda f: (type_sort_key(f), f['aut_rep_type']))
    keys = [(type_sort_key(f), f['aut_rep_type']) for f in fs]
    assert len(set(keys)) == len(keys), "%s: two orbits with the same type, dimension and traces" % rows[0]['space_label']
    out = {}
    for X, f in enumerate(fs, 1):
        out[f['label']] = ('%s.%s' % (f['space_label'], base_26(X)), X,
                           make_orbit_code(f['degree'], f['family'], f['level'], K_WT, J_WT, f['char_orbit_index'], X))
    return out


def level_rows(N, nf_types, hnf_types, old_labels=False, label_map=None):
    """The smf_newforms and smf_hecke_nf rows of level N, in the type-label scheme (number_by_type), or
    with old_labels in the scheme before it (old_numbering).  label_map, if given, gets
    {typed label: [old label, old code, typed code]} for every orbit of the level."""
    entry = common_entry_values(K_WT, J_WT, N, 'K')
    G, Gev = g_forms(N)
    P, Pev = p_forms(N)
    forms, evs = G + P, Gev + Pev
    ac = analytic_conductor('K', N, K_WT, J_WT)
    flags = dict(zip(('level_is_powerful', 'level_is_prime_square'), level_flags(N)))
    rows = []
    for i, f in enumerate(forms, 1):
        e = entry.copy()
        e.update(f)
        e = smf_newforms_populate.entry_add_columns(e, {'id': None, 'num_forms': i})
        e['multiplicity'] = 1
        e['analytic_conductor'] = ac
        e.update(flags)
        e = fill_nulls(e, db.smf_newforms)
        rows.append({c: nulls(e.get(c)) for c in nf_types if c != 'id'})
    hrows = []
    for i, ev in enumerate(evs, 1):
        if ev is None:
            continue
        e = entry.copy()
        e.update(ev)
        e = ring_basis(e)
        assert e is not None
        e = smf_hecke_nf_populate.entry_add_columns(e, {'id': None, 'num_forms': i})
        e = fill_nulls(e, db.smf_hecke_nf)
        # 'an' keeps the populate code's 'NULL' entries, as add_paramodular_weights: the newform page
        # shows them as '?' (raw_typeset_lfunc), where a JSON null would drop the term
        r = {c: (e.get(c) if c == 'an' else nulls(e.get(c))) for c in hnf_types if c != 'id'}
        f = rows[i - 1]
        assert r['label'] == f['label'] and [int(c) for c in r['field_poly']] == [int(c) for c in f['field_poly']], (N, i)
        hrows.append(r)
    new = number_by_type([dict(f, weight=[K_WT, J_WT]) for f in rows])
    old = old_numbering(rows)
    if label_map is not None:
        for l in new:
            label_map[new[l][0]] = [old[l][0], int(old[l][2]), int(new[l][2])]
    if old_labels:
        new = old
    for f in rows:
        f['label'], f['hecke_orbit'], f['hecke_orbit_code'] = new[f['label']]
    for r in hrows:
        r['label'], _, r['hecke_orbit_code'] = new[r['label']]
    return rows, hrows


def sum_traces(rows, col, n):
    """The sum over rows of row[col][:n] (None where one of them is), zeros if there are no rows."""
    out = [0] * n
    for r in rows:
        v = r.get(col) or [None] * n
        for i in range(n):
            out[i] = None if (out[i] is None or i >= len(v) or v[i] is None) else out[i] + int(v[i])
    return out


def space_row(N, rows, ns_types):
    e = common_entry_values(K_WT, J_WT, N, 'K')
    e['char_orbit_index'] = 1
    e = entry_add_common_columns(e, {'id': None})
    e['label'] = make_space_label(e)
    e['hecke_orbit_code'] = make_orbit_code(e['degree'], e['family'], N, K_WT, J_WT, 1, 1)
    e['analytic_conductor'] = analytic_conductor('K', N, K_WT, J_WT)
    e.update(zip(('level_is_powerful', 'level_is_prime_square'), level_flags(N)))
    G = [r for r in rows if r['aut_rep_type'] == 'G']
    P = [r for r in rows if r['aut_rep_type'] == 'P']
    # no proper divisor of a level here has a nonlift: the G forms are all new
    assert not any(M in NONLIFTS for M in divisors(N) if M != N)
    d = {'new_cusp_G_dim': sum(r['dim'] for r in G), 'new_cusp_P_dim': int(Saito_Kurokawa_new_lift_dim(K_WT, N)),
         'new_cusp_Y_dim': 0}
    d.update({'cusp_G_dim': d['new_cusp_G_dim'], 'cusp_P_dim': int(Saito_Kurokawa_lift_dim(K_WT, N)), 'cusp_Y_dim': 0})
    assert d['new_cusp_P_dim'] == sum(r['dim'] for r in P), N
    for T in 'GPY':
        d['old_cusp_%s_dim' % T] = d['cusp_%s_dim' % T] - d['new_cusp_%s_dim' % T]
    for pre in ('', 'new_', 'old_'):
        d[pre + 'cusp_dim'] = sum(d[pre + 'cusp_%s_dim' % T] for T in 'GPY')
        for c in ('eis_dim', 'eis_F_dim', 'eis_Q_dim'):
            d[pre + c] = 0 if eis_known(N) else None
        d[pre + 'total_dim'] = d[pre + 'cusp_dim'] if eis_known(N) else None
    assert d['old_cusp_P_dim'] >= 0 and d['old_cusp_G_dim'] == 0
    e.update(d)
    e['dims_proved'] = True
    e['num_forms'] = len(rows)
    # Atkin-Lehner dimensions of the newforms, by sign vector (cmf_ALdims_index)
    n_al = 2**len(prime_divisors(N))
    al = {'G': [0] * n_al, 'P': [0] * n_al}
    for r in rows:
        al[r['aut_rep_type']][cmf_ALdims_index(int(prod_minus(r['atkin_lehner_eigenvals'])), N)] += r['dim']
    al_P = [0] * n_al
    for dd in divisors(N):
        if is_squarefree(dd):
            al_P[cmf_ALdims_index(dd, N)] = int(Saito_Kurokawa_new_lift_dim(K_WT, N, al=dd))
    assert al['P'] == al_P, (N, al['P'], al_P)
    e['ALdims_G'], e['ALdims_P'] = al['G'], al['P']
    e['ALdims'] = [a + b for a, b in zip(al['G'], al['P'])]
    # the traces of T(p), T(p^2) on the new subspace of each type (the components are NULL in weight 2)
    for T in 'GPY':
        sub = [r for r in rows if r['aut_rep_type'] == T]
        for ht in ('lambda_p', 'lambda_p_square'):
            e['cusp_%s_%s' % (T, ht)] = sum_traces(sub, 'trace_' + ht, NUM_P)
    for X in 'FQ':
        for ht in ('lambda_p', 'lambda_p_square'):
            e['eis_%s_%s' % (X, ht)] = [0] * NUM_P if eis_known(N) else None
    e = fill_nulls(e, db.smf_newspaces)
    return {c: nulls(e.get(c)) for c in ns_types if c != 'id'}


def prod_minus(al_evs):
    out = 1
    for p, s in al_evs or []:
        if s == -1:
            out *= p
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--datafile', default='wt2')
    ap.add_argument('--old-labels', action='store_true',
                    help='label the orbits as before the type labels (2.K.N.2.0.a.x, codes without type bits), '
                         'for a load ahead of relabel_by_type, which then gives them their type labels')
    ap.add_argument('levels', nargs='*', type=int)
    a = ap.parse_args()
    label_map = {}
    levels = a.levels or proven_levels()
    nf_types, hnf_types, ns_types = db.smf_newforms.col_type, db.smf_hecke_nf.col_type, db.smf_newspaces.col_type
    stored_spaces = {r['label']: r for r in db.smf_newspaces.search({'weight': [K_WT, J_WT], 'family': 'K'}, 3)}
    new_spaces, updates, newforms, hecke_nf = [], [], [], []
    per_level = {}
    for N in levels:
        rows, hrows = level_rows(N, nf_types, hnf_types, a.old_labels, label_map)
        s = space_row(N, rows, ns_types)
        if s['label'] in stored_spaces:
            st = stored_spaces[s['label']]
            # only the columns the stored row does not have (dims_proved, the G traces); its other
            # columns agree (checked: different_from_stored), or are the arrays of other lengths
            changes = {c: v for c, v in s.items() if v is not None and st.get(c) is None
                       and not (N == 1 and c.startswith('ALdims'))}
            differ = sorted(c for c, v in s.items() if v is not None and st.get(c) is not None
                            and c not in ('hecke_orbit_code',) and jsonable(v) != jsonable(st.get(c)))
            kept = sorted(c for c, v in s.items() if v is None and st.get(c) is not None)
            updates.append({'table': 'smf_newspaces', 'id': st['id'], 'label': s['label'], 'set': changes,
                            'stored_not_null_where_new_is_null': kept, 'different_from_stored': differ})
        else:
            new_spaces.append(s)
        newforms += rows
        hecke_nf += hrows
        per_level[int(N)] = {'cusp_dim': s['cusp_dim'], 'new': s['new_cusp_dim'], 'P': s['cusp_P_dim'], 'new_P': s['new_cusp_P_dim'],
                        'G': s['cusp_G_dim'], 'num_forms': s['num_forms'], 'hnf': len(hrows), 'eis': s['eis_dim']}
        print(N, per_level[int(N)], flush=True)
    others = sorted(set(stored_spaces) - {s['label'] for s in new_spaces} - {u['label'] for u in updates})
    summary = {'levels': len(levels), 'labels': 'old (before the type labels)' if a.old_labels else 'type', 'new_spaces': len(new_spaces), 'space_updates': len(updates),
               'newforms': len(newforms), 'hecke_nf': len(hecke_nf),
               'newforms_by_type': {T: sum(1 for r in newforms if r['aut_rep_type'] == T) for T in 'GP'},
               'stored_weight2_K_spaces_not_regenerated': others, 'per_level': per_level}
    for name, data in (('newspaces', new_spaces), ('space_updates', updates), ('newforms', newforms),
                       ('hecke_nf', hecke_nf), ('label_map', label_map), ('summary', summary)):
        with open('%s_%s.json' % (a.datafile, name), 'w') as F:
            json.dump(jsonable(data), F)
    print(json.dumps({c: v for c, v in summary.items() if c != 'per_level'}, default=str))
    print("dry run: nothing written to the database")


if __name__ == '__main__':
    main()
