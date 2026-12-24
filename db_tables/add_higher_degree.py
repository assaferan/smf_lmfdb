"""
Build the rows of the level-1, scalar-weight Siegel modular forms of degree 3 and 4 that are
lifts (Miyawaki lifts of type I and II in degree 3, Ikeda and Miyawaki lifts in degree 4), for
smf_newspaces, smf_newforms, smf_hecke_nf, smf_hecke_cc, smf_hecke_traces and
smf_hecke_newspace_traces.  Dry run only: the rows go to json files, apply_higher_degree.py
writes them.

Scope (every cusp form of these weights is a lift):
  degree 3, weights 12, 14, 18 (dims 1, 1, 4; Tsuyumine's dimensions), and the zero spaces
    k = 0..17, k != 12, 14, 16 (stored as for degree 2, where the level-1 zero spaces are rows
    with cusp_dim 0); not k = 16 (it has a form of general type);
  degree 4, weights 8, 10, 12, 14 (dims 1, 1, 2, 3; Poor-Yuen), and the zero spaces k = 0..15,
    k != 8, 10, 12, 14 (the source of each vanishing: ZERO_SOURCES; for degree 4 the element -1
    does not force odd weights to vanish).

Arthur parameters (smf_newforms.arthur_parameter, a new jsonb column: a list of [piece, d], see
higher_degree_spin.py; pieces in the order: 2-dimensional pieces f[d] by decreasing weight of f,
then sym2 pieces, then "1"), from Chenevier-Renard (arXiv 1207.0724) Prop. 9.8, case (iii), and
Chenevier-Taibi (arXiv 1907.08783) Table 6, Taibi (arXiv 1406.4247) Tables 1-3:
  n = 3, k even, Miyawaki I:  Sym^2 g + f[2],  g in S_k,     f in S_(2k-4)  [[f,2],["sym2:g",1]]
  n = 3, k even, Miyawaki II: Sym^2 g + f[2],  g in S_(k-2), f in S_(2k-2)  [[f,2],["sym2:g",1]]
  n = 4, k even, Ikeda:       f[4] + [1],      f in S_(2k-4)                [[f,4],["1",1]]
  n = 4, k even, Miyawaki:    f[2] + h[2] + [1], f in S_(2k-2), h in S_(2k-6) [[f,2],[h,2],["1",1]]
(f, g, h Galois orbits of level-1 classical newforms, read from mf_newforms; at most one of the
pieces of a lift may have a Hecke field other than Q: then the field of the lift is that field).
The number of lifts of each type and their dimensions are checked against the dimension
formulas of the site (lmfdb/siegel_modular_forms/dimensions.py on smf_week, copied below):
for n = 3 the cusp dimension (Tsuyumine) and the Miyawaki I/II dimensions, for n = 4 the table
(total cusp, Ikeda, Miyawaki).  Every cusp form of these weights is a lift (no 'Other').

Hecke eigenvalues (higher_degree_spin.py): lambda_p = eigenvalue of T(p) in the classical
normalization T(p) = p^(nk - n(n+1)/2) * (coset sum), the a_p of the spin L-function of motivic
weight w = nk - n(n+1)/2, exactly in the Hecke field, from the a_p of the classical forms of
mf_hecke_nf; the spin Dirichlet coefficients a_n from the local factors.  Checked: Deligne's
bound for the classical forms and, at every p < 100 and embedding, that the spin values have the
absolute values prescribed by the parameter and sum to lambda_p (the Ramanujan check of a
non-tempered parameter).  The legacy data (smf_ev) is compared at p = 2: degree 3 agrees, degree
4 (Poor-Yuen 2011) stores p^6 lambda(2) (another normalization of T(p); see SCHEMA.md).

Rows (columns not named are NULL):
  smf_newforms  label n.K.1.k.0.a.x (orbits ordered as degree 2 level 1: by type, I then M,
                then by (dim, trace_lambda_p)), hecke_orbit_code as degree 2 (the degree in the
                low bits), aut_rep_type 'I' (Ikeda) or 'M' (Miyawaki, both types), arthur_parameter,
                dim, field and Hecke ring columns of the classical form with a non-rational
                field (as the Saito-Kurokawa rows copy those of their classical form), else those
                of Q; trace_lambda_p (p < 200), traces (n <= 200), trace_display, related_objects
                (the classical forms), multiplicity 1, the character and level columns of level 1;
                NULL: Nk2, analytic_conductor, analytic_rank, sato_tate_group, qexp_display,
                trace_hash, trace_lambda_p_square*.
  smf_hecke_nf  lambda_p (p <= 97, maxp 97) and an (n <= 98) as coordinates in the Hecke ring
                basis of the classical form (rational: the basis [1]); maxp_square and
                lambda_p_square* NULL.
  smf_newspaces n.K.1.k.0.a: cusp_dim = new_cusp_dim, old_cusp_dim 0, num_forms, traces (the
                trace form), dims_proved true, hecke_orbit_code; NULL: total/eis dims and every
                degree-2 type column (eis_F, eis_Q, cusp_P, cusp_Y, cusp_G, ALdims*), Nk2,
                analytic_conductor.
  smf_hecke_cc  one row per embedding, as add_hecke_cc.exact_rows (order of the embeddings by
                lambda_p as the newform page), lambda_p_normalized = iota(lambda_p) / p^(w/2) with
                w = nk - n(n+1)/2; lambda_p_square_normalized NULL.
  smf_hecke_traces / smf_hecke_newspace_traces  (hecke_orbit_code, n, trace_an) from traces,
                as fill_trace_tables (spaces with forms only).

    sage -python -m smf_lmfdb.db_tables.add_higher_degree [--datafile PREFIX]      # dry run (reads only)
    sage -python -m smf_lmfdb.db_tables.add_higher_degree --check-sk K1,K2,...     # degree-2 check

--check-sk: builds the degree-2 Saito-Kurokawa lifts of level 1 and the given weights with the same
code (parameter [[f,2],["1",1]]) and compares lambda_p, an (smf_hecke_nf), trace_lambda_p and traces
(smf_newforms) with the stored rows of family K.
Output: PREFIX_{newspaces,newforms,hecke_nf,hecke_cc,hecke_traces,hecke_newspace_traces,summary}.json
(default PREFIX ./smf_deg34).
"""
import argparse
import json
from collections import Counter

from sage.all import ZZ, QQ, CC, ComplexField, NumberField, PolynomialRing, PowerSeriesRing, Matrix, prime_range

from lmfdb import db
from smf_lmfdb.db_tables.higher_degree_spin import (
    spin_monomials, hecke_eigenvalue, dirichlet_coefficients, ramanujan_check, degree_w, parse_piece)

TYPE_ORDER = 'IM'
TRACE_P = 200          # trace_lambda_p: p < 200, as degree 2
TRACES_N = 200         # smf_newforms.traces: n <= 200, as degree 2
HNF_P = 97             # smf_hecke_nf.lambda_p: p <= 97 (maxp)
HNF_N = 98             # smf_hecke_nf.an: n <= 98
CC_P = 100             # smf_hecke_cc: p < 100
SCOPE = {3: [12, 14, 18], 4: [8, 10, 12, 14]}
ZERO = {3: [k for k in range(18) if k not in (12, 14, 16)], 4: [k for k in range(16) if k not in (8, 10, 12, 14)]}
CT = "Chenevier-Taibi, arXiv 1907.08783, Theorem 2 and Table 6 (dim S_k(Gamma_g) for k <= 13 and every g; no g = 4 entry at this k)"
ZERO_SOURCES = {
    3: {k: ("odd k: -1_6 acts by (-1)^(3k), so M_k(Sp6(Z)) = 0" if k % 2 else
            "Tsuyumine's dimension formula (the site's dimension_Sp6Z: dim M_k(Sp6) = dim M_k(Sp4), no cusp forms); "
            "also " + CT) for k in ZERO[3]},
    4: {k: (("k = 0: M_0 = constants, no cusp forms; also " if k == 0 else "") + CT
            + ("; also Taibi, arXiv 1406.4247, Table 3 (n + 1 <= k <= 7 vanish)" if 5 <= k <= 7 else "")
            + ("; also Taibi, arXiv 1406.4247, Table 3" if k in (9, 11, 13) else ""))
        if k <= 13 else
        ("Taibi, arXiv 1406.4247, Table 3: dim S_15(Gamma_4) = 0; its Assumption 4.2.3 (Arthur packets = Adams-Johnson "
         "packets) is the main result of Arancibia-Moeglin-Renard 2018, as Chenevier-Taibi 1907.08783 Sec. 1.2 recalls")
        for k in ZERO[4]}}
CMF_URL = 'ModularForm/GL2/Q/holomorphic/'
NEW_COLUMN = 'arthur_parameter'


# ---------- the dimension formulas of the site (dimensions.py, smf_week), copied ----------

def site_dims_sp6(k):
    """(total M_k, Miyawaki I, Miyawaki II, other cusp) as __dimension_Sp6Z; cusp = total - dim M_k(Sp4Z)."""
    if k % 2:
        return (0, 0, 0, 0)
    R = PowerSeriesRing(ZZ, 'x', default_prec=k + 1)
    x = R.gen()
    S = PowerSeriesRing(ZZ, 'y', default_prec=max(2 * k - 1, 1))
    y = S.gen()
    H_all = 1 / ((1 - x ** 4) * (1 - x ** 12) ** 2 * (1 - x ** 14) * (1 - x ** 18) * (1 - x ** 20) * (1 - x ** 30)) * (
        1 + x ** 6 + x ** 10 + x ** 12 + 3 * x ** 16 + 2 * x ** 18 + 2 * x ** 20
        + 5 * x ** 22 + 4 * x ** 24 + 5 * x ** 26 + 7 * x ** 28 + 6 * x ** 30 + 9 * x ** 32
        + 10 * x ** 34 + 10 * x ** 36 + 12 * x ** 38 + 14 * x ** 40 + 15 * x ** 42 + 16 * x ** 44
        + 18 * x ** 46 + 18 * x ** 48 + 19 * x ** 50 + 21 * x ** 52 + 19 * x ** 54 + 21 * x ** 56
        + 21 * x ** 58 + 19 * x ** 60 + 21 * x ** 62 + 19 * x ** 64 + 18 * x ** 66 + 18 * x ** 68
        + 16 * x ** 70 + 15 * x ** 72 + 14 * x ** 74 + 12 * x ** 76 + 10 * x ** 78 + 10 * x ** 80
        + 9 * x ** 82 + 6 * x ** 84 + 7 * x ** 86 + 5 * x ** 88 + 4 * x ** 90 + 5 * x ** 92
        + 2 * x ** 94 + 2 * x ** 96 + 3 * x ** 98 + x ** 102 + x ** 104 + x ** 108 + x ** 114)
    H_noncusp = 1 / (1 - x ** 4) / (1 - x ** 6) / (1 - x ** 10) / (1 - x ** 12)
    H_E = y ** 12 / (1 - y ** 4) / (1 - y ** 6)
    m1 = H_E[k] * H_E[2 * k - 4]
    m2 = H_E[k - 2] * H_E[2 * k - 2] if k >= 2 else 0
    a, b = H_all[k], H_noncusp[k]
    return (a, m1, m2, a - b - m1 - m2)


def site_dims_sp8(k):
    """(cusp, Ikeda, Miyawaki, other) as _dimension_Sp8Z."""
    table = {8: (1, 1, 0, 0), 10: (1, 1, 0, 0), 12: (2, 1, 1, 0), 14: (3, 2, 1, 0), 16: (7, 2, 2, 3)}
    assert k <= 16
    return table.get(k, (0, 0, 0, 0))


def expected_dims(n, k):
    """{'cusp': .., 'I': .., 'M': .., 'MI': .., 'MII': .., 'other': ..}."""
    if n == 3:
        tot, m1, m2, other = site_dims_sp6(k)
        cusp = m1 + m2 + other
        return {'cusp': cusp, 'I': 0, 'M': m1 + m2, 'MI': m1, 'MII': m2, 'other': other}
    cusp, ik, mi, other = site_dims_sp8(k)
    return {'cusp': cusp, 'I': ik, 'M': mi, 'other': other}


# ---------- the classical forms ----------

_CMF = {}


def cmf_orbits(weight):
    """Labels of the Galois orbits of S_weight(SL_2(Z)), in label order."""
    if weight < 12:
        return []
    return sorted((r['label'] for r in db.mf_newforms.search({'level': 1, 'weight': weight, 'char_order': 1}, ['label'])),
                  key=lambda s: (len(s), s))


def cmf(label):
    """The data of a classical newform orbit: its field K (QQ if rational), the ring basis, the a_p
    as elements of K (p <= maxp of mf_hecke_nf) and the smf_newforms field columns."""
    if label in _CMF:
        return _CMF[label]
    cols = ['label', 'hecke_orbit_code', 'dim', 'nf_label', 'field_poly', 'field_disc', 'field_disc_factorization',
            'field_poly_is_cyclotomic', 'field_poly_is_real_cyclotomic', 'field_poly_root_of_unity',
            'hecke_ring_index', 'hecke_ring_index_factorization', 'hecke_ring_index_proved',
            'hecke_ring_generator_nbound', 'is_cm', 'char_order', 'level']
    f = db.mf_newforms.lucky({'label': label}, cols)
    assert f and f['level'] == 1 and f['char_order'] == 1 and not f['is_cm'], label
    h = db.mf_hecke_nf.lucky({'hecke_orbit_code': f['hecke_orbit_code']})
    poly = PolynomialRing(QQ, 'x')([QQ(c) for c in h['field_poly']])
    if poly.degree() == 1:
        K = QQ
        basis = [QQ(1)]
    else:
        K = NumberField(poly, 'nu')
        nu = K.gen()
        if h['hecke_ring_power_basis']:
            basis = [nu ** i for i in range(poly.degree())]
        else:
            basis = [sum(QQ(c) * nu ** i for i, c in enumerate(num)) / QQ(den)
                     for num, den in zip(h['hecke_ring_numerators'], h['hecke_ring_denominators'])]
    ap = {}
    for p, c in zip(prime_range(h['maxp'] + 1), h['ap']):
        ap[p] = K(sum(QQ(x) * b for x, b in zip(c, basis)))
    assert max(ap) >= TRACE_P, (label, h['maxp'])
    _CMF[label] = {'label': label, 'dim': f['dim'], 'K': K, 'basis': basis, 'ap': ap, 'row': f, 'hnf': h}
    return _CMF[label]


def lift_field(param):
    """(K, the classical form giving K or None): at most one non-rational piece."""
    big = [lab for lab in dict.fromkeys(parse_piece(pc)[1] for pc, _ in param) if lab and cmf(lab)['dim'] > 1]
    if len(big) > 1:
        raise NotImplementedError("two pieces with non-rational fields (the compositum can split): %s" % param)
    return (cmf(big[0])['K'], big[0]) if big else (QQ, None)


def lifts(n, k):
    """[(type, subtype, arthur_parameter)] of degree n and weight k."""
    out = []
    if k % 2:
        return out
    if n == 3:
        for g in cmf_orbits(k):
            for f in cmf_orbits(2 * k - 4):
                out.append(('M', 'I', [[f, 2], ['sym2:' + g, 1]]))
        for g in cmf_orbits(k - 2):
            for f in cmf_orbits(2 * k - 2):
                out.append(('M', 'II', [[f, 2], ['sym2:' + g, 1]]))
    elif n == 4:
        for f in cmf_orbits(2 * k - 4):
            out.append(('I', None, [[f, 4], ['1', 1]]))
        for f in cmf_orbits(2 * k - 2):
            for h in cmf_orbits(2 * k - 6):
                out.append(('M', None, [[f, 2], [h, 2], ['1', 1]]))
    else:
        raise ValueError(n)
    return out


# ---------- the eigenvalues of one lift ----------

def coordinates(x, K, basis):
    """x in K as integral coordinates in the basis (the Hecke ring basis of the classical form)."""
    if K is QQ:
        assert QQ(x).is_integer(), x
        return [int(x)]
    Minv = Matrix(QQ, [list(K(b)) for b in basis]).inverse()
    c = list((Matrix(QQ, [list(K(x))]) * Minv)[0])
    assert all(t.is_integer() for t in c), x
    return [int(t) for t in c]


def trace(x, K):
    return ZZ(x) if K is QQ else ZZ(K(x).trace())


def eigen_data(n, k, param):
    """{'K', 'big', 'lambda': {p: lambda_p} (p < TRACE_P), 'an': [a_1..a_TRACES_N], 'ramanujan': problems}."""
    K, big = lift_field(param)
    labels, mons = spin_monomials(param, n)

    def ap_of(p):
        return {lab: K(cmf(lab)['ap'][p]) for lab in labels}
    lam = {p: hecke_eigenvalue(n, k, labels, mons, p, ap_of(p)) for p in prime_range(TRACE_P)}
    an = dirichlet_coefficients(n, k, labels, mons, TRACES_N, ap_of)
    for p in prime_range(TRACES_N + 1):
        assert an[p - 1] == lam[p], (param, p)
    # the Ramanujan check at every embedding
    problems = []
    embs = [lambda x: CC(x)] if K is QQ else [lambda x, s=s: s(x) for s in K.embeddings(CC)]
    for s in embs:
        for p in prime_range(CC_P):
            problems += ramanujan_check(n, k, labels, mons, p, {lab: complex(s(v)) for lab, v in ap_of(p).items()}, complex(s(lam[p])))
    return {'K': K, 'big': big, 'labels': labels, 'lambda': lam, 'an': an, 'ramanujan': problems}


# ---------- rows ----------

def level1_common(n, k):
    """The character and level columns of a level-1 row of degree n and weight (k, 0)."""
    return {'degree': n, 'family': 'K', 'level': 1, 'weight': [k, 0], 'weight_parity': 1,
            'char_orbit_index': 1, 'char_orbit_label': 'a', 'char_conductor': 1, 'char_order': 1,
            'char_degree': 1, 'char_parity': 1, 'char_is_minimal': True, 'char_is_real': True,
            'char_values': None, 'conrey_indexes': [1], 'prim_orbit_index': 1,
            'level_radical': 1, 'level_primes': [], 'level_is_prime': False, 'level_is_prime_power': False,
            'level_is_square': True, 'level_is_squarefree': True, 'level_is_powerful': True,
            'level_is_prime_square': False, 'Nk2': None, 'analytic_conductor': None}


def make_orbit_code(g, F, N, k, j, i, X):
    # as add_level2_lifts.make_orbit_code and web_newform.encode_hecke_orbit: the degree in bits 0-7
    return g + (ord(F) << 8) + (N << 16) + (k << 32) + (j << 40) + ((i - 1) << 48) + ((X - 1) << 56)


def space_label(n, k):
    return '%d.K.1.%d.0.a' % (n, k)


def field_columns(K, big):
    if big is None:
        return {'dim': 1, 'relative_dim': 1, 'field_poly': [0, 1], 'field_disc': 1, 'field_disc_factorization': [],
                'nf_label': '1.1.1.1', 'field_poly_is_cyclotomic': False, 'field_poly_is_real_cyclotomic': False,
                'field_poly_root_of_unity': 0, 'hecke_ring_index': 1, 'hecke_ring_index_factorization': [],
                'hecke_ring_index_proved': True, 'hecke_ring_generator_nbound': 1}
    r = cmf(big)['row']
    out = {c: r.get(c) for c in ['field_poly', 'field_disc', 'field_disc_factorization', 'nf_label', 'field_poly_is_cyclotomic',
                             'field_poly_is_real_cyclotomic', 'field_poly_root_of_unity', 'hecke_ring_index',
                             'hecke_ring_index_factorization', 'hecke_ring_index_proved', 'hecke_ring_generator_nbound']}
    out['dim'] = out['relative_dim'] = int(K.degree())
    return out


def sort_key(dim, ap):
    # as add_level2_lifts.sort_key
    return [dim] + [float('-inf') if x is None else x for x in ap]


def newform_row(n, k, typ, param, ed, X, cols):
    K = ed['K']
    e = level1_common(n, k)
    e.update(field_columns(K, ed['big']))
    e['space_label'] = space_label(n, k)
    e['hecke_orbit'] = X
    e['label'] = e['space_label'] + '.' + base_26(X)
    e['hecke_orbit_code'] = make_orbit_code(n, 'K', 1, k, 0, 1, X)
    e['aut_rep_type'] = typ
    e[NEW_COLUMN] = param
    e['is_cuspidal'] = True
    e['multiplicity'] = 1
    e['fricke_eigenval'] = 1
    e['atkin_lehner_eigenvals'], e['atkin_lehner_string'] = [], ''
    e['related_objects'] = [CMF_URL + lab.replace('.', '/') for lab in ed['labels']]
    e['embedded_related_objects'] = []
    e['trace_lambda_p'] = [int(trace(ed['lambda'][p], K)) for p in prime_range(TRACE_P)]
    e['trace_display'] = e['trace_lambda_p'][:4]
    e['traces'] = [int(trace(x, K)) for x in ed['an']]
    # twists and CM at level 1, as the degree-2 level-1 lifts
    e.update({'cm_discs': [], 'rm_discs': [], 'self_twist_discs': [], 'is_cm': False, 'is_rm': False,
              'is_self_twist': False, 'self_twist_type': 0, 'inner_twist_count': 1,
              'inner_twists': [[1, 1, 1, 1, 1, 1, 1]], 'has_non_self_twist': 0, 'is_twist_minimal': True,
              'minimal_twist': e['label'], 'analytic_rank_proved': False})
    unknown = set(e) - set(cols)
    assert not unknown or unknown == {NEW_COLUMN}, unknown
    return {c: e.get(c) for c in cols + ([NEW_COLUMN] if NEW_COLUMN not in cols else [])}


def base_26(index):
    # as common_populate.base_26
    res = index - 1
    ret = chr(ord('a') + (res % 26))
    res //= 26
    while res > 0:
        ret = chr(ord('a') + (res % 26)) + ret
        res //= 26
    return ret


def hecke_nf_row(row, ed, cols):
    K, big = ed['K'], ed['big']
    if big is None:
        e = {'field_poly': [0, 1], 'hecke_ring_rank': 1, 'hecke_ring_power_basis': False,
             'hecke_ring_numerators': [[1]], 'hecke_ring_denominators': [1],
             'hecke_ring_inverse_numerators': [[1]], 'hecke_ring_inverse_denominators': [1]}
        basis = [QQ(1)]
    else:
        c = cmf(big)
        h = c['hnf']
        basis = c['basis']
        d = int(K.degree())
        e = {'field_poly': [int(x) for x in h['field_poly']], 'hecke_ring_rank': d}
        if h['hecke_ring_power_basis']:       # as add_missing_hecke_nf.identity_basis
            ident = [[int(i == j) for j in range(d)] for i in range(d)]
            e.update({'hecke_ring_power_basis': False, 'hecke_ring_numerators': ident, 'hecke_ring_inverse_numerators': ident,
                      'hecke_ring_denominators': [1] * d, 'hecke_ring_inverse_denominators': [1] * d})
        else:
            for col in ['hecke_ring_power_basis', 'hecke_ring_numerators', 'hecke_ring_denominators',
                        'hecke_ring_inverse_numerators', 'hecke_ring_inverse_denominators']:
                e[col] = h[col]
    e['hecke_ring_cyclotomic_generator'] = 0
    e['lambda_p'] = [coordinates(ed['lambda'][p], K, basis) for p in prime_range(HNF_P + 1)]
    e['maxp'] = HNF_P
    e['an'] = [coordinates(x, K, basis) for x in ed['an'][:HNF_N]]
    for col in ['level', 'weight', 'degree', 'family', 'char_orbit_index', 'label', 'hecke_orbit_code']:
        e[col] = row[col]
    assert not set(e) - set(cols), set(e) - set(cols)
    return {c: e.get(c) for c in cols}


def hecke_cc_rows(row, h, n, cols):
    """As add_hecke_cc.exact_rows, with w = nk - n(n+1)/2 and no lambda_{p^2}."""
    from smf_lmfdb.db_tables import add_hecke_cc as hcc
    hcc.sage_imports()
    embs = hcc.exact_embeddings(h, row['label'])
    k = row['weight'][0]
    w = degree_w(n, k)
    out = []
    for i, (lab, root, vals, _) in enumerate(embs):
        CCp = root.parent()
        lp = [hcc.pair(vals[p] / CCp(p) ** (QQ(w) / 2)) if p in vals else [None, None] for p in prime_range(CC_P)]
        r = hcc.base_row(row, i + 1, lab, hcc.pair(root), lp, None, True, None)
        assert not set(r) - set(cols), set(r) - set(cols)
        out.append({c: r.get(c) for c in cols})
    return out


def trace_form(rows):
    # as add_level1_scalar.trace_form
    if not rows or any(not r.get('traces') for r in rows):
        return None
    out = []
    for i in range(min(len(r['traces']) for r in rows)):
        xs = [r['traces'][i] for r in rows]
        if any(x is None for x in xs):
            break
        out.append(int(sum((r.get('multiplicity') or 1) * x for r, x in zip(rows, xs))))
    return out or None


def space_row(n, k, forms, cols):
    e = level1_common(n, k)
    e['label'] = space_label(n, k)
    e['hecke_orbit_code'] = make_orbit_code(n, 'K', 1, k, 0, 1, 1)
    d = sum(f['dim'] for f in forms)
    e['cusp_dim'] = e['new_cusp_dim'] = d
    e['old_cusp_dim'] = 0
    e['num_forms'] = len(forms)
    e['traces'] = trace_form(forms)
    e['dims_proved'] = True
    assert not set(e) - set(cols), set(e) - set(cols)
    return {c: e.get(c) for c in cols}


def columns():
    out = {t: [c for c in db['smf_' + t].search_cols if c != 'id']
           for t in ('newspaces', 'newforms', 'hecke_nf', 'hecke_cc', 'hecke_traces', 'hecke_newspace_traces')}
    return out


def weight_rows(n, k, cols, summary):
    exp = expected_dims(n, k)
    built = []
    for typ, sub, param in lifts(n, k):
        ed = eigen_data(n, k, param)
        built.append((typ, sub, param, ed))
    # the counts against the site's dimension formulas
    dims = Counter()
    for typ, sub, param, ed in built:
        d = 1 if ed['K'] is QQ else int(ed['K'].degree())
        dims[typ] += d
        if sub:
            dims[typ + sub] += d
    assert exp['other'] == 0, (n, k, exp)
    assert sum(dims[t] for t in 'IM') == exp['cusp'], (n, k, dict(dims), exp)
    for t in ['I', 'M', 'MI', 'MII']:
        if t in exp:
            assert dims[t] == exp[t], (n, k, t, dict(dims), exp)
    # labels: by type, then (dim, trace_lambda_p)
    keyed = []
    for typ, sub, param, ed in built:
        K = ed['K']
        tl = [int(trace(ed['lambda'][p], K)) for p in prime_range(TRACE_P)]
        keyed.append(([TYPE_ORDER.index(typ)] + sort_key(1 if K is QQ else int(K.degree()), tl), typ, sub, param, ed))
    keyed.sort(key=lambda x: x[0])
    keys = [x[0] for x in keyed]
    assert all(a != b for a, b in zip(keys, keys[1:])), "two orbits with the same type, dimension and traces"
    out = {t: [] for t in cols}
    forms = []
    for X, (_, typ, sub, param, ed) in enumerate(keyed, 1):
        row = newform_row(n, k, typ, param, ed, X, cols['newforms'])
        h = hecke_nf_row(row, ed, cols['hecke_nf'])
        ccrows = hecke_cc_rows(row, h, n, cols['hecke_cc'])
        assert len(ccrows) == row['dim']
        forms.append(row)
        out['newforms'].append(row)
        out['hecke_nf'].append(h)
        out['hecke_cc'] += ccrows
        out['hecke_traces'] += [{'hecke_orbit_code': row['hecke_orbit_code'], 'n': i, 'trace_an': t}
                                for i, t in enumerate(row['traces'], 1)]
        K = ed['K']
        summary.setdefault('forms', {})[row['label']] = {
            'type': typ + ('' if sub is None else ' ' + sub), 'arthur_parameter': param, 'dim': row['dim'],
            'field_poly': row['field_poly'], 'nf_label': row['nf_label'],
            'lambda_2': str(ed['lambda'][2]), 'trace_lambda_2': row['trace_lambda_p'][0],
            'lambda_3': str(ed['lambda'][3]),
            'ramanujan_problems': len(ed['ramanujan']), 'ramanujan_examples': [str(x) for x in ed['ramanujan'][:3]],
            'hecke_cc_rows': len(ccrows), 'hecke_orbit_code': row['hecke_orbit_code']}
    sp = space_row(n, k, forms, cols['newspaces'])
    out['newspaces'].append(sp)
    if sp['traces']:
        out['hecke_newspace_traces'] += [{'hecke_orbit_code': sp['hecke_orbit_code'], 'n': i, 'trace_an': t}
                                         for i, t in enumerate(sp['traces'], 1)]
    summary.setdefault('spaces', {})[sp['label']] = {'cusp_dim': sp['cusp_dim'], 'num_forms': sp['num_forms'],
                                                     'site_dims': exp, 'forms': [f['label'] for f in forms]}
    return out


def zero_space(n, k, cols, summary):
    exp = expected_dims(n, k)
    assert exp['cusp'] == 0, (n, k, exp)
    assert not lifts(n, k), (n, k)
    sp = space_row(n, k, [], cols['newspaces'])
    sp['traces'] = None                    # as the degree-2 level-1 zero spaces
    summary.setdefault('spaces', {})[sp['label']] = {'cusp_dim': 0, 'num_forms': 0, 'site_dims': exp, 'forms': [],
                                                     'source': ZERO_SOURCES[n][k]}
    return sp


# ---------- the legacy eigenvalues ----------

LEGACY = {('Sp6Z', '12_Miyawaki'): (3, 12, 'M'), ('Sp6Z', '14_Miyawaki'): (3, 14, 'M'),
          ('Sp8Z', '8_Ikeda'): (4, 8, 'I'), ('Sp8Z', '10_Ikeda'): (4, 10, 'I'), ('Sp8Z', '12_Ikeda'): (4, 12, 'I'),
          ('Sp8Z', '14_Ikeda'): (4, 14, 'I'), ('Sp8Z', '12_Miyawaki'): (4, 12, 'M'), ('Sp8Z', '14_Miyawaki'): (4, 14, 'M')}


def legacy_compare(rows):
    """{legacy name: {...}}: lambda(2) of smf_ev against ours (the minimal polynomials over Q)."""
    R = PolynomialRing(QQ, 'x')
    Ra = PolynomialRing(QQ, 'a')
    out = {}
    for s in db.smf_samples.search({'degree': {'$in': [3, 4]}}, ['id_link', 'name', 'collection', 'field_poly', 'degree', 'weight']):
        for c in s['collection']:
            key = (c, s['name'])
            if key not in LEGACY:
                continue
            n, k, typ = LEGACY[key]
            ours = [r for r in rows if r['degree'] == n and r['weight'][0] == k and r['aut_rep_type'] == typ]
            name = c + '.' + s['name']
            if len(ours) != 1:
                out[name] = {'status': 'no unique orbit of ours', 'ours': [r['label'] for r in ours]}
                continue
            mine = ours[0]
            ev = db.smf_ev.lucky({'owner_id': int(s['id_link']), 'index': 2}, 'data')
            if ev is None:
                out[name] = {'status': 'no legacy lambda(2)', 'label': mine['label']}
                continue
            f = R(str(s['field_poly']).replace('^', '**'))
            if f.degree() > 1:
                mp_leg = NumberField(f, 'a')(Ra(str(ev).replace('^', '**'))).minpoly()
            else:
                mp_leg = R.gen() - QQ(str(ev))
            mp_ours = mine['_lambda2'].minpoly() if mine['dim'] > 1 else R.gen() - QQ(mine['_lambda2'])
            mp_ours = R(mp_ours)
            scale = None
            for factor in (1, 2 ** 3, 2 ** 6):
                if mp_ours(R.gen() / factor) * factor ** mp_ours.degree() == mp_leg:
                    scale = factor
                    break
            out[name] = {'label': mine['label'], 'legacy': str(ev), 'legacy_field': str(f), 'ours': str(mine['_lambda2']),
                         'ours_minpoly': str(mp_ours), 'legacy_minpoly': str(mp_leg),
                         'status': 'equal' if scale == 1 else ('legacy = %d * ours' % scale if scale else 'MISMATCH')}
    return out


# ---------- the degree-2 check ----------

def check_sk(weights):
    """Our code on the degree-2 Saito-Kurokawa lifts of level 1 against the stored rows."""
    report = {}
    for k in weights:
        for f in cmf_orbits(2 * k - 2):
            param = [[f, 2], ['1', 1]]
            if k % 2:
                continue
            ed = eigen_data(2, k, param)
            K, big = ed['K'], ed['big']
            nf = [r for r in db.smf_newforms.search({'degree': 2, 'family': 'K', 'level': 1, 'weight': [k, 0], 'aut_rep_type': 'P'},
                                                     ['label', 'hecke_orbit_code', 'related_objects', 'trace_lambda_p', 'traces'])
                  if r['related_objects'] == [CMF_URL + f.replace('.', '/')]]
            assert len(nf) == 1, (k, f, nf)
            nf = nf[0]
            h = db.smf_hecke_nf.lucky({'hecke_orbit_code': nf['hecke_orbit_code']}, ['lambda_p', 'an'])
            basis = [QQ(1)] if big is None else cmf(big)['basis']
            mine_lp = [coordinates(ed['lambda'][p], K, basis) for p in prime_range(HNF_P + 1)]
            mine_an = [coordinates(x, K, basis) for x in ed['an'][:HNF_N]]
            tl = [int(trace(ed['lambda'][p], K)) for p in prime_range(TRACE_P)]
            tr = [int(trace(x, K)) for x in ed['an']]
            res = {'trace_lambda_p': tl == [int(x) for x in nf['trace_lambda_p']][:len(tl)],
                   'traces': tr[:len(nf['traces'])] == [int(x) for x in nf['traces']][:len(tr)],
                   'lambda_p': h is not None and [[int(c) for c in v] for v in h['lambda_p']][:len(mine_lp)] == mine_lp,
                   'an': h is not None and [[int(c) for c in v] for v in h['an']][:len(mine_an)] == mine_an,
                   'ramanujan_problems': len(ed['ramanujan'])}
            report[nf['label']] = res
            print('check-sk', nf['label'], f, res, flush=True)
    return report


# ---------- main ----------

def jsonable(x):
    if isinstance(x, (list, tuple)):
        return [jsonable(y) for y in x]
    if isinstance(x, dict):
        return {k: jsonable(v) for k, v in x.items()}
    if x is None or isinstance(x, (bool, str, float)):
        return x
    try:
        return int(x)
    except (TypeError, ValueError):
        return str(x)


def main(datafile=None):
    cols = columns()
    base = datafile or 'smf_deg34'
    rows = {t: [] for t in cols}
    summary = {'normalization': 'T(p) = p^(nk - n(n+1)/2) * coset sum; lambda_p = a_p of the spin L-function of motivic weight nk - n(n+1)/2'}
    lam2 = {}
    for n in (3, 4):
        for k in SCOPE[n]:
            r = weight_rows(n, k, cols, summary)
            for t in cols:
                rows[t] += r[t]
            for f in r['newforms']:
                print(f['label'], f['aut_rep_type'], f['dim'], json.dumps(f[NEW_COLUMN]), 'trace lambda_2', f['trace_lambda_p'][0], flush=True)
        for k in ZERO[n]:
            rows['newspaces'].append(zero_space(n, k, cols, summary))
    # lambda_2 as field elements, for the legacy comparison
    for lab, info in summary['forms'].items():
        lam2[lab] = info['lambda_2']
    tmp = []
    for f in rows['newforms']:
        n, k = f['degree'], f['weight'][0]
        param = f[NEW_COLUMN]
        ed_K, _ = lift_field(param)
        labels, mons = spin_monomials(param, n)
        x = hecke_eigenvalue(n, k, labels, mons, 2, {lab: ed_K(cmf(lab)['ap'][2]) for lab in labels})
        tmp.append(dict(f, _lambda2=x))
    summary['legacy'] = legacy_compare(tmp)
    # nothing of these labels or codes is stored; the new types and column are new
    checks = {}
    for t in ('newspaces', 'newforms', 'hecke_nf', 'hecke_cc'):
        labs = [x['label'] for x in rows[t]]
        assert len(set(labs)) == len(labs), t
        checks['stored rows of smf_%s with these labels' % t] = db['smf_' + t].count({'label': {'$in': labs}})
    for t in ('newspaces', 'newforms', 'hecke_nf'):
        codes = [x['hecke_orbit_code'] for x in rows[t]]
        assert len(set(codes)) == len(codes), t
        checks['stored rows of smf_%s with these hecke_orbit_codes' % t] = db['smf_' + t].count({'hecke_orbit_code': {'$in': codes}})
    for t in ('hecke_traces', 'hecke_newspace_traces', 'hecke_cc'):
        codes = sorted(set(x['hecke_orbit_code'] for x in rows[t]))
        checks['stored rows of smf_%s with these hecke_orbit_codes' % t] = db['smf_' + t].count({'hecke_orbit_code': {'$in': codes}}) if codes else 0
    checks['stored aut_rep_type I or M'] = db.smf_newforms.count({'aut_rep_type': {'$in': ['I', 'M']}})
    checks['stored degree > 2 spaces'] = db.smf_newspaces.count({'degree': {'$gt': 2}})
    checks['column %s exists' % NEW_COLUMN] = NEW_COLUMN in db.smf_newforms.search_cols
    summary['checks'] = checks
    print("checks:", json.dumps(checks), flush=True)
    bad = [k for k, v in checks.items() if v and not k.startswith('column')]
    assert not bad, bad
    counts = {t: len(v) for t, v in rows.items()}
    summary['rows'] = counts
    print("rows to insert:", counts)
    print("legacy:", json.dumps(summary['legacy'], indent=1))
    for t in cols:
        with open('%s_%s.json' % (base, t), 'w') as F:
            json.dump(jsonable(rows[t]), F)
    with open(base + '_summary.json', 'w') as F:
        json.dump(jsonable(summary), F, indent=1)
    print("wrote %s_{%s,summary}.json; dry run (apply_higher_degree.py writes)" % (base, ','.join(cols)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument('--datafile', help="prefix for the output files (default: ./smf_deg34)")
    parser.add_argument('--check-sk', help="degree-2 check on the Saito-Kurokawa lifts of these weights, e.g. 10,12,20")
    a = parser.parse_args()
    if a.check_sk:
        rep = check_sk([int(x) for x in a.check_sk.split(',')])
        bad = {k: v for k, v in rep.items() if not all(v[c] for c in ('trace_lambda_p', 'traces', 'lambda_p', 'an')) or v['ramanujan_problems']}
        print("check-sk: %d orbits, %d with differences or Ramanujan problems: %s" % (len(rep), len(bad), bad))
    else:
        main(a.datafile)
