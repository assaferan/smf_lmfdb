"""
Complete the spaces 2.P.2.k.j.a (Gamma[2] = Gamma_2[2], family P, level 2) from the
Hecke eigenvalues of CovariantsBinarySextics (data/level2_hecke/J_K.json, branch
level2-hecke): the forms of general type (aut_rep_type G, never stored before) and the
cuspidal lifts (P, Y), which were removed from the incomplete spaces on 2026-12-12.

The input, per space S_{j,k}(Gamma[2]) and per S6 = Sp(4,F_2) irreducible s[lam] other
than s[6], lists the Galois orbits of eigenforms of the multiplicity space of s[lam], with
exact eigenvalues lambda_p (odd p < 200), lambda_1(p^2) and lambda(p^2) (p = 3, ..., 13) in
the normalisation of the database (T(p) scaled by p^w, w = 2k+j-3; lambda_p_square = T(p^2)
= T_0 + T_1 + T_2 with T_2(p^2) the scalar p^(w-3); see its README).  A space is loaded
only if every orbit of it has all of these (no partly populated spaces).

For each space this
- takes the stored Eisenstein rows (F, Q) as they are, and checks that they are the
  regeneration of Hecke_Eigenvalues/Gamma2_lifts;
- makes the cuspidal lift rows (P, Y) with Gamma2_lifts, as add_level2_lifts did, and
  checks them against the lift orbits of the input (lambda_p at odd p, lambda_1(p^2),
  lambda(p^2), and the multiplicity = the sum of dim s[lam] over the pieces where the
  eigensystem occurs) and against the rows removed on 2026-12-12 (--removed, the JSON
  backup of that deletion), from which it keeps sato_tate_group;
- makes a G row for every non-lift orbit, stored once with multiplicity the sum of
  dim s[lam] over the pieces where its eigensystem occurs;
- finds the eigensystems of level 1 (gamma2_level1: eigenvalues at the odd primes those of a form
  2.P.1.k.j.a.x of the database, of any type F, Q, P, G), which are old and not stored: each level
  stores only its new eigenforms;
- checks the dimensions: per type, the sum of dim * multiplicity over the eigensystems not of level
  1 is the new_*_dim of the space after the level 1 ones are moved to old_*_dim (gamma2_level1.dims_after;
  the stored new_*_dim may still count them, or not if cleanup_gamma2_level1 has run), and the old
  dimension is then that of the level 1 forms (their s[6] part) plus their multiplicity * dim
  (gamma2_level1.check_old);
- numbers the rows as add_level2_lifts does (types F, Q, P, Y, G, then (dim, trace_lambda_p)),
  over all the eigensystems, level 1 included (old labels: the level 1 ones leave gaps, as the
  rows that cleanup_gamma2_level1 deletes; relabel_by_type numbers the types afresh), and checks
  that no stored row changes its label;
- sets num_forms and traces (the sum of multiplicity * traces) and the dimension columns of the
  space, and makes the smf_hecke_traces and smf_hecke_newspace_traces rows, as fill_trace_tables.py
  does, all from the eigensystems not of level 1.
Spaces already complete in the database are compared and left alone.  Stored rows of level 1 (the
Eisenstein series F, Q of the incomplete spaces) are left out of the plan and reported; --apply
refuses a space that still has some: run cleanup_gamma2_level1 first.

The G rows.  Gamma[2] has no Hecke operator at 2, so every value at p = 2 is NULL: the
entries for p = 2 of trace_lambda_p*, of smf_hecke_nf.lambda_p*, and the Dirichlet
coefficients a_n at even n ('NULL' in smf_hecke_nf.an, as for the paramodular forms at
the primes dividing the level).  smf_newforms has lambda_p for p < 200 and the square types
for p <= 13 (as the level-2 lifts); smf_hecke_nf has lambda_p for p <= --hnf-maxp (97 as
every stored row, or 199), the square types for p <= 13, and a_n for n <= hnf_maxp + 1.
The Dirichlet coefficients are those of the spin L-function, Euler factor
1 - l t + (p l_1 + p^w + p^(w-2)) t^2 - p^w l t^3 + p^(2w) t^4.  No Atkin-Lehner operator
acts: atkin_lehner_eigenvals [], atkin_lehner_string '', fricke_eigenval NULL.  The Hecke
field is the polredabs field of the input (checked), unless the input could only reduce it with polredbest
(field_reduction 'polredbest ...': its discriminant is too large to factor): then field_poly is that polynomial
and field_disc, nf_label and the index of the Hecke ring are NULL, as in add_level1_cbs; the Hecke ring is the order generated
by all the stored eigenvalues, in a basis starting with 1 (fix_hecke_ring_basis.reduced_basis),
with its index in the maximal order and hecke_ring_generator_nbound (the least n such that
lambda_m, m <= n, generate it, with lambda_m = lambda_p for m = p, lambda(p^2) for m = p^2;
NULL if these never do).  sato_tate_group is USp(4) (w.4.A.1.1a) unless some lambda_p vanishes
(then NULL, reported).

Output (PREFIX = --datafile): PREFIX_newforms.json, PREFIX_hecke_nf.json,
PREFIX_hecke_traces.json, PREFIX_newspace_traces.json (rows to insert),
PREFIX_newspaces_update.txt (update_from_file, keyed by id), PREFIX_summary.json and a report
on stdout.

Usage (from the lmfdb root):
    sage -python -m smf_lmfdb.db_tables.add_gamma2_forms --data DIR [--datafile PREFIX] [--spaces 2.P.2.10.0.a,...]
        [--removed backup_newforms.json] [--hnf-maxp 97]                         # dry run, reads only
    ... --apply                                                                 # write (needs editor access)

--apply re-runs every check, saves the stored rows of the spaces to PREFIX_backup.json,
inserts the new rows, updates smf_newspaces with update_from_file (undo: reload_revert),
and reads everything back.  To undo the inserts, delete the rows of PREFIX_newforms.json and
PREFIX_hecke_nf.json by label and the trace rows by hecke_orbit_code.
"""
import argparse
import glob
import json
import os
import sys
from collections import Counter, defaultdict

from sage.all import NumberField, PolynomialRing, QQ, ZZ, Matrix, pari, prime_range, vector

from lmfdb import db
from smf_lmfdb.db_tables.common_populate import (
    MAX_P, MAX_P_SQUARE, base_26, common_entry_values, entry_add_common_columns, make_space_label)
from smf_lmfdb.db_tables.fix_sk_traces import write_update_file
from smf_lmfdb.db_tables.fix_sk_invalid_lifts import jsonable
from smf_lmfdb.db_tables.fix_hecke_ring_basis import reduced_basis, as_cols
from smf_lmfdb.db_tables.add_level2_lifts import (
    full_row, full_ev, make_orbit_code, sort_key, differing)
from smf_lmfdb.Hecke_Eigenvalues.Gamma2_lifts import (
    LEVEL, TYPE_ORDER, eigensystems, lift_data, sources, field_columns, polredabs)
from smf_lmfdb.db_tables.add_level1_cbs import ring_closure as closure
from smf_lmfdb.db_tables.gamma2_level1 import (
    DIM_COLUMNS, TYPE_COLS, level1_forms, match_level1, assert_distinct, dims_after, check_old, space_traces)

HECKE_TYPES = ['lambda_p', 'lambda_p_square', 'lambda_p_square_0', 'lambda_p_square_1', 'lambda_p_square_2']
PRIMES = prime_range(MAX_P + 1)                  # 2, ..., 199
SQ_PRIMES = prime_range(MAX_P_SQUARE + 1)        # 2, ..., 13
NUM_COEFFS = MAX_P + 1                           # length of smf_newforms.traces (200)
TRACE_COLS = ['hecke_orbit_code', 'n', 'trace_an']
# smf_newforms columns that the removed lift rows have and the regeneration does not make
KEEP_FROM_REMOVED = ['sato_tate_group']


# ---------------------------------------------------------------- the input

def load_space(fname):
    d = json.load(open(fname))
    return d


def complete(d):
    """[] if every orbit has lambda_p for all odd p < 200 and both square types for 3 <= p <= 13."""
    missing = []
    for lam, P in d['pieces'].items():
        for o in P['orbits']:
            ps = [p for p in PRIMES if p > 2 and str(p) not in o['eigenvalues']]
            sq = [p for p in SQ_PRIMES if p > 2 and (str(p * p) not in o.get('eigenvalues_T1', {})
                                                     or str(p * p) not in o.get('eigenvalues_Tp2', {}))]
            if ps or sq:
                missing.append("s[%s] orbit %d: lambda_p missing at %d primes, squares at %s"
                               % (lam, o['index'], len(ps), sq))
    return missing


class Orbit:
    """One Galois orbit of the input: its field K (a root a), and its eigenvalues in K."""
    def __init__(self, d, lam, irrep_dim, o):
        self.k, self.j, self.w = d['k'], d['j'], d['w']
        self.lam, self.irrep_dim, self.o = lam, irrep_dim, o
        self.index, self.degree, self.is_lift = o['index'], o['degree'], o['is_lift']
        assert o['lmfdb_multiplicity'] == irrep_dim, (lam, o['index'])
        poly = [QQ(c) for c in o['field']]
        x = PolynomialRing(QQ, 'x').gen()
        f = sum(c * x**i for i, c in enumerate(poly))
        assert f.degree() == self.degree and f.is_irreducible(), (lam, o['index'])
        if self.degree == 1:
            self.K = QQ
            self.root = -poly[0] / poly[1]
            self.elt = lambda c: QQ(c[0])
        else:
            assert all(c in ZZ for c in poly) and poly[-1] == 1
            self.K = NumberField(f, 'a')
            a = self.K.gen()
            self.elt = lambda c: sum(QQ(ci) * a**i for i, ci in enumerate(c))
        self.lp = {p: self.elt(o['eigenvalues'][str(p)]) for p in PRIMES if p > 2}
        self.l1 = {p: self.elt(o['eigenvalues_T1'][str(p * p)]) for p in SQ_PRIMES if p > 2}
        self.lsq = {p: self.elt(o['eigenvalues_Tp2'][str(p * p)]) for p in SQ_PRIMES if p > 2}

    def check(self):
        """Integrality, and lambda(p^2) = lambda_p^2 - p lambda_1(p^2) - (p^w + p^(w-1) + p^(w-2))."""
        w = self.w
        for p in self.lsq:
            assert self.lsq[p] == self.lp[p]**2 - p * self.l1[p] - (p**w + p**(w - 1) + p**(w - 2)), \
                "s[%s] orbit %d: lambda(%d^2) is not lambda_p^2 - p lambda_1 - ..." % (self.lam, self.index, p)
        for x in list(self.lp.values()) + list(self.l1.values()):
            assert (x in ZZ) if self.K is QQ else x.is_integral(), "s[%s] orbit %d: not integral" % (self.lam, self.index)

    def tr(self, x):
        return ZZ(x) if self.K is QQ else ZZ(self.K(x).trace())

    def eigen(self, p):
        """{hecke type: value} at an odd p (square types only for p <= 13)."""
        ev = {'lambda_p': self.lp[p]}
        if p in self.lsq:
            l2 = QQ(p)**(self.w - 3)
            ev.update({'lambda_p_square': self.lsq[p], 'lambda_p_square_1': self.l1[p],
                       'lambda_p_square_2': l2, 'lambda_p_square_0': self.lsq[p] - self.l1[p] - l2})
        return ev

    def euler(self, p):
        """[a1, a2, a3, a4]: the spin Euler factor 1 - a1 t + a2 t^2 - a3 t^3 + a4 t^4."""
        w, l = self.w, self.lp[p]
        a2 = p * self.l1[p] + p**w + p**(w - 2) if p in self.l1 else None
        return [l, a2, p**w * l, p**(2 * w)]

    def dirichlet(self, length):
        """a_n, n <= length, in K (None at even n)."""
        local = {}
        for p in prime_range(3, length + 1):
            a1, a2, a3, a4 = self.euler(p)
            b = [self.K(1), a1]
            e = 1
            while p**(e + 1) <= length:
                assert a2 is not None, p
                e += 1
                b.append(a1 * b[-1] - a2 * b[-2] + (a3 * b[-3] if e >= 3 else 0) - (a4 * b[-4] if e >= 4 else 0))
            local[p] = b
        an = []
        for n in range(1, length + 1):
            if n % 2 == 0:
                an.append(None)
                continue
            x = self.K(1)
            for p, e in ZZ(n).factor():
                x *= local[p][e]
            an.append(x)
        return an

    def key(self):
        """The eigensystem, up to Galois conjugacy (for orbits that occur in several pieces)."""
        return (self.degree, tuple(self.tr(self.lp[p]**i) for p in PRIMES[1:] for i in range(1, self.degree + 1)))


# ---------------------------------------------------------------- the G rows

def ring_closure(K, elts):
    """The Z-basis (rows, power-basis coordinates) of the ring generated by 1 and the integral
    elements elts: the Z-span, closed under products of basis elements (as recompute_hecke_rings
    in omf5_data; Sage's K.order enumerates all monomials in the generators)."""
    d = K.degree()
    O = K.maximal_order()
    OB = Matrix(QQ, [list(K(b)) for b in O.basis()])
    OBinv = OB.inverse()
    def ocoords(x):
        v = vector(QQ, list(K(x))) * OBinv
        assert all(c in ZZ for c in v), "%s is not integral" % x
        return v.change_ring(ZZ)
    def hnf(vs):
        M = Matrix(ZZ, vs).echelon_form()
        return [r for r in M.rows() if r]
    def elt(v):
        return K(vector(QQ, v) * OB)
    M = hnf([ocoords(K(1))] + [ocoords(x) for x in elts])
    while True:
        new = hnf(M + [ocoords(elt(u) * elt(v)) for i, u in enumerate(M) for v in M[i:]])
        if new == M:
            break
        M = new
    if len(M) < d:
        return None, None
    index = abs(Matrix(ZZ, M).det())
    return Matrix(QQ, M) * OB, ZZ(index)


def hecke_ring(K, gens):
    """(basis of the order generated by the elements gens (list of (m, x) by m) in the power basis,
    its index in the maximal order, nbound: the least m whose prefix generates it, or None)."""
    B, index = ring_closure(K, [x for _, x in gens])
    assert B is not None, "the eigenvalues do not span the field"
    nbound = None
    for t, (m, _) in enumerate(gens):
        Bm, im = ring_closure(K, [x for _, x in gens[:t + 1]])
        if im is not None and im == index:
            nbound = m
            break
    return B, index, nbound


def big_hecke_ring(K, gens):
    """For a field whose discriminant is not factored (polredbest): (basis of the order generated by gens in
    the power basis, nbound), by closure without the maximal order (as add_level1_cbs.ring_data)."""
    gens = [(m, K(x)) for m, x in gens]
    H = closure(K, [x for _, x in gens])
    assert len(H) == K.degree(), "the eigenvalues do not span the field"
    nbound, M, used = None, closure(K, []), []
    for m, x in gens:
        if M == H:
            break
        used.append(x)
        M = closure(K, used, M)
        nbound = m
    if M != H:
        nbound = None
    return Matrix(QQ, H), nbound


def g_rows(k, j, orbits, mult, hnf_maxp):
    """The smf_newforms fields and smf_hecke_nf fields of one non-lift eigensystem."""
    o = orbits[0]
    w = o.w
    ps = [p for p in PRIMES]
    sqps = [p for p in SQ_PRIMES]
    row = {}
    hps = prime_range(hnf_maxp + 1)
    vals = {ht: [(p, o.eigen(p)[ht]) for p in (hps if ht == 'lambda_p' else sqps) if p > 2] for ht in HECKE_TYPES}
    if o.K is not QQ:
        gens = sorted([(p, x) for p, x in vals['lambda_p']] + [(p * p, x) for p, x in vals['lambda_p_square']],
                      key=lambda t: t[0])
        extra = [(10**9, x) for ht in HECKE_TYPES[2:] for _, x in vals[ht]]
    # a field the input could only reduce with polredbest (its discriminant is too large to factor) keeps
    # that polynomial, with field_disc, nf_label and the index of the Hecke ring NULL (as add_level1_cbs)
    big = o.K is not QQ and o.o.get('field_reduction', '').startswith('polredbest')
    if o.K is QQ:
        row.update({'dim': 1, 'relative_dim': 1, 'field_poly': [0, 1], 'is_polredabs': True, 'nf_label': '1.1.1.1',
                    'field_disc': 1, 'field_disc_factorization': [], 'field_poly_is_cyclotomic': False,
                    'field_poly_root_of_unity': 0, 'field_poly_is_real_cyclotomic': False,
                    'hecke_ring_index': 1, 'hecke_ring_index_proved': True, 'hecke_ring_index_factorization': [],
                    'hecke_ring_generator_nbound': 1})
    elif big:
        poly = [int(c) for c in o.K.defining_polynomial().list()]
        row.update({'dim': o.degree, 'relative_dim': o.degree, 'field_poly': poly, 'is_polredabs': None, 'nf_label': None,
                    'field_disc': None, 'field_disc_factorization': None, 'field_poly_is_cyclotomic': False,
                    'field_poly_root_of_unity': 0, 'field_poly_is_real_cyclotomic': False})
    else:
        poly = [int(c) for c in o.K.defining_polynomial().list()]
        red = polredabs(o.K.defining_polynomial())[0]
        assert red == poly, "s[%s] orbit %d: the field is not polredabs (%s)" % (o.lam, o.index, red)
        row.update(field_columns(o.K))
    tr = {}
    for ht in HECKE_TYPES:
        pl = ps if ht == 'lambda_p' else sqps
        tr['trace_' + ht] = [None if p == 2 else o.tr(o.eigen(p)[ht]) for p in pl]
    an = o.dirichlet(NUM_COEFFS)
    tr['traces'] = [None if x is None else o.tr(x) for x in an]
    row.update(tr)
    row['related_objects'] = []
    row['is_cuspidal'] = True
    row['aut_rep_type'] = 'G'
    zeros = [p for p in o.lp if o.lp[p] == 0]
    row['sato_tate_group'] = None if zeros else '%d.4.A.1.1a' % w
    # smf_hecke_nf
    ev = {'maxp': hnf_maxp, 'maxp_square': MAX_P_SQUARE, 'field_poly': row['field_poly'],
          'hecke_ring_cyclotomic_generator': 0, 'hecke_ring_rank': o.degree, 'hecke_ring_character_values': None}
    an_h = an[:hnf_maxp + 1]
    if o.K is QQ:
        ev['hecke_ring_power_basis'] = True
        coords = lambda x: [int(ZZ(x))]
    else:
        if big:
            B, nbound = big_hecke_ring(o.K, gens + extra)
            index = None
        else:
            B, index, nbound = hecke_ring(o.K, gens + extra)
        T = reduced_basis(B, [vector(QQ, list(x)) for _, x in vals['lambda_p']])
        Tinv = T.inverse()
        def coords(x):
            c = vector(QQ, list(o.K(x))) * Tinv
            assert all(t in ZZ for t in c), "non-integral coordinates %s" % c
            return [int(t) for t in c]
        ev['hecke_ring_power_basis'] = False
        ev['hecke_ring_numerators'], ev['hecke_ring_denominators'] = as_cols(T)
        ev['hecke_ring_inverse_numerators'], ev['hecke_ring_inverse_denominators'] = as_cols(Tinv)
        row['hecke_ring_index'] = None if big else int(index)
        row['hecke_ring_index_factorization'] = None if big else [[int(p), int(e)] for p, e in index.factor()]
        row['hecke_ring_index_proved'] = not big
        row['hecke_ring_generator_nbound'] = None if nbound is None or nbound >= 10**9 else int(nbound)
    for ht in HECKE_TYPES:
        ev[ht] = ['NULL'] + [coords(x) for _, x in vals[ht]]
    ev['an'] = ['NULL' if x is None else coords(x) for x in an_h]
    return row, ev, zeros


# ---------------------------------------------------------------- comparisons

LEVEL_COLS = ['level_is_powerful', 'level_is_prime_square']


def as_ints(x):
    """A row of a JSON backup (numeric columns as strings) with the integers as int."""
    if isinstance(x, dict):
        return {k: as_ints(v) for k, v in x.items()}
    if isinstance(x, list):
        return [as_ints(v) for v in x]
    if isinstance(x, str) and x.lstrip('-').isdigit():
        return int(x)
    return x

def lift_signature(o):
    """Traces of the input orbit that a lift row must reproduce (odd p only)."""
    t = {}
    for ht in HECKE_TYPES:
        pl = PRIMES if ht == 'lambda_p' else SQ_PRIMES
        t[ht] = tuple(None if p == 2 else o.tr(o.eigen(p)[ht]) for p in pl)
    return t


def row_signature(r):
    t = {}
    for ht in HECKE_TYPES:
        pl = PRIMES if ht == 'lambda_p' else SQ_PRIMES
        v = r['trace_' + ht]
        t[ht] = tuple(None if p == 2 else ZZ(v[i]) for i, p in enumerate(pl))
    return t


def odd_traces_agree(row_traces, orbit_an):
    """the Dirichlet coefficients at odd n of a lift row and of the input orbit (checks Orbit.dirichlet)."""
    return all(row_traces[n - 1] in (None, 'NULL') or ZZ(row_traces[n - 1]) == x
               for n, x in enumerate(orbit_an, 1) if x is not None)


# ---------------------------------------------------------------- one space

def plan_space(d, s, stored, hnf, removed, nf_cols, hnf_cols, hnf_maxp):
    k, j = d['k'], d['j']
    lab = s['label']
    rep = {'space': lab, 'j': j, 'k': k, 'w': d['w'], 'notes': []}
    # the input orbits
    orbits = []
    for lam, P in d['pieces'].items():
        assert sum(o['degree'] for o in P['orbits']) == P['m'], (lab, lam)
        for o in P['orbits']:
            orb = Orbit(d, lam, P['irrep_dim'], o)
            orb.check()
            orbits.append(orb)
    # eigensystems occurring in several pieces: one row, multiplicity the sum
    groups = defaultdict(list)
    for o in orbits:
        groups[(o.is_lift, o.key())].append(o)
    # the stored rows
    by_type = defaultdict(list)
    for r in stored:
        by_type[r['aut_rep_type']].append(r)
    assert not by_type.get('G'), "%s has G rows" % lab
    # all the eigensystems: lifts (Gamma2_lifts) and G (input)
    gen = []
    E = eigensystems(k, j)
    for typ, mult, data in E:
        for fields, ev in lift_data(k, j, data):
            gen.append({'typ': typ, 'mult': mult, 'fields': fields, 'ev': ev, 'src': sources(data)})
    zeros_rep = []
    for (is_lift, _), os in groups.items():
        if is_lift:
            continue
        mult = sum(o.irrep_dim for o in os)
        fields, ev, zeros = g_rows(k, j, os, mult, hnf_maxp)
        if zeros:
            zeros_rep.append(("s[%s] orbit %d" % (os[0].lam, os[0].index), zeros))
        gen.append({'typ': 'G', 'mult': mult, 'fields': fields, 'ev': ev, 'src': None,
                    'pieces': ["s[%s]#%d" % (o.lam, o.index) for o in os]})
    # the eigensystems of level 1
    L1 = level1_forms(k, j)
    for g in gen:
        name = g.get('pieces') or g.get('src')
        m = match_level1(g['fields']['trace_lambda_p'], g['fields']['dim'], g['typ'], L1, '%s %s %s' % (lab, g['typ'], name))
        g['level1'] = m['label'] if m else None
    assert_distinct([(id(g), g['level1']) for g in gen if g['level1']], lab)
    # dimensions: all the eigensystems, and those not of level 1
    sums, sums_new, contrib = Counter(), Counter(), Counter()
    for g in gen:
        sums[g['typ']] += g['fields']['dim'] * g['mult']
        if g['level1']:
            contrib[g['typ']] += g['fields']['dim'] * g['mult']
        else:
            sums_new[g['typ']] += g['fields']['dim'] * g['mult']
    moved = {}
    for t, (cn, _, _) in TYPE_COLS.items():
        st = s.get(cn) or 0
        assert sums_new.get(t, 0) <= st <= sums.get(t, 0), "%s: %s = %s, the eigensystems give %s (%s not of level 1)" % (
            lab, cn, st, sums.get(t, 0), sums_new.get(t, 0))
        moved[t] = st - sums_new.get(t, 0)
    after = dims_after(s, moved)
    old_check = check_old(after, L1, contrib)
    assert all(a == b for a, b in old_check.values()), "%s: old dimensions %s (after, expected)" % (lab, old_check)
    rep['dims'] = {t: int(v) for t, v in sums_new.items()}
    rep['dims_level1'] = {t: int(v) for t, v in contrib.items()}
    rep['space_dims_before'] = {c: s.get(c) for c in DIM_COLUMNS}
    rep['space_dims_after'] = after
    rep['old_dims_check'] = old_check
    rep['level1_forms'] = [f['label'] for f in L1]
    # the level 1 forms with no eigensystem outside s[6] here (reported: a level 1 form whose list is
    # too short to match would show here)
    rep['level1_unmatched'] = sorted({f['label'] for f in L1} - {g['level1'] for g in gen if g['level1']})
    # the lift orbits of the input against the Gamma2_lifts rows
    lift_check = []
    lifts_gen = [g for g in gen if g['typ'] in 'PY']
    for (is_lift, _), os in groups.items():
        if not is_lift:
            continue
        sig = lift_signature(os[0])
        match = [g for g in lifts_gen if row_signature(g['fields']) == sig]
        mult = sum(o.irrep_dim for o in os)
        an_ok = bool(match) and odd_traces_agree(match[0]['fields']['traces'],
                                                 [None if x is None else os[0].tr(x) for x in os[0].dirichlet(NUM_COEFFS)])
        ok = len(match) == 1 and match[0]['mult'] == mult and an_ok
        lift_check.append({'pieces': ["s[%s]#%d" % (o.lam, o.index) for o in os], 'lift': os[0].o.get('lift'),
                           'matches': [list(g['src'] or []) for g in match], 'mult_input': mult,
                           'mult_rows': [g['mult'] for g in match], 'dirichlet_odd_n_agree': an_ok, 'ok': ok})
        assert ok, "%s: input lift %s does not match the Gamma2_lifts rows: %s" % (lab, lift_check[-1]['pieces'], lift_check[-1])
    unmatched = [g['src'] for g in lifts_gen if not any(g['src'] and list(g['src']) in c['matches'] for c in lift_check)]
    assert not unmatched, "%s: Gamma2_lifts rows with no input orbit: %s" % (lab, unmatched)
    rep['lift_check'] = lift_check
    # numbering
    gen.sort(key=lambda g: [TYPE_ORDER.index(g['typ'])] + sort_key(g['fields']['dim'], g['fields']['trace_lambda_p']))
    keys = [[TYPE_ORDER.index(g['typ'])] + sort_key(g['fields']['dim'], g['fields']['trace_lambda_p']) for g in gen]
    assert all(a != b for a, b in zip(keys, keys[1:])), "%s: two eigensystems have the same sort key" % lab
    new_rows, new_evs, compared = [], [], []
    stored_by_key = {(r['aut_rep_type'], tuple(r.get('related_objects') or [])): r for r in stored}
    assert len(stored_by_key) == len(stored), lab
    matched = set()
    level1_rep, stored_level1 = [], []
    for i, g in enumerate(gen, 1):
        row = full_row(k, j, g['fields'], i, g['mult'], nf_cols)
        if g['level1']:
            # old: not stored (its label is left as a gap)
            key = (g['typ'], tuple(row['related_objects'] or []))
            old = stored_by_key.get(key)
            if old is not None:
                matched.add(key)
                assert old['label'] == row['label'], "%s: the stored %s would be %s" % (lab, old['label'], row['label'])
                stored_level1.append(old)
            level1_rep.append({'label': row['label'], 'type': g['typ'], 'dim': row['dim'], 'multiplicity': g['mult'],
                               'level1': g['level1'], 'pieces': g.get('pieces'), 'related_objects': row['related_objects'],
                               'stored': old is not None})
            continue
        if g['typ'] == 'G':
            row['atkin_lehner_eigenvals'] = []
            row['atkin_lehner_string'] = ''
            row['fricke_eigenval'] = None
        # columns of the level that the populate code does not set
        for c in LEVEL_COLS:
            row[c] = s[c]
        if g['typ'] == 'Y' and row.get('sato_tate_group') is None and not any(
                db.mf_newforms.lucky({'label': '.'.join(u.split('/')[-4:])}, 'is_cm') for u in row['related_objects']):
            # as the stored Yoshida lifts (none of the classical forms has CM): SU(2) x SU(2)
            row['sato_tate_group'] = '%d.4.B.1.1a' % d['w']
        key = (g['typ'], tuple(row['related_objects'] or []))
        old = stored_by_key.get(key)
        if old is not None:
            # a stored row (F, Q, or a lift of a complete space): it must be this row, with its label
            matched.add(key)
            dif = differing(old, row, nf_cols)
            assert old['label'] == row['label'], "%s: the stored %s would become %s" % (lab, old['label'], row['label'])
            h = hnf.get(old['hecke_orbit_code'])
            dh = differing(h, full_ev(k, j, g['ev'], row, hnf_cols), hnf_cols) if (h is not None and g['ev'] is not None) else []
            compared.append({'label': old['label'], 'type': g['typ'], 'mult': g['mult'],
                             'stored_mult': old.get('multiplicity'), 'differing_columns': dif,
                             'differing_hecke_nf_columns': dh})
            continue
        if g['typ'] in 'PY':
            rem = removed.get((lab,) + key)
            if rem is not None:
                dif = [c for c in differing(as_ints(rem), row, nf_cols) if c not in KEEP_FROM_REMOVED]
                g['removed'] = {'label': rem['label'], 'differing_columns': dif}
                for c in KEEP_FROM_REMOVED:
                    if row.get(c) is None and rem.get(c) is not None:
                        row[c] = rem[c]
            else:
                g['removed'] = None
        new_rows.append({'row': row, 'g': g})
        if g['ev'] is not None:
            new_evs.append(full_ev(k, j, g['ev'], row, hnf_cols))
    missing = set(stored_by_key) - matched
    assert not missing, "%s: stored rows that are not regenerated: %s" % (lab, [stored_by_key[m]['label'] for m in missing])
    rep['stored_rows_compared'] = compared
    rep['new_rows'] = [{'label': x['row']['label'], 'type': x['g']['typ'], 'dim': x['row']['dim'],
                        'multiplicity': x['g']['mult'], 'field_poly': x['row']['field_poly'],
                        'pieces': x['g'].get('pieces'), 'related_objects': x['row']['related_objects'],
                        'removed_row': x['g'].get('removed'), 'hecke_ring_index': x['row'].get('hecke_ring_index'),
                        'nbound': x['row'].get('hecke_ring_generator_nbound'),
                        'sato_tate_group': x['row'].get('sato_tate_group'),
                        'trace_lambda_p_3_5_7': x['row']['trace_lambda_p'][1:4]} for x in new_rows]
    rep['lambda_p_zero'] = zeros_rep
    rep['level1'] = level1_rep
    rep['stored_level1_rows'] = [r['label'] for r in stored_level1]
    drop = {r['label'] for r in stored_level1}
    rows = [r for r in stored if r['label'] not in drop] + [x['row'] for x in new_rows]
    return rep, [x['row'] for x in new_rows], new_evs, rows


def form_trace_rows(row):
    return [{'hecke_orbit_code': row['hecke_orbit_code'], 'n': n, 'trace_an': int(x)}
            for n, x in enumerate(row['traces'], 1) if x is not None and x != 'NULL']


# ---------------------------------------------------------------- main

def main(data, datafile, spaces=None, removed_file=None, hnf_maxp=97, apply=False):
    base = datafile
    nf_cols = sorted(c for c in db.smf_newforms.search_cols if c != 'id') + ['id']
    hnf_cols = sorted(c for c in db.smf_hecke_nf.search_cols if c != 'id')
    removed = {}
    if removed_file:
        for r in json.load(open(removed_file)):
            removed[(r['space_label'], r['aut_rep_type'], tuple(r.get('related_objects') or []))] = r
    files = sorted(glob.glob(os.path.join(data, '*_*.json')))
    summary, all_new, all_evs, upd_spaces, nst_rows, ht_rows = [], [], [], [], [], []
    skipped = []
    for fname in files:
        d = load_space(fname)
        k, j = d['k'], d['j']
        lab = '2.P.%d.%d.%d.a' % (LEVEL, k, j)
        if spaces and lab not in spaces:
            continue
        miss = complete(d)
        if miss:
            skipped.append((lab, 'incomplete input: %d orbits lack values (%s ...)' % (len(miss), miss[0])))
            continue
        s = db.smf_newspaces.lucky({'label': lab}, projection=3)
        stored = list(db.smf_newforms.search({'space_label': lab}, nf_cols))
        codes = [r['hecke_orbit_code'] for r in stored]
        hnf = {h['hecke_orbit_code']: h for h in db.smf_hecke_nf.search({'hecke_orbit_code': {'$in': codes}}, ['id'] + hnf_cols)}
        try:
            rep, new_rows, new_evs, rows = plan_space(d, s, stored, hnf, removed, nf_cols, hnf_cols, hnf_maxp)
        except (AssertionError, ValueError) as err:
            skipped.append((lab, repr(err)))
            continue
        num_forms, traces = space_traces(rows)
        kept = [r for r in stored if r['label'] not in set(rep['stored_level1_rows'])]
        stored_tot = sum((r.get('dim') or 0) * (r.get('multiplicity') or 1) for r in kept if r['aut_rep_type'] in 'GPY')
        was_complete = stored_tot == rep['space_dims_after']['new_cusp_dim'] and s.get('num_forms') == len(stored) \
            and not rep['stored_level1_rows'] and rep['space_dims_after'] == rep['space_dims_before']
        rep['was_complete'] = was_complete
        rep['stored'] = {'num_forms': s.get('num_forms'), 'rows': sorted(r['label'] + ':' + r['aut_rep_type'] for r in stored),
                         'smf_hecke_traces': db.smf_hecke_traces.count({'hecke_orbit_code': {'$in': codes}}) if codes else 0,
                         'smf_hecke_newspace_traces': db.smf_hecke_newspace_traces.count({'hecke_orbit_code': s['hecke_orbit_code']})}
        nst = [{'hecke_orbit_code': s['hecke_orbit_code'], 'n': n, 'trace_an': x} for n, x in enumerate(traces, 1) if x is not None]
        if was_complete:
            # compare only
            assert not new_rows, "%s is complete but would get new rows" % lab
            rep['space_traces_equal'] = (s.get('traces') == traces)
            stored_nst = {(r['n']): r['trace_an'] for r in db.smf_hecke_newspace_traces.search({'hecke_orbit_code': s['hecke_orbit_code']}, TRACE_COLS)}
            rep['newspace_trace_rows_equal'] = stored_nst == {r['n']: r['trace_an'] for r in nst}
            rep['action'] = 'none (already complete)'
        else:
            assert s.get('num_forms') is None or s.get('num_forms') == len(stored), lab
            assert rep['stored']['smf_hecke_newspace_traces'] == 0, lab
            all_new += new_rows
            all_evs += new_evs
            for r in new_rows:
                ht_rows += form_trace_rows(r)
            nst_rows += nst
            upd = {'id': s['id'], 'num_forms': num_forms, 'traces': traces}
            upd.update(rep['space_dims_after'])
            upd_spaces.append(upd)
            changed = {c: [rep['space_dims_before'][c], v] for c, v in rep['space_dims_after'].items() if rep['space_dims_before'][c] != v}
            rep['action'] = 'insert %d smf_newforms (%s), %d smf_hecke_nf, %d smf_hecke_traces, %d smf_hecke_newspace_traces; ' \
                            'update smf_newspaces num_forms %s -> %d, traces NULL -> %d entries (%d NULL), dims %s; ' \
                            'level 1 eigensystems left out: %s; stored level 1 rows (cleanup_gamma2_level1): %s' % (
                                len(new_rows), dict(Counter(r['aut_rep_type'] for r in new_rows)), len(new_evs),
                                sum(len(form_trace_rows(r)) for r in new_rows), len(nst), s.get('num_forms'), num_forms,
                                len(traces), sum(1 for x in traces if x is None), changed or 'unchanged',
                                [(x['label'], x['type'], x['multiplicity'], x['level1']) for x in rep['level1']],
                                rep['stored_level1_rows'] or 'none') + '; level 1 forms not matched: %s' % (rep['level1_unmatched'] or 'none')
        summary.append(rep)
        sys.stderr.write("%s: %s\n" % (lab, rep['action']))
    # report
    print("spaces planned: %d (%d to complete, %d already complete); left alone: %d"
          % (len(summary), sum(1 for r in summary if not r['was_complete']), sum(1 for r in summary if r['was_complete']), len(skipped)))
    for x in skipped:
        print("   left alone:", x)
    print("new rows: smf_newforms %d %s, smf_hecke_nf %d, smf_hecke_traces %d, smf_hecke_newspace_traces %d; smf_newspaces updates %d"
          % (len(all_new), dict(Counter(r['aut_rep_type'] for r in all_new)), len(all_evs), len(ht_rows), len(nst_rows), len(upd_spaces)))
    labels = [r['label'] for r in all_new]
    codes = [r['hecke_orbit_code'] for r in all_new]
    assert len(set(labels)) == len(labels) and len(set(codes)) == len(codes)
    clash = db.smf_newforms.count({'$or': [{'label': {'$in': labels}}, {'hecke_orbit_code': {'$in': codes}}]}) if labels else 0
    clash_h = db.smf_hecke_nf.count({'$or': [{'label': {'$in': labels}}, {'hecke_orbit_code': {'$in': codes}}]}) if labels else 0
    clash_t = db.smf_hecke_traces.count({'hecke_orbit_code': {'$in': codes}}) if codes else 0
    print("existing rows with the new labels or codes: smf_newforms %d, smf_hecke_nf %d, smf_hecke_traces %d" % (clash, clash_h, clash_t))
    assert clash == clash_h == clash_t == 0
    newf = [{c: v for c, v in r.items() if c != 'id'} for r in all_new]
    with open(base + '_newforms.json', 'w') as F:
        json.dump(jsonable(newf), F)
    with open(base + '_hecke_nf.json', 'w') as F:
        json.dump(jsonable(all_evs), F)
    with open(base + '_hecke_traces.json', 'w') as F:
        json.dump(ht_rows, F)
    with open(base + '_newspace_traces.json', 'w') as F:
        json.dump(nst_rows, F)
    if upd_spaces:
        write_update_file(base + '_newspaces_update.txt', db.smf_newspaces, 'id', upd_spaces, ['num_forms', 'traces'] + DIM_COLUMNS)
    with open(base + '_summary.json', 'w') as F:
        json.dump(jsonable({'skipped': skipped, 'spaces': summary, 'hnf_maxp': hnf_maxp}), F, indent=1)
    print("wrote %s_{newforms,hecke_nf,hecke_traces,newspace_traces}.json, %s_newspaces_update.txt, %s_summary.json" % (base, base, base))
    if not apply:
        print("dry run; pass --apply to write")
        return
    left = [(r['space'], r['stored_level1_rows']) for r in summary if r.get('stored_level1_rows')]
    assert not left, "stored rows of level 1: run cleanup_gamma2_level1 --apply first: %s" % left
    do_apply(base, all_new, all_evs, ht_rows, nst_rows, upd_spaces, summary)


def do_apply(base, all_new, all_evs, ht_rows, nst_rows, upd_spaces, summary):
    labs = [r['space'] for r in summary if not r['was_complete']]
    backup = {'smf_newspaces': list(db.smf_newspaces.search({'label': {'$in': labs}})),
              'smf_newforms': list(db.smf_newforms.search({'space_label': {'$in': labs}}))}
    codes = [r['hecke_orbit_code'] for r in backup['smf_newforms']]
    backup['smf_hecke_nf'] = list(db.smf_hecke_nf.search({'hecke_orbit_code': {'$in': codes}}))
    with open(base + '_backup.json', 'w') as F:
        json.dump(jsonable(backup), F)
    print("wrote %s_backup.json" % base)
    if upd_spaces:
        db.smf_newspaces.update_from_file(base + '_newspaces_update.txt', label_col='id')
    db.smf_newforms.insert_many(jsonable([{c: v for c, v in r.items() if c != 'id'} for r in all_new]))
    db.smf_hecke_nf.insert_many(jsonable(all_evs))
    db.smf_hecke_traces.insert_many(ht_rows)
    db.smf_hecke_newspace_traces.insert_many(nst_rows)
    # read back
    bad = 0
    for r in all_new:
        got = db.smf_newforms.lucky({'label': r['label']})
        bad += any(jsonable(got.get(c)) != jsonable(r.get(c)) for c in r if c != 'id')
    for h in all_evs:
        got = db.smf_hecke_nf.lucky({'label': h['label']})
        bad += any(jsonable(got.get(c)) != jsonable(h.get(c)) for c in h if c != 'id')
    for u in upd_spaces:
        got = db.smf_newspaces.lucky({'id': u['id']}, ['num_forms', 'traces'] + DIM_COLUMNS)
        bad += got.get('num_forms') != u['num_forms'] or jsonable(got.get('traces')) != jsonable(u['traces']) \
            or any((got.get(c) or 0) != u[c] for c in DIM_COLUMNS)
    codes = [r['hecke_orbit_code'] for r in all_new]
    n_ht = db.smf_hecke_traces.count({'hecke_orbit_code': {'$in': codes}})
    n_nst = db.smf_hecke_newspace_traces.count({'hecke_orbit_code': {'$in': list({r['hecke_orbit_code'] for r in nst_rows})}})
    print("read back: %d mismatching rows; smf_hecke_traces %d (expected %d), smf_hecke_newspace_traces %d (expected %d)"
          % (bad, n_ht, len(ht_rows), n_nst, len(nst_rows)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--data", required=True, help="the directory data/level2_hecke (J_K.json)")
    parser.add_argument("--datafile", default="smf_gamma2", help="prefix for the output files")
    parser.add_argument("--spaces", help="comma-separated space labels (default: every complete input space)")
    parser.add_argument("--removed", help="JSON backup of the lift rows removed on 2026-12-12, to compare with")
    parser.add_argument("--hnf-maxp", type=int, default=97, choices=[97, 199], help="largest p of smf_hecke_nf.lambda_p")
    parser.add_argument("--apply", action="store_true", help="write to the database")
    args = parser.parse_args()
    main(args.data, args.datafile, spaces=args.spaces.split(',') if args.spaces else None,
         removed_file=args.removed, hnf_maxp=args.hnf_maxp, apply=args.apply)
