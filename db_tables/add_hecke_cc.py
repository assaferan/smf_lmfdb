"""
Make the table smf_hecke_cc: the complex embeddings of the Siegel newforms (of every degree), as
mf_hecke_cc for the classical newforms, for the Hecke fields of every degree.

One row per newform orbit f and embedding iota of its Hecke field, labelled f.1.i (the 1 is
the Conrey index of the trivial character).  The embeddings of an orbit are ordered by the
vector (iota(lambda_2), iota(lambda_3), ...) over the good primes, comparing real parts and
then imaginary parts, as the newform page does (WebNewform._embeddings in
lmfdb/siegel_modular_forms/web_newform.py), so that the page can read the table.

Sources of the eigenvalues:

  * an orbit of degree <= 20 with an smf_hecke_nf row: its exact eigenvalues, embedded by
    K.embeddings(ComplexField(100)), exactly as the page does (the sort uses every prime
    stored in the row, as the page does);
  * an orbit of degree > 20: the certified balls of omf5 -embeddings (one real ball per
    embedding and good prime p < 100, for T(p) and T(p,2), p^2 < 100), read from the run
    files N_k_j.out of omf5.  An omf5 orbit is the newform of smf_newforms of family K,
    level N, weight (k, j) and dimension its degree whose trace of lambda_p is, at every good
    p < 100, the trace omf5 prints (minus the next-to-leading coefficient of its charpoly),
    the sum of the midpoints of the balls rounded (the sum of the radii < 1/2); the match
    must be unique.  The orbits that match no newform are old forms (a newform of level
    M | N, M < N, has their dimension and traces at the primes not dividing N), or not in
    smf_newforms.  T(p^2) is T(p)^2 - p^(w-1) - p T(p,2) - (p^2 + 1) p^(w-2) (see
    Hecke_Eigenvalues/paramodular/omf5_squares.py), and its traces must be those of
    smf_newforms.  The order of the embeddings is certified: at the first prime where two
    consecutive embeddings differ, their balls are disjoint.
  * an orbit of level 1 and degree > 20 (--level1-cbs DATADIR): the exact eigenvalues of
    CovariantsBinarySextics (DATADIR/k_j/ev_q.out, as read by add_level1_cbs.py: for each
    eigenform y = T(p) (q = p) or T_1(p^2) (q = p^2) as [Tr(y), Tr(x y), ..., Tr(x^(d-1) y)]),
    embedded with certified balls.  y is found exactly from the trace form (the Hankel matrix
    of the power sums of field_poly, by Newton's identities); field_poly is totally real
    (Sturm), its roots are isolated by arb (ComplexBallField.roots) and y is evaluated at the
    real parts of the root balls, with the precision raised until every normalized value has
    radius < 10^-30.  T(p^2) = T(p)^2 - p T_1(p^2) - ((p^2 + 1)(p + 1) - 1) p^(2k+j-6), as
    add_level1_cbs.hecke_values.  The eigenform is the one of SMF(k, j) whose field
    polynomial is the field_poly of smf_newforms and whose exact traces of T(p) are
    trace_lambda_p; the ball traces of T(p^2) must be trace_lambda_p_square, and the order of
    the embeddings is certified as for omf5.  Level 1 is stored in the families K, P and S:
    the three orbits get the same rows (same order), with 'exact' True and error_bound as for
    the omf5 balls (double_error over the stored eigenvalues); the root is the certified root
    rounded to a double, and is not covered by error_bound.

Normalization: w = 2k + j - 3, lambda_p_normalized = iota(lambda_p) / p^(w/2) (|.| <= 4 for
the forms of type G, by Ramanujan) and lambda_p_square_normalized = iota(lambda_{p^2}) / p^w.
For a form of degree n > 2 (scalar weight k, stored as [k, 0]; only from smf_hecke_nf) w is the
motivic weight nk - n(n+1)/2 of its spin L-function, so that lambda_p / p^(w/2) is
alpha_0 (1 + alpha_1) ... (1 + alpha_n) for the unitary Satake parameters, as on the site and in
add_higher_degree.hecke_cc_rows (degree 2: 2k - 3, the case j = 0 of 2k + j - 3), and
lambda_p_square_normalized is NULL, as there.  The omf5 and CovariantsBinarySextics sources are
of degree 2 only.

Usage (from the lmfdb root):
    sage -python -m smf_lmfdb.db_tables.add_hecke_cc extract OUT.jsonl RUNDIR [RUNDIR ...]
        reads the forms printed with 'exact' False from RUNDIR/N_k_j.out (not N_k_j_pP.out)
        into OUT.jsonl (no database needed; run it where the runs are)
    sage -python -m smf_lmfdb.db_tables.add_hecke_cc build [--balls OUT.jsonl ...] [--datafile PREFIX]
        [--level1-cbs DATADIR] [--sample N]           # dry run
    sage -python -m smf_lmfdb.db_tables.add_hecke_cc build ... --apply
        writes PREFIX_hecke_cc.txt (the rows, in the format of psycodict's copy_from: a line of
        column names, a line of types, a blank line, then the rows separated by '|') and
        PREFIX_summary.json; --apply creates smf_hecke_cc (it must not exist) and copies the rows
        in.  --sample N checks the labels, order and values of N orbits of degree <= 20 against
        a copy of WebNewform._embeddings.
Undo: db.drop_table('smf_hecke_cc').

    sage -python -m smf_lmfdb.db_tables.add_hecke_cc append SELECTION [--balls OUT.jsonl ...]
        [--level1-cbs DATADIR] [--datafile PREFIX] [--strict] [--sample N]   # dry run
    sage -python -m smf_lmfdb.db_tables.add_hecke_cc append SELECTION ... --apply
        adds to the existing smf_hecke_cc the rows of the selected orbits of smf_newforms that have
        none there yet, made exactly as build makes them (same sources, rules, row schema and
        embedding_index).  SELECTION is any of --labels L ..., --label-file FILE (one label per
        line, or a json list) and --query JSON (a query on smf_newforms, e.g. '{"weight": [2, 0]}'),
        combined with AND, or --all.  A selected orbit that already has rows is reported and
        skipped (with --strict: an error, nothing done); existing rows are never deleted or
        rewritten.  The table is not created or reloaded, its indexes are kept (copy_from with
        reindex=False), its ids are not resorted.  The dry run writes PREFIX_hecke_cc.txt and
        PREFIX_summary.json (default PREFIX ./smf_hecke_cc_append) and prints what it would insert;
        --apply copies the file in, refusing if there are problems, if the db host is not grace
        (--expect-host), or if the forms were read from staged files, then reads back with exact
        counts and checks: total = before + inserted, the rows with id <= the old max id are the old
        rows unchanged (sum of hashtext of the rows), the new rows are the target orbits with dim
        rows each and distinct labels, and the indexes are the same.  The orbits must be in
        smf_newforms, and those of degree <= 20 in smf_hecke_nf, before --apply.
        --newforms-json/--hecke-nf-json FILE: dry run on staged rows (json lists of smf_newforms /
        smf_hecke_nf rows) instead of those of the db.
        When it inserts level-1 rows from --level1-cbs, --apply also sets the descriptions of the
        columns exact, error_bound and embedding_root_real to those of generate_column_desc
        (if they differ).
        Undo of an append: delete the rows with id > the old max id that it prints.

    sage -python -m smf_lmfdb.db_tables.add_hecke_cc fix-error-bounds --balls OUT.jsonl ... [--datafile PREFIX] [--apply]
        recomputes error_bound of the rows with exact false (ball rows) of smf_hecke_cc: until
        2026-12-19 it was the largest ball radius (~1e-28), which ignores the rounding of the stored
        midpoints to doubles (~1e-16 |x|).  Now, as in build, it is the same on every row of an
        orbit: the largest over the stored eigenvalue doubles d (lambda_p_normalized,
        lambda_p_square_normalized; not the root) of the orbit of a bound for |x - d|, x in the
        ball of d of the omf5 run (runs matched as build does).  Dry run by default: writes
        PREFIX_update.txt (id|error_bound) and reads it back; --apply updates error_bound in place
        (update_from_file keyed by id) and reads back every row.
"""
import argparse
import json
import os
import random
import re
import time
from collections import Counter, defaultdict

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
SQ_PRIMES = [p for p in PRIMES if p * p < 100]
MAX_RING_DEGREE = 20
TABLE = 'smf_hecke_cc'


# ------------------------------------------------------------------ schema
def generate_column_types():
    return {
        'label': 'text',
        'hecke_orbit_code': 'bigint',
        'family': 'text',
        'level': 'integer',
        'weight': 'smallint[]',
        'char_orbit_index': 'smallint',
        'hecke_orbit': 'integer',
        'conrey_index': 'integer',
        'embedding_index': 'integer',
        'embedding_m': 'integer',
        'embedding_root_real': 'double precision',
        'embedding_root_imag': 'double precision',
        'lambda_p_normalized': 'double precision[]',
        'lambda_p_square_normalized': 'double precision[]',
        'exact': 'boolean',
        'error_bound': 'double precision',
    }


def generate_column_desc():
    return {
        'label': 'Label g.C.N.k.j.c.x.n.i of this embedded newform: the label g.C.N.k.j.c.x of the newform orbit, the Conrey index n = 1 of its (trivial) character and the index i of the embedding',
        'hecke_orbit_code': 'hecke_orbit_code of the newform orbit (as in smf_newforms)',
        'family': "Family of arithmetic subgroups ('K' = paramodular, 'S' = Siegel, 'P' = principal)",
        'level': 'Level N in the family',
        'weight': 'Weight (k,j)',
        'char_orbit_index': 'index of the Galois orbit of the character (1: trivial)',
        'hecke_orbit': 'index x of the newform orbit in its space (as in smf_newforms)',
        'conrey_index': 'Conrey index n of the character (1)',
        'embedding_index': 'index i of the embedding, from 1: the embeddings are sorted by the vector (iota(lambda_p))_p over the good primes, comparing real parts, then imaginary parts',
        'embedding_m': 'index of the embedding among all the embeddings of the orbit (equal to embedding_index, the character being trivial)',
        'embedding_root_real': 'real part of the image of the root of field_poly (of smf_newforms) under the embedding, rounded to a double: the exact root (from smf_hecke_nf), the certified root of omf5 (exact false) or the certified root of field_poly (level-1 forms of degree > 20, from the CovariantsBinarySextics data), not covered by error_bound; NULL if the root is not known',
        'embedding_root_imag': 'imaginary part of the image of the root of field_poly under the embedding, rounded to a double; NULL if the root is not known',
        'lambda_p_normalized': 'list of pairs [re, im] of iota(lambda_p)/p^(w/2), w = 2k + j - 3 (degree 2) or nk - n(n+1)/2 (degree n > 2, weight k), for the primes p < 100 in order; [NULL, NULL] where p divides the level or lambda_p is not known',
        'lambda_p_square_normalized': 'list of pairs [re, im] of iota(lambda_{p^2})/p^w, the eigenvalue of T(p^2), for the primes p with p^2 < 100 in order; [NULL, NULL] where p divides the level or it is not known; NULL in degree n > 2',
        'exact': 'true if the values are embeddings of exact algebraic eigenvalues (from smf_hecke_nf, computed at 100 bits, or for level-1 forms of degree > 20 from the CovariantsBinarySextics data, by certified root isolation), false if they are midpoints of the certified balls of omf5 (Hecke fields of degree > 20)',
        'error_bound': 'an upper bound for the absolute error of every value of lambda_p_normalized and lambda_p_square_normalized of the orbit (the same on all its rows): the radius of the certified balls (of omf5 for exact false; for the level-1 forms of degree > 20, of the certified evaluation of the exact CovariantsBinarySextics eigenvalues) plus the rounding of their midpoints to the stored doubles; it does not cover embedding_root_real/imag; NULL for the rows from smf_hecke_nf (degree <= 20)',
    }


TABLE_DESC = 'Complex embeddings of the Siegel newforms: normalized Hecke eigenvalues lambda_p and lambda_{p^2}, p < 100'


# ------------------------------------------------------------------ omf5 run files (no Sage, no db)
def load_run(fname):
    with open(fname) as f:
        text = f.read()
    if '{' not in text:
        return None
    return eval(re.sub(r'(\d)L', r'\1', text[text.index('{'):text.rindex('}') + 1]))


def extract(out, dirs):
    """The forms omf5 printed with 'exact' False, one json record per line."""
    nfiles = nforms = 0
    with open(out, 'w') as F:
        for d in dirs:
            src = os.path.basename(os.path.normpath(d))
            for name in sorted(os.listdir(d)):
                m = re.fullmatch(r'(\d+)_(\d+)_(\d+)\.out', name)
                fn = os.path.join(d, name)
                if not m or os.path.getsize(fn) == 0:
                    continue
                with open(fn) as f:
                    if "'exact' : False" not in f.read():
                        continue
                N, k, j = map(int, m.groups())
                nfiles += 1
                for cond, fs in load_run(fn).items():
                    for i, f in enumerate(fs):
                        if f.get('exact', True) is not False:
                            continue
                        c = f['field_poly'].split()
                        assert int(c[0]) == len(c) - 1, (fn, cond, i)
                        rec = {'src': src, 'file': name, 'N': N, 'k': k, 'j': j, 'd': int(cond), 'index': i,
                               'aut_rep_type': f['aut_rep_type'], 'field_poly': [int(x) for x in c[1:]],
                               'field_operator': f.get('field_operator'), 'separated': f.get('separated'),
                               'field_embeddings': f.get('field_embeddings'), 'lambda_p': f.get('lambda_p'),
                               'lambda_p_square': f.get('lambda_p_square'),
                               'trace_p': [-int(cp[-2]) for cp in f.get('charpoly_p') or []],
                               'trace_p_square': [-int(cp[-2]) for cp in f.get('charpoly_p_square') or []]}
                        F.write(json.dumps(rec) + '\n')
                        nforms += 1
    print("%d run files, %d forms with 'exact' False -> %s" % (nfiles, nforms, out))


# ------------------------------------------------------------------ copy_from format
def _cell(x, typ):
    """x as a field of a COPY FROM text file (NULL inside arrays, \\N for a NULL field)."""
    if x is None:
        return '\\N'
    if typ.endswith('[]'):
        def arr(v):
            if isinstance(v, (list, tuple)):
                return '{' + ','.join(arr(y) for y in v) + '}'
            return 'NULL' if v is None else repr(v) if isinstance(v, float) else str(v)
        return arr(x)
    if typ == 'boolean':
        return 't' if x else 'f'
    if isinstance(x, float):
        return repr(x)
    return str(x).replace('\\', '\\\\').replace('|', '\\|')


def write_datafile(fname, rows, col_type):
    cols = list(col_type)
    with open(fname, 'w') as F:
        F.write('|'.join(cols) + '\n' + '|'.join(col_type[c] for c in cols) + '\n\n')
        for r in rows:
            F.write('|'.join(_cell(r[c], col_type[c]) for c in cols) + '\n')


# ------------------------------------------------------------------ Sage part
def sage_imports():
    global QQ, ZZ, PolynomialRing, NumberField, prime_range, ComplexField, RealBallField, RR, ComplexBallField, Matrix, \
        vector, pari
    from sage.all import QQ, ZZ, PolynomialRing, NumberField, prime_range, ComplexField, RealBallField, RR, ComplexBallField, \
        Matrix, vector, pari


def lambda_elements(h, col='lambda_p'):
    """{p: eigenvalue in the Hecke field} of the smf_hecke_nf row h (WebNewform._lambda_p_elements)."""
    poly = PolynomialRing(QQ, 'x')([QQ(c) for c in h['field_poly']])
    if poly.degree() == 1:
        nu = -poly[0] / poly[1]
        K = QQ
    else:
        K = NumberField(poly, 'nu')
        nu = K.gen()
    if h.get('hecke_ring_numerators'):
        basis = [sum(QQ(c) * nu**i for i, c in enumerate(num)) / den
                 for num, den in zip(h['hecke_ring_numerators'], h['hecke_ring_denominators'])]
    else:
        basis = [nu**i for i in range(poly.degree())]
    out = {}
    for p, v in zip(prime_range(1000), h.get(col) or []):
        if v is None or v == 'NULL':
            continue
        out[p] = K(sum(QQ(c) * b for c, b in zip(v, basis)))
    return K, poly, out


def exact_embeddings(h, label):
    """[(label, root, {p: iota(lambda_p)}, {p: iota(lambda_p^2)})], as WebNewform._embeddings, with
    the images of lambda_{p^2} for the same embeddings."""
    if not h or not h.get('lambda_p'):
        return None
    K, poly, lam = lambda_elements(h)
    if not lam:
        return None
    lam2 = lambda_elements(h, 'lambda_p_square')[2] if h.get('lambda_p_square') else {}
    CC = ComplexField(100)
    if poly.degree() == 1:
        embs = [(CC(-poly[0] / poly[1]), {p: CC(x) for p, x in lam.items()}, {p: CC(x) for p, x in lam2.items()})]
    else:
        embs = [(s(K.gen()), {p: s(x) for p, x in lam.items()}, {p: s(x) for p, x in lam2.items()})
                for s in K.embeddings(CC)]
    key = lambda e: [(float(e[1][p].real()), float(e[1][p].imag())) for p in sorted(e[1])]
    embs.sort(key=key)
    return [('%s.1.%d' % (label, i + 1), root, vals, vals2) for i, (root, vals, vals2) in enumerate(embs)]


def site_embeddings(h, label):
    """A verbatim copy of WebNewform._embeddings (lmfdb-gamma2-site c78e5c890), for the check."""
    if not h or not h.get('lambda_p'):
        return None
    _, _, lam = lambda_elements(h)
    if not lam:
        return None
    CC = ComplexField(100)
    poly = PolynomialRing(QQ, 'x')([QQ(c) for c in h['field_poly']])
    if poly.degree() == 1:
        embs = [(CC(-poly[0] / poly[1]), {p: CC(x) for p, x in lam.items()})]
    else:
        K = next(iter(lam.values())).parent()
        embs = []
        for sigma in K.embeddings(CC):
            embs.append((sigma(K.gen()), {p: sigma(x) for p, x in lam.items()}))
    key = lambda e: [(float(e[1][p].real()), float(e[1][p].imag())) for p in sorted(e[1])]
    embs.sort(key=key)
    return [('%s.1.%d' % (label, i + 1), root, vals) for i, (root, vals) in enumerate(embs)]


def pair(z):
    return [float(z.real()), float(z.imag())]


def siegel_degree(f):
    """The degree n of the newform f (on Sp(2n)): its column degree, else the first part of its label."""
    return int(f.get('degree') or f['label'].split('.')[0])


def motivic_weight(f):
    """The motivic weight w of the spin L-function of f, lambda_p / p^(w/2) the unitary normalization:
    2k + j - 3 in degree 2, nk - n(n+1)/2 in degree n > 2 (scalar weight k, stored as [k, 0]), as
    WebNewform.motivic_weight and higher_degree_spin.degree_w."""
    n = siegel_degree(f)
    k, j = f['weight']
    if n == 2:
        return 2 * k + j - 3
    assert j == 0, (f['label'], f['weight'])
    return n * k - n * (n + 1) // 2


def exact_rows(f, h):
    embs = exact_embeddings(h, f['label'])
    if not embs:
        return None
    w = motivic_weight(f)
    rows = []
    for i, (lab, root, vals, vals2) in enumerate(embs):
        CC = root.parent()
        lp = [pair(vals[p] / CC(p) ** (QQ(w) / 2)) if p in vals and f['level'] % p else [None, None] for p in PRIMES]
        lp2 = [pair(vals2[p] / CC(p) ** w) if p in vals2 and f['level'] % p else [None, None] for p in SQ_PRIMES]
        # no lambda_{p^2} in degree n > 2 (add_higher_degree.hecke_cc_rows)
        rows.append(base_row(f, i + 1, lab, pair(root), lp, lp2 if vals2 and siegel_degree(f) == 2 else None, True, None))
    return rows


def base_row(f, i, lab, root, lp, lp2, exact, err):
    return {'label': lab, 'hecke_orbit_code': f['hecke_orbit_code'], 'family': f['family'], 'level': f['level'],
            'weight': f['weight'], 'char_orbit_index': f['char_orbit_index'], 'hecke_orbit': f['hecke_orbit'],
            'conrey_index': 1, 'embedding_index': i, 'embedding_m': i,
            'embedding_root_real': root[0] if root else None, 'embedding_root_imag': root[1] if root else None,
            'lambda_p_normalized': lp, 'lambda_p_square_normalized': lp2, 'exact': exact, 'error_bound': err}


# ------------------------------------------------------------------ omf5 balls
class Orbit:
    """An omf5 orbit printed with balls: T(p) (good p < 100) and T(p,2) (good p, p^2 < 100) at each embedding."""
    def __init__(self, rec, R):
        self.rec = rec
        self.N, self.k, self.j = rec['N'], rec['k'], rec['j']
        self.deg = len(rec['field_poly']) - 1
        good = [p for p in prime_range(1000) if self.N % p]
        self.good = [p for p in good[:len(rec['lambda_p'])] if p < 100]
        self.good_sq = [p for p in good[:len(rec['lambda_p_square'])] if p * p < 100]
        self.lam = {p: [R(s) for s in rec['lambda_p'][i]] for i, p in enumerate(self.good)}
        self.tp2 = {p: [R(s) for s in rec['lambda_p_square'][i]] for i, p in enumerate(self.good_sq)}
        self.tr = {p: ZZ(t) for p, t in zip(good, rec['trace_p']) if p < 100}
        self.roots = [R(s) for s in rec['field_embeddings']] if rec.get('field_embeddings') else None
        assert all(len(v) == self.deg for v in self.lam.values()), rec['file']
        w = 2 * self.k + self.j - 3
        # T(p^2) = T(p)^2 - p^(w-1) - p T(p,2) - (p^2 + 1) p^(w-2)
        self.lam2 = {p: [a**2 - R(p)**(w - 1) - p * b - (p**2 + 1) * R(p)**(w - 2) for a, b in zip(self.lam[p], self.tp2[p])]
                     for p in self.good_sq}

    def name(self):
        r = self.rec
        return '%s/%s[d=%d,#%d,deg %d]' % (r['src'], r['file'], r['d'], r['index'], self.deg)

    def ball_traces(self, p, square=False):
        """(rounded sum of the midpoints, sum of the radii)"""
        v = (self.lam2 if square else self.lam)[p]
        s = sum(v)
        return ZZ(s.mid().round()), s.rad() + abs(s.mid() - s.mid().round())

    def check_traces(self, traces, squares=None):
        """The primes where the balls do not give the traces (DB lists indexed by PRIMES)."""
        bad = []
        for i, p in enumerate(PRIMES):
            if p not in self.lam:
                continue
            t, r = self.ball_traces(p)
            if r >= 0.5 or t != self.tr.get(p, t) or traces[i] is None or t != ZZ(traces[i]):
                bad.append(p)
        if squares is not None:
            for i, p in enumerate(PRIMES[:len(squares)]):
                if p not in self.lam2 or squares[i] is None:
                    continue
                t, r = self.ball_traces(p, True)
                if r >= 0.5 or t != ZZ(squares[i]):
                    bad.append(('p^2', p))
        return bad


def ball_rows(f, orb):
    """The rows of the newform f from its omf5 orbit; (rows, problems)."""
    k, j = f['weight']
    w = 2 * k + j - 3
    R = orb.lam[orb.good[0]][0].parent()
    problems = []
    # root of field_poly: omf5's field_poly is the minimal polynomial of field_embeddings
    # (the eigenvalue of field_operator); use it if it is the field_poly of smf_newforms, else
    # the eigenvalue of T(p) for the first p whose balls are roots of it
    roots = None
    dbpoly = [ZZ(c) for c in f['field_poly']] if f.get('field_poly') else None
    if dbpoly is not None and dbpoly == [ZZ(c) for c in orb.rec['field_poly']] and orb.roots:
        roots = orb.roots
    elif dbpoly is not None:
        P = PolynomialRing(ZZ, 'x')(dbpoly)
        for p in orb.good:
            if all(P(x).contains_zero() for x in orb.lam[p]) and \
                    all(not (a - b).contains_zero() for a in orb.lam[p] for b in orb.lam[p] if a is not b):
                roots = orb.lam[p]
                break
    notes = [] if roots is not None else ['no root of field_poly']
    embs = []
    for e in range(orb.deg):
        vals = {p: orb.lam[p][e] for p in orb.good}
        vals2 = {p: orb.lam2[p][e] for p in orb.good_sq}
        embs.append((roots[e] if roots else None, vals, vals2))
    key = lambda e: [(float(e[1][p].mid()), 0.0) for p in sorted(e[1])]
    embs.sort(key=key)
    # certify the order: consecutive embeddings differ, with disjoint balls, at the first prime
    # where their keys differ
    for a, b in zip(embs, embs[1:]):
        ps = [p for p in sorted(a[1]) if float(a[1][p].mid()) != float(b[1][p].mid())]
        if not ps or a[1][ps[0]].overlaps(b[1][ps[0]]) or not a[1][ps[0]] < b[1][ps[0]]:
            problems.append('order not certified')
            break
    # error_bound: the same for every row of the orbit, the largest over its stored eigenvalues
    # (lambda_p_normalized, lambda_p_square_normalized; not the root) of a bound for
    # |x - float(x.mid())|, the ball radius and the rounding of the midpoint to a double (the radius
    # alone is ~1e-28, the rounding ~1e-16 |x|); rad, the largest radius (root included, as
    # before), chooses between two runs of the same orbit
    balls, err, rad = [], 0.0, 0.0
    for root, vals, vals2 in embs:
        nv = {p: vals[p] / R(p).sqrt() ** w for p in vals}
        nv2 = {p: vals2[p] / R(p) ** w for p in vals2}
        xs = list(nv.values()) + list(nv2.values())
        rad = max(rad, float(max(x.rad() for x in xs + ([root] if root is not None else []))))
        err = max([err] + [double_error(x) for x in xs])
        balls.append((root, nv, nv2))
    rows = []
    for i, (root, nv, nv2) in enumerate(balls):
        lp = [[float(nv[p].mid()), 0.0] if p in nv else [None, None] for p in PRIMES]
        lp2 = [[float(nv2[p].mid()), 0.0] if p in nv2 else [None, None] for p in SQ_PRIMES]
        rows.append(base_row(f, i + 1, '%s.1.%d' % (f['label'], i + 1),
                             [float(root.mid()), 0.0] if root is not None else None, lp, lp2, False, err))
    return rows, problems, notes, err, rad, balls


def double_error(x, d=None):
    """A double >= |x - d| for every point x of the ball x, d the double stored for it (by default
    float(x.mid())): the radius of x and the rounding of its midpoint to a double."""
    if d is None:
        d = float(x.mid())
    return float(RR((x - x.parent()(d)).abs().upper()).nextabove())


# ------------------------------------------------------------------ main
NF_COLS = ['label', 'degree', 'hecke_orbit_code', 'family', 'level', 'weight', 'dim', 'char_orbit_index', 'hecke_orbit',
           'aut_rep_type', 'field_poly', 'trace_lambda_p', 'trace_lambda_p_square']
HNF_COLS = ['hecke_orbit_code', 'field_poly', 'hecke_ring_numerators', 'hecke_ring_denominators', 'lambda_p', 'lambda_p_square']


def exact_part(small, hnf):
    """The rows of the orbits small (degree <= 20) from their smf_hecke_nf rows hnf (by code):
    (rows, Counter of the orbits with rows by (family, weight), labels of the orbits without eigenvalues)."""
    rows, stats, no_ev = [], Counter(), []
    for n, f in enumerate(small):
        rs = exact_rows(f, hnf.get(f['hecke_orbit_code']))
        if rs is None:
            no_ev.append(f['label'])
            continue
        assert len(rs) == f['dim'], (f['label'], len(rs))
        rows += rs
        stats[(f['family'], tuple(f['weight']))] += 1
        if n % 1000 == 0:
            print("  %d/%d orbits of degree <= 20" % (n, len(small)), flush=True)
    return rows, stats, no_ev


def read_balls(balls, keys=None):
    """The omf5 orbits of the json lines files balls (written by extract); if keys is given, only those
    whose (N, k, j, degree) is in keys."""
    R = RealBallField(200)
    orbits = []
    for fn in balls or []:
        with open(fn) as F:
            for line in F:
                rec = json.loads(line)
                if keys is not None and (rec['N'], rec['k'], rec['j'], len(rec['field_poly']) - 1) not in keys:
                    continue
                orbits.append(Orbit(rec, R))
    return orbits


def ball_part(orbits, forms, by_code):
    """Match the omf5 orbits to the newforms of family K and degree > 20 of forms (the forms of family
    K of forms are also searched for old forms, to explain the orbits that match nothing), and make
    the rows of the matched newforms.  Returns a dict: rows, stats (Counter of the loaded newforms by
    (family, weight)), matched, unmatched, problems, notes, dups, maxerr."""
    big = defaultdict(list)          # (N, k, j, dim) -> newforms of family K (omf5: degree 2)
    for f in forms:
        if f['family'] == 'K' and f['dim'] > MAX_RING_DEGREE and siegel_degree(f) == 2:
            big[(f['level'], tuple(f['weight']), f['dim'])].append(f)
    newk = defaultdict(list)
    for f in forms:
        if f['family'] == 'K' and siegel_degree(f) == 2:
            newk[(tuple(f['weight']), f['dim'])].append(f)
    matched = defaultdict(list)      # hecke_orbit_code -> orbits
    unmatched = []
    for orb in orbits:
        cands = big[(orb.N, (orb.k, orb.j), orb.deg)]
        hits = [f for f in cands if not orb.check_traces(f['trace_lambda_p'])]
        if len(hits) == 1:
            matched[hits[0]['hecke_orbit_code']].append(orb)
            continue
        if len(hits) > 1:
            unmatched.append((orb.name(), 'ambiguous: %s' % [f['label'] for f in hits]))
            continue
        # an old form?
        old = [f['label'] for f in newk[((orb.k, orb.j), orb.deg)] if f['level'] < orb.N and orb.N % f['level'] == 0
               and all(t is None or p not in orb.lam or orb.ball_traces(p)[0] == ZZ(t)
                       for p, t in zip(PRIMES, f['trace_lambda_p']))]
        if old:
            unmatched.append((orb.name(), 'old: %s' % old))
        elif cands:
            unmatched.append((orb.name(), 'traces differ from %s' % [f['label'] for f in cands]))
        else:
            unmatched.append((orb.name(), 'no newform of this level, weight and dimension in smf_newforms'))
    rows, bstats, problems, notes, maxerr, dups = [], Counter(), [], [], 0.0, []
    balls = {}                       # hecke_orbit_code -> [the normalized balls of each good run]
    for code, orbs in sorted(matched.items()):
        f = by_code[code]
        best = None
        runs = []
        for orb in orbs:
            bad = orb.check_traces(f['trace_lambda_p'], f.get('trace_lambda_p_square'))
            if bad:
                problems.append((f['label'], orb.name(), 'traces of T(p^2) differ: %s' % bad))
                continue
            rs, prob, note, err, rad, bl = ball_rows(f, orb)
            if note:
                notes.append((f['label'], orb.name(), note))
            if prob:
                problems.append((f['label'], orb.name(), prob))
                continue
            if best is not None:
                # two runs of the same orbit: their values must agree
                diff = max(abs(a - b) for r, s in zip(rs, best[0]) for x, y in zip(r['lambda_p_normalized'], s['lambda_p_normalized'])
                           for a, b in zip(x, y) if a is not None)
                dups.append((f['label'], [o.name() for o in orbs], diff))
            runs.append(bl)
            if best is not None and rad >= best[2]:
                continue
            best = (rs, err, rad)
        if best is None:
            continue
        balls[code] = runs
        rows += best[0]
        maxerr = max(maxerr, best[1])
        bstats[(f['family'], tuple(f['weight']))] += 1
    return {'rows': rows, 'stats': bstats, 'matched': matched, 'unmatched': unmatched, 'problems': problems,
            'notes': notes, 'dups': dups, 'maxerr': maxerr, 'balls': balls}


# ------------------------------------------------------------------ level 1 (CovariantsBinarySextics)
L1_DIGITS = 30          # radius of every normalized value < 10^-L1_DIGITS


def cbs_read(fname):
    """[(field polynomial string, [Tr(y), Tr(xy), ...])] in the order of the eigenforms (add_level1_cbs.read_eigenvalues)."""
    out = []
    for block in open(fname).read().strip().split('\n\n'):
        lines = block.strip().split('\n')
        assert lines[1].startswith('Total number'), fname
        out.append((lines[2].strip(), [ZZ(t) for t in lines[3:]]))
    return out


def cbs_eigenforms(datadir, k, j, degrees):
    """[(field_poly, {q: [Tr(x^i y)]})] for the eigenforms of SMF(k, j) of DATADIR/k_j whose degree is in degrees."""
    d = os.path.join(datadir, '%d_%d' % (k, j))
    qs = sorted(int(m.group(1)) for m in (re.match(r'ev_(\d+)\.out$', f) for f in os.listdir(d)) if m)
    R = PolynomialRing(QQ, 'x')
    forms = None
    for q in qs:
        ev = cbs_read(os.path.join(d, 'ev_%d.out' % q))
        if forms is None:
            forms = [(pol, {}) for pol, _ in ev]
        assert len(ev) == len(forms) and all(a[0] == b[0] for a, b in zip(ev, forms)), (k, j, q)
        for (_, vals), (_, tr) in zip(forms, ev):
            vals[q] = tr
    return [(R(pol), vals) for pol, vals in forms or [] if R(pol).degree() in degrees]


def cbs_embeddings(poly, vals, k, j):
    """The certified real embeddings of an eigenform of level 1 of the CovariantsBinarySextics data:
    (roots, {p: [T(p)]}, {p: [T(p^2)]}, prec), lists of RealBalls in the order of the roots of poly."""
    n = poly.degree()
    if pari(poly).polsturm() != n:
        raise ValueError("field_poly is not totally real")
    ps = [QQ(c) for c in pari(poly).polsym(2 * n - 2)]      # rational if poly is not monic
    ps[0] = QQ(n)
    Mi = Matrix(QQ, n, n, lambda a, b: ps[a + b]).inverse()        # Tr(x^i y) = sum_m y_m Tr(x^(i+m))
    R = PolynomialRing(QQ, 'x')
    ys = {q: R(list(Mi * vector(QQ, t))) for q, t in vals.items()}
    for q, y in ys.items():
        assert y.degree() < n
    tp = [p for p in PRIMES if p in ys]
    tsq = [p for p in SQ_PRIMES if p * p in ys and p in ys]
    w = 2 * k + j - 3
    bits = max(max(c.numerator().nbits() + c.denominator().nbits() for c in y.list()) for y in ys.values())
    prec = bits + 256
    while True:
        CB = ComplexBallField(prec)
        RB = RealBallField(prec)
        zs = poly.roots(CB, multiplicities=False)        # isolated: each ball holds exactly one root
        assert len(zs) == n
        roots = [RB(z.real()) for z in zs]                # the roots are real (Sturm), so each lies in its real part
        lam = {p: [ys[p](r) for r in roots] for p in tp}
        l2 = {p: RB(p)**(2 * k + j - 6) for p in tsq}
        lam2 = {p: [a**2 - p * ys[p * p](r) - ((p**2 + 1) * (p + 1) - 1) * l2[p] for a, r in zip(lam[p], roots)] for p in tsq}
        rad = max([RR((x / RB(p).sqrt()**w).rad()) for p in tp for x in lam[p]] +
                  [RR((x / RB(p)**w).rad()) for p in tsq for x in lam2[p]] + [RR(r.rad()) for r in roots])
        if rad < RR(10)**(-L1_DIGITS):
            return roots, lam, lam2, prec
        prec *= 2
        if prec > 2**22:
            raise ValueError("precision %d not enough" % prec)


def level1_part(datadir, forms):
    """The rows of the newforms of level 1 and degree > 20 of forms, from the CovariantsBinarySextics data in
    datadir; a dict as ball_part (matched: hecke_orbit_code -> (k, j, index of the eigenform))."""
    rows, stats, problems, matched, maxerr = [], Counter(), [], {}, 0.0
    by_wt = defaultdict(list)
    for f in forms:
        if f['level'] == 1 and f['dim'] > MAX_RING_DEGREE and siegel_degree(f) == 2:    # SMF(k, j): degree 2
            by_wt[tuple(f['weight'])].append(f)
    for (k, j), fs in sorted(by_wt.items()):
        try:
            cbs = cbs_eigenforms(datadir, k, j, set(f['dim'] for f in fs))
        except (OSError, AssertionError) as err:
            problems += [(f['label'], 'no CovariantsBinarySextics data: %r' % err) for f in fs]
            continue
        done = {}                                         # index of the eigenform -> (embeddings, error) or problem
        for f in fs:
            dbpoly = [ZZ(c) for c in f['field_poly']] if f.get('field_poly') else None
            hits = [i for i, (poly, vals) in enumerate(cbs) if poly.degree() == f['dim']
                    and all(t is None or (p in vals and ZZ(vals[p][0]) == ZZ(t)) for p, t in zip(PRIMES, f['trace_lambda_p']))]
            if len(hits) != 1:
                problems.append((f['label'], '%d eigenforms of %d_%d have its degree and traces of T(p)' % (len(hits), k, j)))
                continue
            i = hits[0]
            poly, vals = cbs[i]
            if dbpoly is None or [ZZ(c) for c in poly.list()] != dbpoly:
                problems.append((f['label'], 'the field polynomial of %d_%d #%d is not field_poly' % (k, j, i)))
                continue
            if i not in done:
                t0 = time.time()
                try:
                    roots, lam, lam2, prec = cbs_embeddings(poly, vals, k, j)
                except (ValueError, AssertionError) as err:
                    done[i] = 'embeddings: %r' % err
                else:
                    w = 2 * k + j - 3
                    RB = roots[0].parent()
                    embs = sorted(range(len(roots)), key=lambda e: [float(lam[p][e].mid()) for p in sorted(lam)])
                    bad = []
                    for a, b in zip(embs, embs[1:]):
                        ps = [p for p in sorted(lam) if float(lam[p][a].mid()) != float(lam[p][b].mid())]
                        if not ps or lam[ps[0]][a].overlaps(lam[ps[0]][b]) or not lam[ps[0]][a] < lam[ps[0]][b]:
                            bad.append('order not certified')
                            break
                    for p in lam2:
                        s = sum(lam2[p])
                        ts = f.get('trace_lambda_p_square') or []
                        t = ts[PRIMES.index(p)] if PRIMES.index(p) < len(ts) else None
                        if t is not None and (s.rad() + abs(s.mid() - s.mid().round()) >= 0.5 or ZZ(s.mid().round()) != ZZ(t)):
                            bad.append(('traces of T(p^2) differ', p))
                    for p in lam:
                        s = sum(lam[p])
                        if s.rad() + abs(s.mid() - s.mid().round()) >= 0.5 or ZZ(s.mid().round()) != ZZ(vals[p][0]):
                            bad.append(('ball trace of T(p) is not the exact trace', p))
                    if bad:
                        done[i] = bad
                    else:
                        out, err = [], 0.0
                        for e in embs:
                            nv = {p: lam[p][e] / RB(p).sqrt()**w for p in lam}
                            nv2 = {p: lam2[p][e] / RB(p)**w for p in lam2}
                            # error_bound as for the omf5 balls: the stored eigenvalues only, not the root
                            err = max([err] + [double_error(x) for x in list(nv.values()) + list(nv2.values())])
                            out.append((roots[e], nv, nv2))
                        done[i] = (out, err)
                        print("  level 1, %d_%d: eigenform #%d of degree %d at %d bits, error %.2g, %.1f s"
                              % (k, j, i, poly.degree(), prec, err, time.time() - t0), flush=True)
            if not isinstance(done[i], tuple):
                problems.append((f['label'], done[i]))
                continue
            out, err = done[i]
            for n, (root, nv, nv2) in enumerate(out):
                lp = [[float(nv[p].mid()), 0.0] if p in nv else [None, None] for p in PRIMES]
                lp2 = [[float(nv2[p].mid()), 0.0] if p in nv2 else [None, None] for p in SQ_PRIMES]
                rows.append(base_row(f, n + 1, '%s.1.%d' % (f['label'], n + 1), [float(root.mid()), 0.0], lp, lp2, True, err))
            matched[f['hecke_orbit_code']] = (k, j, i)
            stats[(f['family'], (k, j))] += 1
            maxerr = max(maxerr, err)
    return {'rows': rows, 'stats': stats, 'matched': matched, 'problems': problems, 'maxerr': maxerr}


def sample_check(small, hnf, rows, sample):
    """Check the rows of sample random orbits of small (and of the 10 of largest degree) against a copy
    of WebNewform._embeddings; the summary dict."""
    rnd = random.Random(1)
    have = set(r['label'] for r in rows)
    done = [f for f in small if f['hecke_orbit_code'] in hnf and f['label'] + '.1.1' in have]
    if not done:
        return None
    pick = rnd.sample(done, min(sample, len(done)))
    pick += sorted([f for f in done if f not in pick], key=lambda f: -f['dim'])[:10]     # and the largest fields
    byl = {r['label']: r for r in rows}
    bad = []
    for f in pick:
        w = motivic_weight(f)
        site = site_embeddings(hnf[f['hecke_orbit_code']], f['label'])
        for lab, root, vals in site:
            r = byl[lab]
            ok = abs(float(root.real()) - r['embedding_root_real']) + abs(float(root.imag()) - r['embedding_root_imag']) < 1e-12
            for i, p in enumerate(PRIMES):
                if p in vals and f['level'] % p:
                    z = vals[p] / (vals[p].parent()(p) ** (QQ(w) / 2))
                    ok = ok and abs(complex(z) - complex(*r['lambda_p_normalized'][i])) < 1e-12
            if not ok:
                bad.append(lab)
    print("sample check against WebNewform._embeddings: %d orbits (%d embeddings, degree up to %d), %d disagreements"
          % (len(pick), sum(f['dim'] for f in pick), max(f['dim'] for f in pick), len(bad)))
    return {'orbits': len(pick), 'embeddings': sum(f['dim'] for f in pick), 'disagreements': bad,
            'largest_degree': max(f['dim'] for f in pick)}


def build(balls, datafile, sample, apply, limit=None, level1_cbs=None):
    sage_imports()
    from lmfdb import db
    base = datafile or 'smf_hecke_cc'
    summary = {'rows': {}, 'exact': {}, 'balls': {}}
    forms = list(db.smf_newforms.search({}, NF_COLS))
    by_code = {f['hecke_orbit_code']: f for f in forms}
    print("%d newforms" % len(forms))

    # (i) degree <= 20, from smf_hecke_nf
    hnf = {}
    for h in db.smf_hecke_nf.search({}, HNF_COLS):
        assert h['hecke_orbit_code'] not in hnf, h['hecke_orbit_code']
        hnf[h['hecke_orbit_code']] = h
    small = [f for f in forms if f['dim'] <= MAX_RING_DEGREE]
    if limit:
        small = small[:limit]
    rows, stats, no_ev = exact_part(small, hnf)
    summary['exact'] = {'orbits': sum(stats.values()), 'rows': len(rows),
                        'orbits_without_eigenvalues': len(no_ev), 'without_eigenvalues': no_ev}
    print("degree <= 20: %d orbits, %d rows; %d orbits without eigenvalues" % (sum(stats.values()), len(rows), len(no_ev)))

    # (ii) degree > 20, from the omf5 balls
    orbits = read_balls(balls)
    B = ball_part(orbits, forms, by_code)
    matched, unmatched, problems, notes, dups, bstats = B['matched'], B['unmatched'], B['problems'], B['notes'], B['dups'], B['stats']
    rows += B['rows']
    stats.update(bstats)
    maxerr = B['maxerr']
    # (iii) level 1, degree > 20, from the CovariantsBinarySextics data
    L = level1_part(level1_cbs, forms) if level1_cbs else {'rows': [], 'stats': Counter(), 'matched': {}, 'problems': [], 'maxerr': 0.0}
    rows += L['rows']
    stats.update(L['stats'])
    problems = problems + L['problems']
    matched = dict(matched)
    matched.update({c: [] for c in L['matched']})    # orbit codes are ints: not keywords
    summary['level1'] = {'loaded_newforms': sum(L['stats'].values()), 'rows': len(L['rows']), 'problems': L['problems'],
                         'max_error_bound': L['maxerr']}
    if level1_cbs:
        print("level 1, degree > 20: %d newforms loaded (%d rows), %d problems, max error %.3g"
              % (sum(L['stats'].values()), len(L['rows']), len(L['problems']), L['maxerr']))
    missing = Counter((f['family'], tuple(f['weight'])) for f in forms
                      if f['dim'] > MAX_RING_DEGREE and f['hecke_orbit_code'] not in matched)
    why = Counter(u[1].split(':')[0] for u in unmatched)
    summary['balls'] = {'run_orbits': len(orbits), 'matched_newforms': len(matched), 'loaded_newforms': sum(bstats.values()),
                        'unmatched_run_orbits': len(unmatched), 'unmatched_by_reason': dict(why), 'unmatched': unmatched,
                        'problems': problems, 'without_root': notes, 'duplicates': dups, 'max_error_bound': maxerr,
                        'newforms_of_degree_gt_20_without_rows': {'%s %s' % k_: v for k_, v in sorted(missing.items())},
                        'newforms_of_degree_gt_20_without_rows_labels': sorted(
                            f['label'] for f in forms if f['dim'] > MAX_RING_DEGREE and f['hecke_orbit_code'] not in matched),
                        'loaded_by_weight': {'%s %s' % k_: v for k_, v in sorted(bstats.items())}}
    print("degree > 20: %d run orbits, %d newforms matched, %d loaded, %d run orbits unmatched %s, %d problems, "
          "%d without the root of field_poly, %d matched by two runs, max error %.3g"
          % (len(orbits), len(matched), sum(bstats.values()), len(unmatched), dict(why), len(problems), len(notes), len(dups), maxerr))
    for u in problems[:20]:
        print("   PROBLEM", u)
    rpw = Counter((r['family'], tuple(r['weight'])) for r in rows)
    summary['rows'] = {'%s %s' % k_: [stats[k_], v] for k_, v in sorted(rpw.items())}
    summary['total_rows'] = len(rows)
    labels = [r['label'] for r in rows]
    assert len(set(labels)) == len(labels)

    # check against the page
    if sample:
        summary['sample_check'] = sample_check(small, hnf, rows, sample)

    col_type = generate_column_types()
    write_datafile(base + '_hecke_cc.txt', rows, col_type)
    with open(base + '_summary.json', 'w') as F:
        json.dump(summary, F, indent=1, default=str)
    print("wrote %s_hecke_cc.txt (%d rows) and %s_summary.json" % (base, len(rows), base))
    if not apply:
        print("dry run; pass --apply to create %s and copy the rows in" % TABLE)
        return
    if problems:
        print("not writing: fix the problems first")
        return
    assert TABLE not in db.tablenames, "%s exists" % TABLE
    search_cols = defaultdict(list)
    for c, t in col_type.items():
        search_cols[t].append(c)
    db.create_table(TABLE, dict(search_cols), 'label', TABLE_DESC, generate_column_desc(), sort=['hecke_orbit_code', 'embedding_index'])
    db[TABLE].copy_from(base + '_hecke_cc.txt')
    print("created %s with %d rows" % (TABLE, db[TABLE].count()))


# ------------------------------------------------------------------ append
class AppendError(Exception):
    pass


def read_labels(fname):
    """Labels of newform orbits, from a json list or one per line (blank lines and '#' comments skipped)."""
    with open(fname) as F:
        text = F.read()
    if text.lstrip().startswith('['):
        return [str(x) for x in json.loads(text)]
    return [w for line in text.splitlines() for w in line.split('#')[0].split()]


def _staged_match(r, q):
    """r satisfies the psycodict query q (staged rows: only equality and $in)."""
    for k, v in q.items():
        x = r.get(k)
        if isinstance(v, dict):
            if set(v) != {'$in'}:
                raise AppendError("--query on staged rows: only equality and $in are supported")
            if x not in v['$in']:
                return False
        elif x != v:
            return False
    return True


def _count(db, where='TRUE', values=None):
    """Exact COUNT(*) of the rows of smf_hecke_cc satisfying where (not table.count(): its stats can be stale)."""
    from psycopg.sql import SQL, Identifier
    return db._execute(SQL('SELECT COUNT(*) FROM {} WHERE ' + where).format(Identifier(TABLE)), values).fetchone()[0]


def _state(db):
    """(row count, max id, indexes, fingerprint of the rows) of smf_hecke_cc."""
    from psycopg.sql import SQL, Identifier
    T = Identifier(TABLE)
    n, maxid, fp = db._execute(SQL('SELECT COUNT(*), COALESCE(MAX(id), 0), COALESCE(SUM(hashtext(t::text)::bigint), 0) FROM {} t').format(T)).fetchone()
    idx = sorted(tuple(r) for r in db._execute(SQL('SELECT indexname, indexdef FROM pg_indexes WHERE tablename = %s'), [TABLE]))
    return {'rows': n, 'max_id': maxid, 'indexes': idx, 'fingerprint': int(fp)}


def _fingerprint(db, maxid):
    from psycopg.sql import SQL, Identifier
    return int(db._execute(SQL('SELECT COALESCE(SUM(hashtext(t::text)::bigint), 0) FROM {} t WHERE id <= %s').format(Identifier(TABLE)),
                           [maxid]).fetchone()[0])


def append(labels=None, label_file=None, query=None, all_forms=False, balls=None, datafile=None, sample=60, apply=False,
           strict=False, newforms_json=None, hecke_nf_json=None, expect_host=None, show=200, level1_cbs=None):
    """Add the rows of the selected newform orbits that have none in smf_hecke_cc; see the module docstring."""
    sage_imports()
    from lmfdb import db
    from psycopg.sql import SQL
    base = datafile or 'smf_hecke_cc_append'
    staged = bool(newforms_json or hecke_nf_json)
    user, addr = db._execute(SQL('SELECT current_user, inet_server_addr()')).fetchone()
    host = db.conn.info.host
    print("connected to host %s (%s) as %s" % (host, addr, user))
    if apply and expect_host is None:
        expect_host = 'grace'
    if expect_host and host != expect_host:
        raise AppendError("connected to %s, expected %s" % (host, expect_host))
    if TABLE not in db.tablenames:
        raise AppendError("%s does not exist (append adds to it; build creates it)" % TABLE)
    if apply and staged:
        raise AppendError("--apply reads the orbits from smf_newforms and smf_hecke_nf only: load the forms first")

    # the selected orbits
    want = list(labels or [])
    if label_file:
        want += read_labels(label_file)
    q = json.loads(query) if query else {}
    if not (want or q or all_forms):
        raise AppendError("select the orbits: --labels, --label-file, --query or --all")
    if want:
        if 'label' in q:
            raise AppendError("give the labels either in --query or with --labels/--label-file")
        q['label'] = {'$in': sorted(set(want))}
    if newforms_json:
        with open(newforms_json) as F:
            forms = [{c: f.get(c) for c in NF_COLS} for f in json.load(F) if _staged_match(f, q)]
    else:
        forms = list(db.smf_newforms.search(q, NF_COLS))
    by_code = {f['hecke_orbit_code']: f for f in forms}
    if len(by_code) != len(forms):
        raise AppendError("two selected orbits have the same hecke_orbit_code")
    not_found = sorted(set(want) - set(f['label'] for f in forms))
    print("selected %d orbits (%d rows) from %s; %d requested labels not found there%s"
          % (len(forms), sum(f['dim'] for f in forms), newforms_json or 'smf_newforms', len(not_found),
             (': %s' % not_found[:20]) if not_found else ''))
    codes = sorted(by_code)
    if staged:
        in_nf = _count_in(db, 'smf_newforms', codes)
        in_hnf = _count_in(db, 'smf_hecke_nf', codes)
        print("staged orbits already in smf_newforms: %d, in smf_hecke_nf: %d (of %d)" % (in_nf, in_hnf, len(codes)))

    # the orbits that have rows already: skipped (an error with strict)
    have = dict(db._execute(SQL('SELECT hecke_orbit_code, COUNT(*) FROM smf_hecke_cc WHERE hecke_orbit_code = ANY(%s) '
                                'GROUP BY hecke_orbit_code'), [codes]).fetchall())
    overlap = [f for f in forms if f['hecke_orbit_code'] in have]
    print("%d of the selected orbits already have rows in %s (%d rows): %s"
          % (len(overlap), TABLE, sum(have.values()), 'skipped' if not strict else 'ERROR (--strict)'))
    for f in overlap[:20]:
        print("   HAS ROWS %s (code %d, dim %d): %d rows" % (f['label'], f['hecke_orbit_code'], f['dim'], have[f['hecke_orbit_code']]))
    if len(overlap) > 20:
        print("   ... and %d more" % (len(overlap) - 20))
    summary = {'selected': len(forms), 'not_found': not_found,
               'already_in_table': {f['label']: have[f['hecke_orbit_code']] for f in overlap}}
    if strict and overlap:
        raise AppendError("%d selected orbits already have rows in %s; nothing done" % (len(overlap), TABLE))
    targets = [f for f in forms if f['hecke_orbit_code'] not in have]
    print("%d orbits to add (%d of degree <= 20, %d of degree > 20)"
          % (len(targets), sum(f['dim'] <= MAX_RING_DEGREE for f in targets), sum(f['dim'] > MAX_RING_DEGREE for f in targets)))

    # the rows, as build makes them
    small = [f for f in targets if f['dim'] <= MAX_RING_DEGREE]
    hnf = {}
    if hecke_nf_json:
        with open(hecke_nf_json) as F:
            for h in json.load(F):
                if h['hecke_orbit_code'] in by_code:
                    assert h['hecke_orbit_code'] not in hnf, h['hecke_orbit_code']
                    hnf[h['hecke_orbit_code']] = {c: h.get(c) for c in HNF_COLS}
    elif small:
        for h in db.smf_hecke_nf.search({'hecke_orbit_code': {'$in': [f['hecke_orbit_code'] for f in small]}}, HNF_COLS):
            assert h['hecke_orbit_code'] not in hnf, h['hecke_orbit_code']
            hnf[h['hecke_orbit_code']] = h
    rows, stats, no_ev = exact_part(small, hnf)
    nexact = len(rows)
    big = [f for f in targets if f['dim'] > MAX_RING_DEGREE]
    keys = set((f['level'], f['weight'][0], f['weight'][1], f['dim']) for f in big if f['family'] == 'K')
    orbits = read_balls(balls, keys) if keys else []
    B = ball_part(orbits, big, by_code)
    rows += B['rows']
    stats.update(B['stats'])
    problems = list(B['problems'])
    L = level1_part(level1_cbs, big) if level1_cbs else {'rows': [], 'stats': Counter(), 'matched': {}, 'problems': [], 'maxerr': 0.0}
    rows += L['rows']
    stats.update(L['stats'])
    problems += L['problems']
    without = no_ev + sorted(f['label'] for f in big if f['hecke_orbit_code'] not in B['matched'] and f['hecke_orbit_code'] not in L['matched'])
    print("degree <= 20: %d orbits, %d rows; %d without eigenvalues in smf_hecke_nf" % (len(small) - len(no_ev), nexact, len(no_ev)))
    print("degree > 20: %d orbits, %d omf5 run orbits read, %d matched, %d loaded (%d rows), %d problems, max error %.3g"
          % (len(big), len(orbits), len(B['matched']), sum(B['stats'].values()), len(B['rows']), len(problems), B['maxerr']))
    if level1_cbs:
        print("level 1, degree > 20: %d orbits loaded (%d rows), %d problems, max error %.3g"
              % (sum(L['stats'].values()), len(L['rows']), len(L['problems']), L['maxerr']))
    if without:
        print("%d selected orbits get no rows: %s%s" % (len(without), without[:20], ' ...' if len(without) > 20 else ''))

    # consistency: per orbit, embedding_index 1..dim; labels new
    per = defaultdict(list)
    for r in rows:
        per[r['hecke_orbit_code']].append(r['embedding_index'])
    for code, idx in per.items():
        if sorted(idx) != list(range(1, by_code[code]['dim'] + 1)):
            problems.append((by_code[code]['label'], 'embedding indices %s' % sorted(idx)))
    labs = [r['label'] for r in rows]
    if len(set(labs)) != len(labs):
        problems.append(('duplicate labels among the new rows',))
    clash = [r[0] for r in db._execute(SQL('SELECT label FROM smf_hecke_cc WHERE label = ANY(%s)'), [labs])] if labs else []
    if clash:
        problems.append(('labels already in %s' % TABLE, clash[:20]))
    for u in problems[:20]:
        print("   PROBLEM", u)
    if sample:
        summary['sample_check'] = sample_check(small, hnf, rows, sample)
        if summary['sample_check'] and summary['sample_check']['disagreements']:
            problems.append(('sample check disagreements', summary['sample_check']['disagreements'][:20]))

    # what would be inserted
    loaded = [f for f in targets if f['hecke_orbit_code'] in per]
    print("would insert %d rows for %d orbits:" % (len(rows), len(loaded)))
    rpw = Counter((r['family'], tuple(r['weight']), r['exact']) for r in rows)
    for (fam, wt, ex), v in sorted(rpw.items()):
        print("   %s %s %s: %d rows" % (fam, list(wt), 'exact' if ex else 'balls', v))
    for f in loaded[:show]:
        print("   %-28s code %-12d dim %-3d %s" % (f['label'], f['hecke_orbit_code'], f['dim'],
                                                  'exact' if f['dim'] <= MAX_RING_DEGREE else 'balls'))
    if len(loaded) > show:
        print("   ... and %d more orbits" % (len(loaded) - show))
    if rows:
        r = rows[0]
        print("   first row: %s" % {c: (v[:3] + ['...'] if isinstance(v, list) and len(v) > 3 else v) for c, v in r.items()})
    summary.update({'targets': len(targets), 'orbits_with_rows': len(loaded), 'rows': len(rows), 'exact_rows': nexact,
                    'ball_rows': len(B['rows']), 'level1_rows': len(L['rows']), 'level1_max_error_bound': L['maxerr'],
                    'without_rows': without, 'problems': problems,
                    'unmatched_run_orbits': B['unmatched'], 'without_root': B['notes'], 'duplicates': B['dups'],
                    'max_error_bound': B['maxerr'], 'orbits': [f['label'] for f in loaded],
                    'rows_by_weight': {'%s %s %s' % k_: v for k_, v in sorted(rpw.items())}})
    col_type = generate_column_types()
    write_datafile(base + '_hecke_cc.txt', rows, col_type)
    with open(base + '_summary.json', 'w') as F:
        json.dump(summary, F, indent=1, default=str)
    print("wrote %s_hecke_cc.txt (%d rows) and %s_summary.json" % (base, len(rows), base))
    if not apply:
        print("dry run: nothing written to the database; pass --apply to insert the rows")
        return summary

    # write
    if problems:
        raise AppendError("not writing: %d problems" % len(problems))
    if strict and (not_found or without):
        raise AppendError("not writing (--strict): %d labels not found, %d orbits without rows" % (len(not_found), len(without)))
    if not rows:
        print("nothing to insert")
        return summary
    tcodes = sorted(per)
    before = _state(db)
    if _count(db, 'hecke_orbit_code = ANY(%s)', [tcodes]):
        raise AppendError("rows for the target orbits appeared in %s since the check; nothing done" % TABLE)
    print("%s before: %d rows, max id %d, %d indexes" % (TABLE, before['rows'], before['max_id'], len(before['indexes'])))
    db[TABLE].copy_from(base + '_hecke_cc.txt', resort=False, reindex=False, restat=False)

    # read back
    after = _state(db)
    n = len(rows)
    old_rows = _count(db, 'id <= %s', [before['max_id']])
    new_rows = _count(db, 'id > %s', [before['max_id']])
    new_ours = _count(db, 'id > %s AND hecke_orbit_code = ANY(%s)', [before['max_id'], tcodes])
    new_labels = db._execute(SQL('SELECT COUNT(DISTINCT label) FROM smf_hecke_cc WHERE id > %s'), [before['max_id']]).fetchone()[0]
    got = dict(db._execute(SQL('SELECT hecke_orbit_code, COUNT(*) FROM smf_hecke_cc WHERE hecke_orbit_code = ANY(%s) '
                               'GROUP BY hecke_orbit_code'), [tcodes]).fetchall())
    checks = {'total = before + inserted': after['rows'] == before['rows'] + n,
              'existing rows kept (id <= old max id)': old_rows == before['rows'],
              'existing rows unchanged (fingerprint)': _fingerprint(db, before['max_id']) == before['fingerprint'],
              'new rows are the target orbits': new_rows == n and new_ours == n,
              'new labels distinct': new_labels == n,
              'rows per orbit = dim': all(got.get(c) == by_code[c]['dim'] for c in tcodes) and len(got) == len(tcodes),
              'indexes unchanged': after['indexes'] == before['indexes']}
    for c, ok in checks.items():
        print("   %s %s" % ('OK  ' if ok else 'FAIL', c))
    print("%s after: %d rows (+%d), %d orbits added" % (TABLE, after['rows'], after['rows'] - before['rows'], len(got)))
    if not all(checks.values()):
        raise AppendError("read-back failed; the new rows are those with id > %d" % before['max_id'])
    if L['rows']:
        # the level-1 rows are exact with an error bound: the descriptions of these columns say so
        desc = generate_column_desc()
        for c in ['exact', 'error_bound', 'embedding_root_real']:
            if db[TABLE].column_description(c) != desc[c]:
                db[TABLE].column_description(c, desc[c])
                print("   set the description of %s" % c)
    return summary


def _count_in(db, table, codes):
    from psycopg.sql import SQL, Identifier
    return db._execute(SQL('SELECT COUNT(*) FROM {} WHERE hecke_orbit_code = ANY(%s)').format(Identifier(table)), [codes]).fetchone()[0]


# ------------------------------------------------------------------ fix-error-bounds
def fix_error_bounds(balls, datafile=None, apply=False, expect_host=None):
    """Recompute error_bound of the stored ball rows (exact false) of smf_hecke_cc: for each orbit, the
    largest over its stored doubles d (lambda_p_normalized, lambda_p_square_normalized; not the root) of
    a bound for |x - d|, x in the omf5 ball of d (the runs of balls, matched as build does).  Only
    error_bound changes (update_from_file in place, keyed by id)."""
    sage_imports()
    from lmfdb import db
    from psycopg.sql import SQL
    base = datafile or 'smf_hecke_cc_error_bounds'
    user, addr = db._execute(SQL('SELECT current_user, inet_server_addr()')).fetchone()
    host = db.conn.info.host
    print("connected to host %s (%s) as %s" % (host, addr, user))
    if apply and expect_host is None:
        expect_host = 'grace'
    if expect_host and host != expect_host:
        raise AppendError("connected to %s, expected %s" % (host, expect_host))
    cols = ['id', 'label', 'hecke_orbit_code', 'embedding_index', 'embedding_root_real', 'embedding_root_imag',
            'lambda_p_normalized', 'lambda_p_square_normalized', 'error_bound']
    stored = defaultdict(list)
    for r in db._execute(SQL('SELECT ' + ', '.join(cols) + ' FROM smf_hecke_cc WHERE NOT exact')):
        stored[r[2]].append(dict(zip(cols, r)))
    nrows = sum(len(v) for v in stored.values())
    total_false = db._execute(SQL('SELECT COUNT(*) FROM smf_hecke_cc WHERE NOT exact')).fetchone()[0]
    print("%d rows with exact false (%d orbits); COUNT(*) %d" % (nrows, len(stored), total_false))
    forms = list(db.smf_newforms.search({'hecke_orbit_code': {'$in': sorted(stored)}}, NF_COLS))
    by_code = {f['hecke_orbit_code']: f for f in forms}
    keys = set((f['level'], f['weight'][0], f['weight'][1], f['dim']) for f in forms)
    B = ball_part(read_balls(balls, keys), forms, by_code)
    print("omf5 runs: %d orbits matched, %d problems" % (len(B['balls']), len(B['problems'])))

    def bound(rows, run):
        """the bound for the stored rows from the balls of one run; None if they do not fit"""
        e, mid = 0.0, True
        for r in rows:
            root, nv, nv2 = run[r['embedding_index'] - 1]
            pairs = [(nv.get(p), v) for p, v in zip(PRIMES, r['lambda_p_normalized'])] + \
                    [(nv2.get(p), v) for p, v in zip(SQ_PRIMES, r['lambda_p_square_normalized'] or [])] + \
                    [(root, [r['embedding_root_real'], r['embedding_root_imag']])]
            for x, v in pairs:
                if v is None or v[0] is None:
                    if x is not None and v is not None:
                        return None, False
                    continue
                if x is None or v[1] != 0.0:
                    return None, False
                d = float(v[0])
                if not x.contains_exact(x.parent()(d)) and abs(d - float(x.mid())) > 1e-12 * max(1.0, abs(d)):
                    return None, False
                mid = mid and d == float(x.mid())
                if x is not root:           # error_bound is for the eigenvalues only
                    e = max(e, double_error(x, d))
        return e, mid

    new, problems, notmid, olds = {}, list(B['problems']), [], []
    for code, rows in sorted(stored.items()):
        f = by_code.get(code)
        runs = B['balls'].get(code)
        if f is None or not runs:
            problems.append((f['label'] if f else code, 'no omf5 run'))
            continue
        if sorted(r['embedding_index'] for r in rows) != list(range(1, len(runs[0]) + 1)):
            problems.append((f['label'], 'embedding indices'))
            continue
        got = [bound(rows, run) for run in runs]
        ok = [g for g in got if g[0] is not None]
        if not ok:
            problems.append((f['label'], 'the stored values do not fit the balls of any run'))
            continue
        exact_mid = [g for g in ok if g[1]]
        if not exact_mid:
            notmid.append(f['label'])
        e = min(g[0] for g in (exact_mid or ok))    # every run containing the true values gives a bound
        olds.append(max(r['error_bound'] or 0.0 for r in rows))
        for r in rows:
            new[r['id']] = (r['label'], r['error_bound'], e)
    vals = sorted(set(v[2] for v in new.values()))
    print("orbits fixed: %d of %d (%d rows); problems %d; orbits whose stored doubles are not float(mid) of a run: %d"
          % (len(set(v[0].rsplit('.', 2)[0] for v in new.values())), len(stored), len(new), len(problems), len(notmid)))
    if olds:
        print("old error_bound: max %.3g; new error_bound: min %.3g, max %.3g; rows where new < old: %d"
              % (max(olds), vals[0], vals[-1], sum(1 for v in new.values() if v[1] is not None and v[2] < v[1])))
    for u in problems[:20]:
        print("   PROBLEM", u)
    for i in list(new)[:5]:
        print("   %s: %r -> %r" % new[i])
    # the old values (id|label|error_bound), never overwritten: a later run, e.g. a dry run after
    # --apply, would otherwise replace the only undo record of the in-place update
    backup = base + time.strftime('_backup_%Y%m%d_%H%M%S.txt')
    with open(backup, 'x') as F:
        F.write('id|label|error_bound\nbigint|text|double precision\n\n')
        for rows in stored.values():
            for r in sorted(rows, key=lambda r: r['id']):
                F.write('%d|%s|%s\n' % (r['id'], r['label'], '\\N' if r['error_bound'] is None else repr(r['error_bound'])))
    print("wrote %s (id, label, old error_bound of %d rows)" % (backup, nrows))
    with open(base + '_update.txt', 'w') as F:
        F.write('id|error_bound\nbigint|double precision\n\n')
        for i in sorted(new):
            F.write('%d|%r\n' % (i, new[i][2]))
    # read back the file
    back = {}
    with open(base + '_update.txt') as F:
        for line in list(F)[3:]:
            i, v = line.rstrip('\n').split('|')
            back[int(i)] = float(v)
    fileok = back == {i: v[2] for i, v in new.items()}
    print("wrote %s_update.txt (%d rows); read back: %s" % (base, len(back), 'OK' if fileok else 'MISMATCH'))
    summary = {'rows': len(new), 'orbits': len(stored), 'problems': problems, 'not_mid': notmid,
               'old_max': max(olds) if olds else None, 'new_min': vals[0] if vals else None, 'new_max': vals[-1] if vals else None}
    with open(base + '_summary.json', 'w') as F:
        json.dump(summary, F, indent=1, default=str)
    if not apply:
        print("dry run: nothing written to the database; pass --apply to update error_bound")
        return summary
    if problems or not fileok or len(new) != total_false:
        raise AppendError("not writing: %d problems, %d of %d rows" % (len(problems), len(new), total_false))
    before = db._execute(SQL('SELECT COUNT(*), COUNT(*) FILTER (WHERE exact AND error_bound IS NULL) FROM smf_hecke_cc')).fetchone()
    sum_before = _other_columns_checksum(db)
    db[TABLE].update_from_file(base + '_update.txt', 'id', inplace=True, reindex=False, restat=False)
    # read back
    cur = dict(db._execute(SQL('SELECT id, error_bound FROM smf_hecke_cc WHERE NOT exact')).fetchall())
    after = db._execute(SQL('SELECT COUNT(*), COUNT(*) FILTER (WHERE exact AND error_bound IS NULL) FROM smf_hecke_cc')).fetchone()
    sum_after = _other_columns_checksum(db)
    bad = [i for i, v in new.items() if cur.get(i) != v[2]]
    checks = {'rows unchanged in number': after[0] == before[0], 'exact rows still NULL': after[1] == before[1],
              'every ball row has the new error_bound': not bad and len(cur) == len(new),
              'every other column unchanged (checksum of the rows without error_bound)': sum_after == sum_before}
    for c, ok in checks.items():
        print("   %s %s" % ('OK  ' if ok else 'FAIL', c))
    if not all(checks.values()):
        raise AppendError("read-back failed: %d rows differ; backup %s" % (len(bad), backup))
    desc = generate_column_desc()
    for c in ['error_bound', 'embedding_root_real', 'embedding_root_imag']:
        db[TABLE].column_description(c, desc[c])
    print("column descriptions of error_bound, embedding_root_real/imag updated")
    return summary


def _other_columns_checksum(db):
    """(count, sum of hashtext) over the rows of smf_hecke_cc of all their columns but error_bound."""
    from psycopg.sql import SQL, Identifier
    cols = [c for c in ['id'] + list(generate_column_types()) if c != 'error_bound']
    q = SQL('SELECT COUNT(*), SUM(hashtext(ROW({}, {})::text)::bigint) FROM {}').format(
        SQL(', ').join(Identifier(c) for c in cols[:1]), SQL(', ').join(Identifier(c) for c in cols[1:]), Identifier(TABLE))
    n, h = db._execute(q).fetchone()
    return n, int(h)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest='cmd', required=True)
    e = sub.add_parser('extract')
    e.add_argument('out')
    e.add_argument('dirs', nargs='+')
    b = sub.add_parser('build')
    b.add_argument('--balls', nargs='*', default=[], help='json lines files written by extract')
    b.add_argument('--datafile', help='prefix of the output files (default ./smf_hecke_cc)')
    b.add_argument('--sample', type=int, default=60, help='orbits checked against WebNewform._embeddings')
    b.add_argument('--limit', type=int, help='only the first LIMIT orbits of degree <= 20 (testing)')
    b.add_argument('--level1-cbs', help='CovariantsBinarySextics data dir (k_j/ev_q.out) for the level-1 forms of degree > 20')
    b.add_argument('--apply', action='store_true', help='create the table and write the rows')
    a = sub.add_parser('append')
    a.add_argument('--labels', nargs='+', help='labels of newform orbits')
    a.add_argument('--label-file', help='file of labels (one per line, or a json list)')
    a.add_argument('--query', help='json query on smf_newforms, e.g. \'{"weight": [2, 0]}\' (AND with the labels)')
    a.add_argument('--all', action='store_true', dest='all_forms', help='every orbit of smf_newforms')
    a.add_argument('--balls', nargs='*', default=[], help='json lines files written by extract (degree > 20)')
    a.add_argument('--datafile', help='prefix of the output files (default ./smf_hecke_cc_append)')
    a.add_argument('--sample', type=int, default=60, help='orbits checked against WebNewform._embeddings')
    a.add_argument('--strict', action='store_true',
                   help='an orbit that already has rows is an error (default: reported and skipped); with --apply, '
                        'so are labels not found and orbits that get no rows')
    a.add_argument('--newforms-json', help='dry run on staged smf_newforms rows (json list) instead of smf_newforms')
    a.add_argument('--hecke-nf-json', help='dry run on staged smf_hecke_nf rows (json list) instead of smf_hecke_nf')
    a.add_argument('--expect-host', help='refuse unless the db host is this (default with --apply: grace)')
    a.add_argument('--show', type=int, default=200, help='orbits listed in the output')
    a.add_argument('--level1-cbs', help='CovariantsBinarySextics data dir (k_j/ev_q.out) for the level-1 forms of degree > 20')
    a.add_argument('--apply', action='store_true', help='insert the rows')
    x = sub.add_parser('fix-error-bounds')
    x.add_argument('--balls', nargs='+', required=True, help='json lines files written by extract (those of the build)')
    x.add_argument('--datafile', help='prefix of the output files (default ./smf_hecke_cc_error_bounds)')
    x.add_argument('--expect-host', help='refuse unless the db host is this (default with --apply: grace)')
    x.add_argument('--apply', action='store_true', help='update error_bound')
    args = parser.parse_args()
    if args.cmd == 'extract':
        extract(args.out, args.dirs)
    elif args.cmd == 'build':
        build(args.balls, args.datafile, args.sample, args.apply, args.limit, args.level1_cbs)
    elif args.cmd == 'fix-error-bounds':
        try:
            fix_error_bounds(args.balls, args.datafile, args.apply, args.expect_host)
        except AppendError as err:
            raise SystemExit("fix-error-bounds: %s" % err)
    else:
        try:
            append(args.labels, args.label_file, args.query, args.all_forms, args.balls, args.datafile, args.sample,
                   args.apply, args.strict, args.newforms_json, args.hecke_nf_json, args.expect_host, args.show,
                   args.level1_cbs)
        except AppendError as err:
            raise SystemExit("append: %s" % err)
