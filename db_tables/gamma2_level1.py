"""
The eigensystems of level 1 in the spaces 2.P.2.k.j.a (Gamma[2] = Gamma_2[2], family P, level 2).

Each level stores only its new eigenforms, as for classical modular forms.  An eigensystem of
S_{k,j}(Gamma[2]) (or of its Eisenstein part) whose Hecke eigenvalues at the odd primes are those of a
form of level 1 (2.P.1.k.j.a.x: a Saito-Kurokawa lift P, a non-lift G, a Siegel F or Klingen Q
Eisenstein series) is old: it is not a newform of level 2.  Such an eigensystem occurs in
S_{k,j}(Gamma[2]) in the S6-isotypic part s[6] (the level 1 forms themselves, already counted in
old_*_dim) and in other pieces (for instance s[4,2] + s[2,2,2] for the Saito-Kurokawa lifts, of
multiplicity 9 + 5 = 14); this module finds those and moves their dimension, multiplicity * dim, from
new_*_dim to old_*_dim.  The old dimension of a type T is then the sum over the level 1 forms f of type
T of dim(f) (the s[6] part) + multiplicity * dim (the other pieces), which check_old verifies.

Used by add_gamma2_forms (the forms it loads) and cleanup_gamma2_level1 (the rows already stored).

Matching.  A level 1 row is matched on its trace_lambda_p (traces of lambda_p, p = 2, 3, 5, ...; for a
rational form without trace_lambda_p, the lambda_p of smf_hecke_nf): the traces at the odd primes of the
level 2 eigensystem must be the next entries of the level 1 list after p = 2, in order, for at least
MIN_PRIMES primes, or up to the end of a shorter level 1 list (at least MIN_SHORT primes).  Up to MAX_SKIP entries of the level 1 list may be
skipped between two matches: the list of 2.P.1.20.0.a.d holds lambda at the prime powers 2, 3, 4, 5, 7,
9, 11, 13, ... (the extra entries lambda(4), lambda(9) are skipped).  The dimensions must agree, the
types must agree (asserted), and a level 2 eigensystem matches at most one level 1 form and a level 1
form at most one level 2 eigensystem of a space (asserted).
"""
from collections import Counter

from sage.all import ZZ

from lmfdb import db

LEVEL1_COLS = ['label', 'aut_rep_type', 'dim', 'trace_lambda_p', 'hecke_orbit_code']
MIN_PRIMES = 8      # primes compared, or all of a shorter level 1 list ...
MIN_SHORT = 4       # ... but at least these
MAX_SKIP = 4

# type -> (new column, old column, total column) of smf_newspaces
TYPE_COLS = {'P': ('new_cusp_P_dim', 'old_cusp_P_dim', 'cusp_P_dim'),
             'G': ('new_cusp_G_dim', 'old_cusp_G_dim', 'cusp_G_dim'),
             'Y': ('new_cusp_Y_dim', 'old_cusp_Y_dim', 'cusp_Y_dim'),
             'F': ('new_eis_F_dim', 'old_eis_F_dim', 'eis_F_dim'),
             'Q': ('new_eis_Q_dim', 'old_eis_Q_dim', 'eis_Q_dim')}
CUSP, EIS = 'PGY', 'FQ'
DIM_COLUMNS = sorted({c for v in TYPE_COLS.values() for c in v[:2]}) + [
    'new_cusp_dim', 'old_cusp_dim', 'new_eis_dim', 'old_eis_dim', 'new_total_dim', 'old_total_dim']


def _int(x):
    if x is None or x == 'NULL':
        return None
    if isinstance(x, (list, tuple)):          # a smf_hecke_nf entry [c] of a rational form
        return ZZ(x[0]) if len(x) == 1 else None
    return ZZ(x)


def level1_forms(k, j):
    """The level 1 forms 2.P.1.k.j.a.x, each with 'seq': its list of lambda_p traces (p = 2, 3, ...)."""
    forms = list(db.smf_newforms.search({'family': 'P', 'level': 1, 'weight': [k, j]}, LEVEL1_COLS))
    for f in forms:
        seq = f['trace_lambda_p']
        if not seq and f['dim'] == 1:
            h = db.smf_hecke_nf.lucky({'hecke_orbit_code': f['hecke_orbit_code']}, ['lambda_p'])
            seq = h and h.get('lambda_p')
        f['seq'] = [_int(x) for x in seq] if seq else None
    return forms


def odd_traces(trace_lambda_p):
    """The traces of lambda_p at p = 3, 5, 7, ... of a level 2 eigensystem (p = 2 dropped)."""
    out = []
    for x in trace_lambda_p[1:]:
        x = _int(x)
        if x is None:
            break
        out.append(x)
    return out


def follows(v, L):
    """Whether v (traces at 3, 5, 7, ...) runs along L (the level 1 list without p = 2): equal to
    the entries of L in order, up to MAX_SKIP skipped entries of L, for MIN_PRIMES primes (or all of v),
    or to the end of L with at least MIN_SHORT primes."""
    i = skips = 0
    for x in L:
        if i == len(v) or i >= MIN_PRIMES:
            return True
        if x is not None and x == v[i]:
            i += 1
        elif i == 0:
            return False
        else:
            skips += 1
            if skips > MAX_SKIP:
                return False
    return i == len(v) or i >= min(MIN_PRIMES, len(v)) or i >= MIN_SHORT


def match_level1(trace_lambda_p, dim, typ, forms, where=''):
    """The level 1 form with the eigensystem of a level 2 one (its traces of lambda_p), or None."""
    v = odd_traces(trace_lambda_p)
    cands = [f for f in forms if f['dim'] == dim and f['seq'] and follows(v, f['seq'][1:])]
    assert len(cands) <= 1, "%s: several level 1 forms match: %s" % (where, [f['label'] for f in cands])
    if not cands:
        return None
    f = cands[0]
    assert f['aut_rep_type'] == typ, "%s: of type %s, its level 1 match %s is of type %s" % (where, typ, f['label'], f['aut_rep_type'])
    return f


def assert_distinct(matches, where=''):
    """matches: [(level 2 name, level 1 label)]; a level 1 form matches at most once."""
    c = Counter(l1 for _, l1 in matches)
    dup = [l for l, n in c.items() if n > 1]
    assert not dup, "%s: level 1 forms matched by several eigensystems: %s" % (where, dup)


def dims_after(s, moved):
    """The dimension columns of the space s after moving moved[T] (multiplicity * dim of the level 1
    eigensystems of type T not yet moved) from new to old.  Checks new + old = total per type."""
    out = {}
    for T, (cn, co, ct) in TYPE_COLS.items():
        n, o, t = (s.get(cn) or 0), (s.get(co) or 0), (s.get(ct) or 0)
        assert n + o == t, "%s: %s + %s != %s before (%s + %s != %s)" % (s['label'], cn, co, ct, n, o, t)
        m = moved.get(T, 0)
        assert 0 <= m <= n, "%s: cannot move %s of %s = %s" % (s['label'], m, cn, n)
        out[cn], out[co] = n - m, o + m
    for part, types in (('cusp', CUSP), ('eis', EIS)):
        out['new_%s_dim' % part] = sum(out[TYPE_COLS[T][0]] for T in types)
        out['old_%s_dim' % part] = sum(out[TYPE_COLS[T][1]] for T in types)
        assert out['new_%s_dim' % part] + out['old_%s_dim' % part] == (s.get('%s_dim' % part) or 0), (s['label'], part)
    out['new_total_dim'] = out['new_cusp_dim'] + out['new_eis_dim']
    out['old_total_dim'] = out['old_cusp_dim'] + out['old_eis_dim']
    assert out['new_total_dim'] + out['old_total_dim'] == s['total_dim'], s['label']
    return {c: int(out[c]) for c in DIM_COLUMNS}


def check_old(after, forms, contrib, types=None):
    """{T: [old_T_dim after, expected]} with expected = sum of dim over the level 1 forms of type T
    (their s[6] part) + contrib[T] (multiplicity * dim of their level 2 eigensystems).  types: only
    these (where every eigensystem of the type is known)."""
    out = {}
    for T, (_, co, _) in TYPE_COLS.items():
        if types is not None and T not in types:
            continue
        exp = sum(f['dim'] for f in forms if f['aut_rep_type'] == T) + contrib.get(T, 0)
        out[T] = [after[co], int(exp)]
    return out


def space_traces(rows):
    """num_forms and traces of the space (the sum of multiplicity * traces) from its newform rows, as
    fill_trace_tables; [] if no rows."""
    if not rows:
        return 0, None
    nmax = min(len(r['traces']) for r in rows)
    tr = []
    for n in range(nmax):
        vals = [r['traces'][n] for r in rows]
        if any(v is None or v == 'NULL' for v in vals):
            tr.append(None)
        else:
            tr.append(int(sum((r.get('multiplicity') or 1) * ZZ(v) for r, v in zip(rows, vals))))
    return len(rows), tr
