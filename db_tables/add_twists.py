"""
Twists of the Siegel newforms: the table smf_twists_nf and the twist columns of smf_newforms,
modelled on mf_twists_nf and the twist columns of mf_newforms.

Every newform has trivial character, so a twist that stays in the database is by the trivial
character or by a quadratic character chi_D (D a fundamental discriminant): f (x) chi_D has
character chi_D^2 = 1.  The forms g = f (x) chi_D are found in two steps.

  1. Traces.  g and f in the same family, of the same weight and dimension, with
     trace lambda_p(g) = chi_D(p) trace lambda_p(f) at every prime p good for both (at least
     MIN_PRIMES of them), for D made of the primes dividing 2 N_f N_g.  g = f gives the inner
     twists, D = 1 and g != f two orbits with equal traces (none is a twist).
  2. Eigenvalues.  A field isomorphism s: K_f -> K_g with s(lambda_p(f)) = chi_D(p) lambda_p(g)
     at every prime good for both with eigenvalues in smf_hecke_nf (at least MIN_PRIMES of
     them).  For g = f, s is an automorphism of K_f: s = 1 is a self-twist, s != 1 an inner
     twist that is not a self-twist.

A candidate of step 1 that step 2 cannot test (a form of dimension > 20 has no eigenvalues in
smf_hecke_nf) is not written; the forms involved get NULL (or -1, as in mf_newforms) in the
columns it could change.  A relation confirmed at the primes p < 100 is not a proof: the first
entry of inner_twists (1 in mf_newforms, where the twists are proved) is 0, except for the
trivial twist.

Twist classes are the connected components of the confirmed twists.  The twist class label (and
minimal_twist) is the form of least level in the class, the least label among those.  It is a
statement about all newforms, not just the stored ones, only when every form of lower level that
could be a twist is stored:
  - level 1: always (the class has nothing of lower level);
  - family K, type G (generic, so each twist is paramodular, of level its conductor): every
    newspace of family K, the same weight and level < N is stored with its forms (num_forms set,
    or no new cusp forms); the box is closed under lowering the level, so this holds in it;
  - otherwise (lifts, whose twists need not be paramodular, and families P, S above level 1):
    not known; is_twist_minimal, minimal_twist and the twist class columns are NULL.

From the lmfdb root:
    sage -python -m smf_lmfdb.db_tables.add_twists [--datafile F]            # dry run
    sage -python -m smf_lmfdb.db_tables.add_twists --apply --backup B.json   # write
    sage -python -m smf_lmfdb.db_tables.add_twists --refresh [--apply --backup B.json]
        # once smf_twists_nf exists: recompute everything, write only the differences
        # (forms loaded after the first --apply, and the classes and columns they change)
"""
import argparse
import json
import os
from collections import Counter, defaultdict
from itertools import combinations

from lmfdb import db
from sage.all import QQ, ZZ, NumberField, PolynomialRing, fundamental_discriminant, kronecker_symbol, prime_range, prod

from smf_lmfdb.db_tables.fix_sk_traces import write_update_file

MIN_PRIMES = 10
PRIMES = prime_range(10**4)
TABLE = 'smf_twists_nf'
NF_COLS = ['id', 'label', 'level', 'weight', 'family', 'dim', 'aut_rep_type', 'char_order', 'trace_lambda_p']
HNF_COLS = ['label', 'field_poly', 'hecke_ring_power_basis', 'hecke_ring_numerators', 'hecke_ring_denominators', 'lambda_p']

TWIST_COLS = {
    'conductor': ('integer', 'conductor of the twisting character (|D|, or 1)'),
    'degree': ('integer', 'degree of the twisting character orbit (always 1)'),
    'multiplicity': ('smallint', 'number of characters in the twisting character orbit taking the source to the target orbit (always 1)'),
    'order': ('integer', 'order of the twisting character (1 or 2)'),
    'parity': ('smallint', 'parity of the twisting character (1 even, -1 odd)'),
    'self_twist_disc': ('integer', '1 for the trivial twist, D for a self-twist by chi_D, 0 otherwise'),
    'source_char_orbit': ('smallint', 'character orbit index of the source (always 1)'),
    'source_dim': ('integer', 'dimension of the source newform orbit'),
    'source_hecke_orbit': ('integer', 'Hecke orbit index of the source (1 for a, 2 for b, ...)'),
    'source_is_minimal': ('boolean', 'whether the source is twist minimal (NULL if not known)'),
    'source_label': ('text', 'label of the source newform orbit'),
    'source_level': ('integer', 'level of the source'),
    'target_char_orbit': ('smallint', 'character orbit index of the target (always 1)'),
    'target_dim': ('integer', 'dimension of the target newform orbit'),
    'target_hecke_orbit': ('integer', 'Hecke orbit index of the target'),
    'target_is_minimal': ('boolean', 'whether the target is twist minimal (NULL if not known)'),
    'target_label': ('text', 'label of the target newform orbit'),
    'target_level': ('integer', 'level of the target'),
    'twist_class_label': ('text', 'label of the minimal twist of the twist class (NULL if not known)'),
    'twist_class_level': ('integer', 'level of the minimal twist (NULL if not known)'),
    'twisting_char_label': ('text', 'label of the twisting character orbit'),
    'twisting_char_orbit': ('smallint', 'index of the twisting character orbit'),
    'weight': ('smallint[]', 'weight [k, j]'),
}
TABLE_DESC = ('Twists of Siegel newform orbits by Dirichlet characters, between orbits in smf_newforms '
              '(all of trivial character, so the characters are trivial or quadratic), confirmed on the '
              'eigenvalues of smf_hecke_nf at the primes p < 100 good for both')

NEW_NF_COLS = {
    'inner_twist_count': ('integer', 'number of inner twists, the trivial twist included (-1 if not known)'),
    'inner_twists': ('integer[]', 'the inner twists [b, multiplicity, modulus, character orbit index, parity, order, self-twist disc], b = 0 for a twist confirmed numerically (1: trivial twist)'),
    'self_twist_discs': ('integer[]', 'the discriminants D != 1 of the self-twists by chi_D'),
    'is_self_twist': ('boolean', 'whether the form has a self-twist by a nontrivial character'),
    'self_twist_type': ('smallint', '0 none, 1 by D < 0 only, 2 by D > 0 only, 3 both'),
    'is_cm': ('boolean', 'whether the form has a self-twist by chi_D with D < 0'),
    'is_rm': ('boolean', 'whether the form has a self-twist by chi_D with D > 0'),
    'cm_discs': ('integer[]', 'the discriminants D < 0 of the self-twists'),
    'rm_discs': ('integer[]', 'the discriminants D > 0 of the self-twists'),
    'has_non_self_twist': ('smallint', '1 if the form has an inner twist that is not a self-twist, 0 if not, -1 if not known'),
    'is_twist_minimal': ('boolean', 'whether the level of the form is least in its twist class (NULL if not known)'),
    'minimal_twist': ('text', 'label of the minimal twist of the form (NULL if not known)'),
}


def hecke_orbit_index(label):
    """ 'a' -> 1, 'b' -> 2, ..., 'z' -> 26, 'ba' -> 27: the last part of a label """
    n = 0
    for c in label.split('.')[-1]:
        n = 26 * n + (ord(c) - ord('a'))
    return n + 1


def good_traces(r):
    return {p: t for p, t in zip(PRIMES, r.get('trace_lambda_p') or []) if t is not None and r['level'] % p}


def discriminants(*levels):
    """ the fundamental discriminants D != 1 made of primes dividing 2 * levels """
    bad = sorted(set(ZZ(2 * prod(levels)).prime_factors()))
    out = set()
    for n in range(len(bad) + 1):
        for S in combinations(bad, n):
            for s in (1, -1):
                D = fundamental_discriminant(s * prod(S, ZZ(1)))
                if D != 1:
                    out.add(int(D))
    return sorted(out, key=lambda D: (abs(D), D))


def trace_candidates(f, g, tf, tg):
    """ the D (1 for no character, only when g != f) with trace_g(p) = chi_D(p) trace_f(p) at the
    primes good for both (at least MIN_PRIMES); for g = f, at least 3 primes with chi_D(p) = -1 """
    ps = [p for p in tf if p in tg and g['level'] % p]
    if len(ps) < MIN_PRIMES or any(abs(tf[p]) != abs(tg[p]) for p in ps):
        return []
    same = f['label'] == g['label']
    out = []
    for D in ([] if same else [1]) + discriminants(f['level'], g['level']):
        if same and sum(1 for p in ps if kronecker_symbol(D, p) == -1) < 3:
            continue
        if all(tg[p] == kronecker_symbol(D, p) * tf[p] for p in ps):
            out.append(D)
    return out


class Eigen:
    """ the eigenvalues lambda_p in smf_hecke_nf of a form, in its field K """
    x = PolynomialRing(QQ, 'x').gen()

    def __init__(self, h, level):
        poly = sum(QQ(c) * self.x**i for i, c in enumerate(h['field_poly']))
        self.degree = poly.degree()
        self.K = QQ if self.degree == 1 else NumberField(poly, 'a')
        if self.degree == 1:
            basis = [QQ(1)]
        elif h.get('hecke_ring_power_basis'):
            basis = [self.K.gen()**i for i in range(self.degree)]
        else:
            a = self.K.gen()
            basis = [sum(QQ(c) * a**i for i, c in enumerate(num)) / den
                     for num, den in zip(h['hecke_ring_numerators'], h['hecke_ring_denominators'])]
        self.vals = {}
        for p, c in zip(PRIMES, h.get('lambda_p') or []):
            if level % p == 0 or c is None or (isinstance(c, list) and any(t is None for t in c)):
                continue
            self.vals[p] = sum(QQ(t) * b for t, b in zip(c, basis))


def confirm(ef, eg, D, same):
    """ the maps s: K_f -> K_g with s(lambda_p(f)) = chi_D(p) lambda_p(g) at the primes with both
    eigenvalues (None if fewer than MIN_PRIMES): a list of 'id' / 'other' """
    ps = [p for p in ef.vals if p in eg.vals]
    if len(ps) < MIN_PRIMES or ef.degree != eg.degree:
        return None
    if ef.degree == 1:
        return ['id'] if all(QQ(eg.vals[p]) == kronecker_symbol(D, p) * QQ(ef.vals[p]) for p in ps) else []
    out = []
    for s in ef.K.embeddings(eg.K):
        if all(s(ef.vals[p]) == kronecker_symbol(D, p) * eg.vals[p] for p in ps):
            out.append('id' if same and s(ef.K.gen()) == ef.K.gen() else 'other')
    return out


def find_twists(rows, eigen):
    """ rows: smf_newforms rows; eigen(label) -> Eigen or None.
    Returns (confirmed, unconfirmed, rejected): confirmed {(f, g, D): 'id'/'other'} with
    g = f (x) chi_D (both orders for f != g), unconfirmed / rejected lists of (f, g, D). """
    buckets = defaultdict(list)
    for r in rows:
        buckets[(r['family'], tuple(r['weight']), r['dim'])].append(r)
    tr = {r['label']: good_traces(r) for r in rows}
    confirmed, unconfirmed, rejected = {}, [], []
    for rs in buckets.values():
        for f, g in list(combinations(rs, 2)) + [(r, r) for r in rs]:
            Ds = trace_candidates(f, g, tr[f['label']], tr[g['label']])
            if not Ds:
                continue
            same = f['label'] == g['label']
            ef, eg = eigen(f['label']), eigen(g['label'])
            for D in Ds:
                res = confirm(ef, eg, D, same) if ef and eg else None
                key = (f['label'], g['label'], D)
                if res is None:
                    unconfirmed.append(key)
                elif not res:
                    rejected.append(key)
                else:
                    assert D != 1, "%s and %s have the same eigenvalues" % (f['label'], g['label'])
                    assert len(res) == 1 and f['aut_rep_type'] == g['aut_rep_type'], key
                    confirmed[key] = res[0]
                    if not same:
                        confirmed[(g['label'], f['label'], D)] = res[0]
    return confirmed, unconfirmed, rejected


def incomplete_levels(spaces):
    """ {(family, weight): the levels N (up to the largest stored) whose newspace is not stored with
    its forms: missing, or num_forms NULL with new cusp forms} """
    by = defaultdict(dict)
    for s in spaces:
        by[(s['family'], tuple(s['weight']))][s['level']] = s.get('num_forms') is not None or not s.get('new_cusp_dim')
    return {key: {N for N in range(1, max(levels) + 1) if not levels.get(N)} for key, levels in by.items()}


def twist_level_possible(M, N):
    """ whether a generic form of level M can be a quadratic twist of one of level N: at a prime p
    where one level has exponent 0 the other is the conductor of an unramified representation
    twisted by a ramified quadratic character, of exponent 4 (8 at p = 2) """
    for p in ZZ(M * N).prime_factors():
        a, b = ZZ(M).valuation(p), ZZ(N).valuation(p)
        if a != b and min(a, b) == 0 and max(a, b) < (8 if p == 2 else 4):
            return False
    return True


def classes(rows, confirmed, unconfirmed, incomplete):
    """ {label: (is_twist_minimal, minimal_twist, class level)} (None where not known) """
    byl = {r['label']: r for r in rows}
    parent = {l: l for l in byl}

    def root(l):
        while parent[l] != l:
            parent[l] = parent[parent[l]]
            l = parent[l]
        return l
    for f, g, D in confirmed:
        parent[root(f)] = root(g)
    comp = defaultdict(list)
    for l in byl:
        comp[root(l)].append(l)
    doubt = {l for f, g, D in unconfirmed for l in (f, g)}
    out = {}
    for ls in comp.values():
        key = lambda l: (byl[l]['level'], hecke_orbit_index(l), l)
        m = min(ls, key=key)
        lev = byl[m]['level']
        for l in ls:
            r = byl[l]
            if r['level'] == 1:
                known = True
            elif r['family'] == 'K' and all(byl[x]['aut_rep_type'] == 'G' for x in ls):
                gaps = incomplete.get(('K', tuple(r['weight'])))
                known = gaps is not None and not doubt.intersection(ls) and \
                    not any(M < lev and twist_level_possible(M, lev) for M in gaps)
            else:
                known = False
            out[l] = (r['level'] == lev, m, lev) if known else (None, None, None)
    return out


def char_data():
    """ {D: (label, orbit index)} for the quadratic characters, from char_dirichlet """
    out = {1: ('1.a', 1)}
    for c in db.char_dirichlet.search({'order': 2, 'is_primitive': True}, ['label', 'orbit', 'conductor', 'is_even']):
        D = c['conductor'] * (1 if c['is_even'] else -1)
        if fundamental_discriminant(D) == D:
            out[D] = (c['label'], c['orbit'])
    return out


def build(rows, confirmed, unconfirmed, cls, chars):
    """ the smf_twists_nf rows and the new smf_newforms columns """
    byl = {r['label']: r for r in rows}
    twists = []
    for f in byl:
        twists.append((f, f, 1, 'id'))
    twists += [(f, g, D, s) for (f, g, D), s in confirmed.items()]
    out = []
    for f, g, D, s in sorted(twists, key=lambda t: (t[0], abs(t[2]), t[2], t[1])):
        F, G = byl[f], byl[g]
        lab, orb = chars[D]
        out.append({'conductor': abs(D), 'degree': 1, 'multiplicity': 1, 'order': 1 if D == 1 else 2,
                    'parity': 1 if D > 0 else -1,
                    'self_twist_disc': 1 if D == 1 else (D if f == g and s == 'id' else 0),
                    'source_char_orbit': 1, 'source_dim': F['dim'], 'source_hecke_orbit': hecke_orbit_index(f),
                    'source_is_minimal': cls[f][0], 'source_label': f, 'source_level': F['level'],
                    'target_char_orbit': 1, 'target_dim': G['dim'], 'target_hecke_orbit': hecke_orbit_index(g),
                    'target_is_minimal': cls[g][0], 'target_label': g, 'target_level': G['level'],
                    'twist_class_label': cls[f][1], 'twist_class_level': cls[f][2],
                    'twisting_char_label': lab, 'twisting_char_orbit': orb, 'weight': list(F['weight'])})
    doubt_inner = {f for f, g, D in unconfirmed if f == g}
    nf = {}
    for f, r in byl.items():
        inner = [(D, s) for (a, b, D), s in confirmed.items() if a == f and b == f]
        selfd = sorted((D for D, s in inner if s == 'id'), key=lambda D: (abs(D), D))
        known = f not in doubt_inner
        it = [[1, 1, 1, 1, 1, 1, 1]] + [[0, 1, abs(D), chars[D][1], 1 if D > 0 else -1, 2, D if s == 'id' else 0]
                                        for D, s in sorted(inner, key=lambda t: (abs(t[0]), t[0]))]
        cm, rm = [D for D in selfd if D < 0], [D for D in selfd if D > 0]
        nf[f] = {'id': r['id'], 'label': f,
                 'inner_twist_count': len(it) if known else -1,
                 'inner_twists': it if known else None,
                 'self_twist_discs': selfd if known else None,
                 'is_self_twist': bool(selfd) if known else None,
                 'self_twist_type': (bool(cm) + 2 * bool(rm)) if known else None,
                 'is_cm': bool(cm) if known else None, 'is_rm': bool(rm) if known else None,
                 'cm_discs': cm if known else None, 'rm_discs': rm if known else None,
                 'has_non_self_twist': int(any(s == 'other' for D, s in inner)) if known else -1,
                 'is_twist_minimal': cls[f][0], 'minimal_twist': cls[f][1]}
    return out, nf


TW_KEY = ('source_label', 'target_label', 'twisting_char_label')


def refresh_tables(datafile, twists, nf, apply=False, backup=None):
    """Bring smf_twists_nf and the twist columns of smf_newforms up to date with the computed
    twists and nf, writing only the rows that differ: the smf_twists_nf rows that changed or are
    gone are deleted and the new values inserted; the smf_newforms rows whose twist columns differ
    are updated.  The backup holds the old values of every row touched."""
    T, table = db[TABLE], db.smf_newforms
    cols, tcols = list(NEW_NF_COLS), list(TWIST_COLS)
    assert all(c in table.search_cols for c in cols), "run --apply first"

    def key(r):
        return tuple(r[c] for c in TW_KEY)
    old, new = {}, {}
    for r in T.search({}, tcols):
        assert key(r) not in old, ("duplicate smf_twists_nf row", key(r))
        old[key(r)] = r
    for r in twists:
        assert key(r) not in new, ("duplicate computed twist", key(r))
        new[key(r)] = {c: r.get(c) for c in tcols}
    gone = sorted(k for k in old if old[k] != new.get(k))
    add = sorted(k for k in new if new[k] != old.get(k))
    cur = {r['label']: r for r in table.search({}, ['id', 'label'] + cols)}
    assert set(cur) == set(nf), "smf_newforms changed during the run"
    changed = [nf[lab] for lab in sorted(nf) if any(cur[lab].get(c) != nf[lab][c] for c in cols)]
    print("refresh: smf_twists_nf %d rows now, %d computed: delete %d, insert %d (%d new keys, %d changed)"
          % (len(old), len(new), len(gone), len(add), sum(1 for k in add if k not in old), sum(1 for k in add if k in old)))
    print("refresh: smf_newforms rows whose twist columns change: %d: %s"
          % (len(changed), [r['label'] for r in changed][:40]))
    with open(datafile + '_refresh.json', 'w') as F:
        json.dump({'delete': [old[k] for k in gone], 'insert': [new[k] for k in add],
                   'newforms_old': [cur[r['label']] for r in changed], 'newforms_new': changed}, F, default=str)
    print("wrote %s_refresh.json" % datafile)
    if not apply:
        print("dry run; pass --apply --backup FILE to write")
        return
    if not backup:
        raise ValueError("--apply needs --backup")
    if os.path.exists(backup):
        raise ValueError("%s exists; not overwriting a backup" % backup)
    with open(backup, 'w') as F:
        json.dump({'smf_twists_nf_deleted': [old[k] for k in gone], 'smf_twists_nf_inserted_keys': add,
                   'smf_newforms_old': [cur[r['label']] for r in changed]}, F, default=str)
    print("backed up to %s" % backup)
    for k in gone:
        T.delete(dict(zip(TW_KEY, k)), restat=False)
    if add:
        # copies: insert_many stamps the new ids onto the dictionaries it is given
        T.insert_many([dict(new[k]) for k in add], restat=False)
    T.stats.refresh_stats()
    if changed:
        fname = datafile + '_newforms.txt'
        write_update_file(fname, table, 'id', changed, cols)
        table.update_from_file(fname, label_col='id')
    got_t = {key(r): r for r in T.search({}, tcols)}
    got = {r['label']: r for r in table.search({}, ['label'] + cols)}
    bad = [lab for lab in nf if any(got[lab].get(c) != nf[lab][c] for c in cols)]
    print("read back: smf_newforms %d mismatching rows; smf_twists_nf %d rows (expected %d), equal: %s"
          % (len(bad), len(got_t), len(new), got_t == new))
    assert not bad and got_t == new, bad[:10]


def main(datafile='smf_twists', apply=False, backup=None, refresh=False):
    rows = list(db.smf_newforms.search({}, NF_COLS))
    assert all(r['char_order'] == 1 for r in rows), "a form of nontrivial character"
    hnf = {h['label']: h for h in db.smf_hecke_nf.search({'lambda_p': {'$exists': True}}, HNF_COLS)}
    level = {r['label']: r['level'] for r in rows}
    cache = {}

    def eigen(label):
        if label not in cache:
            cache[label] = Eigen(hnf[label], level[label]) if label in hnf else None
        return cache[label]
    confirmed, unconfirmed, rejected = find_twists(rows, eigen)
    spaces = list(db.smf_newspaces.search({'family': 'K'}, ['family', 'weight', 'level', 'num_forms', 'new_cusp_dim']))
    incomplete = incomplete_levels(spaces)
    cls = classes(rows, confirmed, unconfirmed, incomplete)
    chars = char_data()
    missing = {abs(D) for (f, g, D) in confirmed} - {abs(D) for D in chars}
    assert not missing, "no character orbit for %s" % sorted(missing)
    twists, nf = build(rows, confirmed, unconfirmed, cls, chars)

    pairs = {(f, g, D) for (f, g, D), s in confirmed.items() if f != g}
    inner = Counter(s for (f, g, D), s in confirmed.items() if f == g)
    print("%d forms; %d with eigenvalues in smf_hecke_nf" % (len(rows), len(hnf)))
    print("twists f -> g != f confirmed: %d (%d unordered pairs), by D: %s"
          % (len(pairs), len(pairs) // 2, dict(Counter(D for f, g, D in pairs if f < g))))
    print("  same level: %d, different: %d" % (sum(1 for f, g, D in pairs if f < g and level[f] == level[g]),
                                               sum(1 for f, g, D in pairs if f < g and level[f] != level[g])))
    print("inner twists (D != 1): self-twists %d, others %d" % (inner['id'], inner['other']))
    for (f, g, D), s in sorted(confirmed.items()):
        if f == g:
            print("   %s  chi_%d  %s" % (f, D, 'self-twist' if s == 'id' else 'inner twist'))
    print("trace candidates not testable (no eigenvalues): %d: %s" % (len(unconfirmed), unconfirmed[:20]))
    print("trace candidates rejected by the eigenvalues: %d: %s" % (len(rejected), rejected[:20]))
    c = Counter((r['family'], r['aut_rep_type'], nf[r['label']]['is_twist_minimal']) for r in rows)
    print("is_twist_minimal by family, type:", dict(sorted(c.items(), key=str)))
    print("incomplete family K levels (first 8) for the weights with forms:",
          {'%s' % (k[1],): sorted(v)[:8] for k, v in sorted(incomplete.items()) if any(tuple(r['weight']) == k[1] for r in rows)})
    print("smf_twists_nf rows: %d (trivial %d)" % (len(twists), len(rows)))
    with open(datafile + '.json', 'w') as F:
        json.dump({'twists': twists, 'newforms': list(nf.values()), 'unconfirmed': unconfirmed,
                   'rejected': rejected}, F)
    print("wrote %s.json" % datafile)
    if refresh:
        return refresh_tables(datafile, twists, nf, apply=apply, backup=backup)
    if not apply:
        print("dry run; pass --apply --backup FILE to write")
        return

    if not backup:
        raise ValueError("--apply needs --backup")
    if os.path.exists(backup):
        raise ValueError("%s exists; not overwriting a backup" % backup)
    table = db.smf_newforms
    present = [c for c in NEW_NF_COLS if c in table.search_cols]
    assert TABLE not in db.tablenames, "%s exists" % TABLE
    with open(backup, 'w') as F:
        json.dump({'table_existed': False, 'columns_present': present,
                   'rows': list(table.search({}, ['id', 'label'] + present))}, F)
    print("backed up to %s (columns present: %s)" % (backup, present))

    db.create_table(TABLE, {t: [c for c, (tt, d) in TWIST_COLS.items() if tt == t] for t in {tt for tt, d in TWIST_COLS.values()}},
                    None, table_description=TABLE_DESC, col_description={c: d for c, (t, d) in TWIST_COLS.items()},
                    sort=['source_label', 'conductor', 'target_label'])
    T = db[TABLE]
    T.insert_many(twists)
    T.create_index(['source_label'])
    T.create_index(['source_label', 'target_label'])
    for c, (t, d) in NEW_NF_COLS.items():
        if c not in table.search_cols:
            table.add_column(c, t, description=d)
    cols = list(NEW_NF_COLS)
    fname = datafile + '_newforms.txt'
    write_update_file(fname, table, 'id', list(nf.values()), cols)
    table.update_from_file(fname, label_col='id')

    got = {r['label']: r for r in table.search({}, ['label'] + cols)}
    bad = [l for l in nf if any(got[l].get(c) != nf[l][c] for c in cols)]
    n = T.count()
    print("read back: smf_newforms %d mismatching rows; %s %d rows (expected %d)" % (len(bad), TABLE, n, len(twists)))
    assert not bad and n == len(twists), bad[:10]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--datafile", default="smf_twists")
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--backup", help="JSON file for the current values (must not exist)")
    parser.add_argument("--refresh", action="store_true", help="smf_twists_nf exists: write only the differences")
    args = parser.parse_args()
    main(datafile=args.datafile, apply=args.apply, backup=args.backup, refresh=args.refresh)
