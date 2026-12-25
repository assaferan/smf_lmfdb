"""
The local data at the primes p dividing the level N of the paramodular newforms of weight (2, 0)
(family K, all levels squarefree): the Saito-Kurokawa (Gritsenko) lifts (type P) at every p | N,
and the nonlifts (type G) at the p | N where the stored Fourier coefficients decide T(p).

Conventions (Roberts-Schmidt, as add_bad_primes / bad_primes_local for k >= 3).  At p || N, with
eps the Atkin-Lehner sign of F at p, the Euler factor of the spin L-function is

    Q_p(x) = 1 - (lambda + p^(k-3) eps) x + (p mu + p^(2k-3)) x^2 + p^(3k-5) eps x^3,
    p^(k-3) eps lambda + mu + p^(2k-5) + p^(2k-6) = 0,

lambda the eigenvalue of T(p), mu that of T_{1,0}(p^2) (Poor-Shurman-Yuen, arXiv:2302.00764,
Lemma 4.5 and its proof, from Roberts-Schmidt, Local newforms for GSp(4), LNM 1918, and Schmidt,
Iwahori-spherical representations of GSp(4) and Siegel modular forms of degree 2 with square-free
level, J. Math. Soc. Japan 57 (2005), p. 248).  For k = 2:

    c = lambda + eps / p   (an integer: a_p of the spin L-function),
    mu = -(eps c + 1) / p,
    Q_p(x) = 1 - c x + (p mu + p) x^2 + eps p x^3.

lambda and mu are NOT integers at k = 2: the p^(k-3) term of T(p) at p || N
(PSY Lemma 4.4, integral only for k >= 3) gives lambda in (1/p) Z.

Sources:
  * P: the classical newform f of weight 2 and level N (related_objects), Fricke sign +1, with
    a_p(f) = -w_p(f) and w_p(f) = eps_p(F) (checked here against mf_newforms); the Euler factor is
    (1 - x)(1 - p x)(1 - a_p(f) x), so c = 1 + p - eps, lambda = (p + 1)(p - eps) / p,
    mu = -eps (p + 1) / p.  The same formula, lambda = c - eps p^(k-3) with
    c = p^(k-2) + p^(k-1) - eps p^(k-2), reproduces every stored value of weight (3, 0), (4, 0),
    (5, 0) at squarefree levels (4781 lambda and 4781 mu values, 2026-12-25).
  * G at p <= 13 (levels 249 at 3 and 295 at 5): T(p) of Poor-Shurman-Yuen Lemma 4.4
    (audit_qexp_hecke.terms) on the stored Fourier coefficients, at the indices where every term
    reads a stored class; the value must be a scalar with c integral.  Checked against the bad
    Euler factor of the genus 2 curves of that conductor in g2c_curves when one matches.
  * G at p > 13: filled only for the orbits proven paramodular, 277, 353 and 587 (the orbit with
    eps = -1): Brumer, Pacetti, Poor, Tornaria, Voight, Yuen, On the paramodularity of typical abelian
    surfaces, arXiv:1805.10873, prove that the genus 2 curves 277.a, 353.a and 587.a (minus sign) have
    the spin L-function of these orbits, so Q_p is the curve's bad factor in g2c_curves.  The other
    G orbits at p > 13 are not filled (reported, with the value the matching curve would give).

Checks: every P trace written equals sum_{m | n} sigma_1(n/m) Tr a_m(f) (L(F, s) = zeta(s-1) zeta(s) L(f, s),
mf_newforms.traces); P: w_p(f) = eps_p(F) and a_p(f) = -w_p(f); G: scalar, c integral, and the g2c bad factor if a
class of the conductor matches.

Columns (the weight >= 3 bad-prime load, add_bad_primes, set the same ones):
  always (--lambda none, the default):
    smf_newforms.traces, smf_hecke_nf.an: the Dirichlet coefficients a_n at the n not prime to N
        whose bad primes are all filled, a_n = a_m * prod_p a_{p^e}, from Q_p (integers); only
        entries that are NULL now are written (a stored entry that differs is reported, not changed);
    smf_hecke_nf.lambda_p_square_0/1/2: NULLed at p | N if not NULL (none are expected at k = 2).
  --lambda rational (needs a site change, see below):
    smf_hecke_nf.lambda_p, lambda_p_square at p | N, p < 100: the Hecke ring coordinates of the
        rational lambda, mu as strings 'a/b' (jsonb).  The numeric[] columns (trace_lambda_p,
        trace_lambda_p_square, trace_display, smf_newspaces.cusp_*_lambda_p*) cannot hold 8/3
        exactly and are not written.
The site (web_newform.hecke_eigenvalue -> raw_typeset_ev, PolynomialRing(ZZ)) cannot typeset a
rational coordinate: --lambda rational needs QQ there first.

Usage (from a directory with the read-only config link; writes nothing to the db without --apply):
    sage -python -m smf_lmfdb.db_tables.add_weight2_bad_primes [--lambda none|rational] [--datafile PREFIX]
    ... --apply        (host grace; only with the user's approval)
Writes PREFIX_plan.json (every cell change: table, id, label, column, index, old, new; the local
data per form and prime; the checks), PREFIX_newforms.txt, PREFIX_hecke_nf.txt (update_from_file
files, whole columns of the changed rows), PREFIX_summary.json.
"""
import argparse
import json
from collections import Counter

from lmfdb import db
from sage.all import QQ, ZZ, Matrix, divisors, factor, gcd, prime_divisors, prime_range, sigma

from smf_lmfdb.db_tables.add_bad_primes import Ring
from smf_lmfdb.db_tables.audit_qexp_hecke import Level, Orbit, ckey, indices, tp
from smf_lmfdb.db_tables.bad_primes_local import prime_power_coefficients
from smf_lmfdb.db_tables.fix_sk_traces import write_update_file

PRIMES = prime_range(1000)
K_WT = 2
G_MAX_P = 13            # G orbits: T(p) from the Fourier coefficients only for p <= 13
# G orbits proven paramodular (BPPTVY, arXiv:1805.10873): label -> isogeny class of the genus 2 curve
PROVEN_PARAMODULAR = {'2.K.277.2.0.a.a': '277.a', '2.K.353.2.0.a.a': '353.a', '2.K.587.2.0.a.a': '587.a'}
MAX_INDICES = 400
NF_COLS = ['traces']
HNF_COLS_NONE = ['an', 'lambda_p_square_0', 'lambda_p_square_1', 'lambda_p_square_2']
HNF_COLS_RATIONAL = HNF_COLS_NONE + ['lambda_p', 'lambda_p_square']


def local_k2(p, eps, c):
    """(lambda, mu, Euler factor [1, b1, b2, b3]) at p || N, weight (2, 0), from c = a_p."""
    c, p = QQ(c), QQ(p)
    lam = c - eps / p
    mu = -(eps * c + 1) / p
    fac = [1, -c, p * mu + p, eps * p]
    # the relation p^(k-3) eps lambda + mu + p^(2k-5) + p^(2k-6) = 0 at k = 2
    assert eps * lam / p + mu + 1 / p + 1 / p**2 == 0
    return lam, mu, fac


def fc_tp(N, code, p):
    """(lambda, indices used) of T(p) on the stored Fourier coefficients of a rational orbit."""
    reps = {ckey(r['qf_legendre'], r['qf_tag']): (int(r['qf_orbit_rep'][0]), int(r['qf_orbit_rep'][1]), int(r['qf_orbit_rep'][2]) // N)
            for r in db.smf_qexp_reduction.search({'level': N, 'family': 'K'}, ['qf_legendre', 'qf_tag', 'qf_orbit_rep'])}
    co = {ckey(c['qf_legendre'], c['qf_tag']): c['coeff']
          for c in db.smf_qexp_coeffs.search({'hecke_orbit_code': code}, ['qf_legendre', 'qf_tag', 'coeff'])}
    if not co:
        return None, 0, 'no Fourier coefficients'
    orb = Orbit(Level(N, reps), K_WT, 0, co)
    X, Y, used, tried = [], [], 0, 0
    for (n, r, m) in indices(N, MAX_INDICES):
        tried += 1
        if tried > 40 * MAX_INDICES:
            break
        T = Matrix(QQ, [[n, QQ(r) / 2], [QQ(r) / 2, N * m]])
        x = orb.a(T)
        if x is None:
            continue
        y = tp(orb, p, T)
        if y is None:
            continue
        X += x
        Y += y
        used += 1
        if used >= MAX_INDICES:
            break
    if not X:
        return None, 0, 'no index decides T(p)'
    Xm, Ym = Matrix(QQ, X).transpose(), Matrix(QQ, Y).transpose()
    if Xm.rank() < orb.d:
        return None, used, 'rank %d < %d' % (Xm.rank(), orb.d)
    A = Xm.solve_left(Ym)
    if A * Xm != Ym:
        return None, used, 'not T(p)-stable'
    if A != A[0, 0] * A.parent().identity_matrix():
        return None, used, 'not a scalar'
    nonzero = sum(1 for v in X if any(t != 0 for t in v))
    return QQ(A[0, 0]), used, 'ok (%d indices with a(T) != 0)' % nonzero


def g2c_bad_factor(N, p, good):
    """The bad L-factor at p (g2c_curves.bad_lfactors) of the isogeny class of genus 2 curves of
    conductor N whose a_q (q in good, from the class's L-function) match, or None."""
    hits = {}
    for c in db.g2c_curves.search({'cond': N}, ['label', 'class', 'bad_lfactors']):
        if c['class'] in hits:
            continue
        Lh = db.lfunc_instances.lucky({'url': 'Genus2Curve/Q/' + c['class'].replace('.', '/')}, 'Lhash')
        ef = db.lfunc_lfunctions.lucky({'Lhash': Lh}, 'euler_factors') if Lh else None
        if not ef:
            continue
        qs = [q for q in good if good[q] is not None and PRIMES.index(q) < len(ef)]
        if qs and all(-ef[PRIMES.index(q)][1] == good[q] for q in qs):
            bl = c['bad_lfactors'] or []
            if isinstance(bl, str):          # a text column: '[[3,[1,2,0,-3]],...]'
                bl = json.loads(bl)
            hits[c['class']] = next(((c['label'], fac) for pp, fac in bl if pp == p), None)
    hits = {k: v for k, v in hits.items() if v is not None}
    if len(hits) != 1:
        return None, 'g2c classes matching: %d' % len(hits)
    return list(hits.values())[0], 'ok'


def g2c_info(N, p, eps, good):
    """For a G orbit not filled: the value the bad factor of the matching genus 2 curve would give
    (information only; conjectural unless the curve is proven paramodular)."""
    g2, why = g2c_bad_factor(N, p, good)
    if not g2:
        return {'g2c': why}
    lab, fac = g2
    fac = list(fac) + [0] * (4 - len(fac))
    out = {'g2c': 'ok', 'g2c_curve': lab, 'g2c_factor': fac[:4]}
    if fac[3] != eps * p:
        out['g2c_note'] = 'x^3 coefficient is not eps p'
        return out
    lam, mu, mine = local_k2(p, eps, -fac[1])
    out.update({'lambda_if_paramodular': str(lam), 'mu_if_paramodular': str(mu), 'factor_agrees': [int(x) for x in mine] == fac[:4]})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument('--lambda', dest='lam', choices=['none', 'rational'], default='none')
    ap.add_argument('--datafile', default='w2_bad_primes')
    ap.add_argument('--apply', action='store_true')
    args = ap.parse_args()

    forms = list(db.smf_newforms.search({'family': 'K', 'weight': [K_WT, 0]},
                                        ['id', 'label', 'level', 'dim', 'aut_rep_type', 'hecke_orbit_code', 'atkin_lehner_eigenvals',
                                         'related_objects', 'traces', 'trace_lambda_p', 'trace_lambda_p_square']))
    hnf = {h['hecke_orbit_code']: h for h in db.smf_hecke_nf.search(
        {'hecke_orbit_code': {'$in': [f['hecke_orbit_code'] for f in forms]}},
        ['id', 'label', 'hecke_orbit_code', 'field_poly', 'lambda_p', 'lambda_p_square', 'lambda_p_square_0',
         'lambda_p_square_1', 'lambda_p_square_2', 'an', 'hecke_ring_numerators', 'hecke_ring_denominators'])}
    cmf_labels = []
    for f in forms:
        rel = [r for r in (f['related_objects'] or []) if 'ModularForm/GL2/Q/holomorphic' in r]
        f['cmf'] = '.'.join(rel[0].split('/')[-4:]) if len(rel) == 1 else None
        if f['cmf']:
            cmf_labels.append(f['cmf'])
    cmf = {g['label']: g for g in db.mf_newforms.search({'label': {'$in': cmf_labels}},
                                                        ['label', 'level', 'weight', 'dim', 'char_orbit_index', 'fricke_eigenval',
                                                         'atkin_lehner_eigenvals', 'traces'])}

    stats, notes = Counter(), []
    plan = {'local': [], 'changes': [], 'open': [], 'checks': []}
    nf_rows, hnf_rows = [], []
    for f in sorted(forms, key=lambda f: (f['level'], f['label'])):
        N, d, t = f['level'], f['dim'], f['aut_rep_type']
        assert all(N % (p * p) for p in prime_divisors(N)), (f['label'], 'level not squarefree')
        eps = dict(f['atkin_lehner_eigenvals'])
        h = hnf.get(f['hecke_orbit_code'])
        local = {}
        if t == 'P':
            g = cmf.get(f['cmf'])
            assert g is not None, (f['label'], 'no classical source', f['related_objects'])
            assert (g['level'], g['weight'], g['dim'], g['char_orbit_index'], g['fricke_eigenval']) == (N, 2, d, 1, 1), (f['label'], g['label'])
            w = dict(g['atkin_lehner_eigenvals'])
            for p in prime_divisors(N):
                assert w[p] == eps[p], (f['label'], g['label'], p, 'eps_p(F) != w_p(f)')
                assert g['traces'][p - 1] == -w[p] * d, (f['label'], g['label'], p, 'a_p(f) != -w_p(f)')
                local[p] = local_k2(p, eps[p], 1 + p - eps[p])
                plan['local'].append({'label': f['label'], 'p': p, 'type': 'P', 'eps': eps[p], 'source': g['label'],
                                      'lambda': str(local[p][0]), 'mu': str(local[p][1]), 'euler_factor': [str(x) for x in local[p][2]]})
            stats['P orbits'] += 1
            stats['P (orbit, p) pairs'] += len(local)
        elif t == 'G':
            good = {q: f['traces'][q - 1] for q in prime_range(30) if N % q and f['traces'] and q <= len(f['traces'])}
            for p in prime_divisors(N):
                if p > G_MAX_P and f['label'] in PROVEN_PARAMODULAR:
                    assert d == 1 and p == N, f['label']
                    g2, why2 = g2c_bad_factor(N, p, good)
                    assert g2, (f['label'], why2)
                    lab, fac = g2
                    assert lab.rsplit('.', 2)[0] == PROVEN_PARAMODULAR[f['label']], (f['label'], lab)
                    fac = list(fac) + [0] * (4 - len(fac))
                    assert fac[3] == eps[p] * p, (f['label'], fac, 'x^3 coefficient is not eps p')
                    local[p] = local_k2(p, eps[p], -fac[1])
                    assert [int(x) for x in local[p][2]] == fac[:4], (f['label'], fac, local[p][2])
                    plan['checks'].append({'label': f['label'], 'p': p, 'eps': eps[p], 'status': 'proven paramodular',
                                           'g2c_curve': lab, 'g2c_factor': fac[:4], 'lambda': str(local[p][0])})
                    plan['local'].append({'label': f['label'], 'p': p, 'type': 'G', 'eps': eps[p],
                                          'source': 'g2c %s bad factor (paramodular: arXiv:1805.10873)' % lab,
                                          'lambda': str(local[p][0]), 'mu': str(local[p][1]), 'euler_factor': [str(x) for x in local[p][2]]})
                    stats['G (orbit, p) filled: proven paramodular'] += 1
                    continue
                if p > G_MAX_P:
                    plan['open'].append(dict({'label': f['label'], 'N': N, 'p': p, 'eps': eps[p]}, **g2c_info(N, p, eps[p], good)))
                    stats['G (orbit, p): p > 13, not filled'] += 1
                    continue
                assert d == 1, f['label']
                lam, used, why = fc_tp(N, f['hecke_orbit_code'], p)
                chk = {'label': f['label'], 'p': p, 'eps': eps[p], 'indices': used, 'status': why, 'lambda': str(lam)}
                if lam is None:
                    chk.update(g2c_info(N, p, eps[p], good))
                    stats['G (orbit, p): Fourier coefficients do not decide T(p)'] += 1
                    plan['checks'].append(chk)
                    continue
                c = lam + QQ(eps[p]) / p
                assert c in ZZ, (f['label'], p, lam, 'c not integral')
                local[p] = local_k2(p, eps[p], c)
                g2, why2 = g2c_bad_factor(N, p, good)
                chk['g2c'] = why2
                if g2:
                    lab, fac = g2
                    # g2c stores the factor in the variable T as [1, b1, b2, ...] (trailing zeros dropped)
                    mine = [int(x) for x in local[p][2]]
                    while mine and mine[-1] == 0:
                        mine.pop()
                    chk['g2c_curve'], chk['g2c_factor'], chk['ours'] = lab, fac, mine
                    chk['g2c_agrees'] = (list(fac) == mine)
                    assert chk['g2c_agrees'], chk
                plan['checks'].append(chk)
                plan['local'].append({'label': f['label'], 'p': p, 'type': 'G', 'eps': eps[p], 'source': 'Fourier coefficients (%s)' % why,
                                      'lambda': str(local[p][0]), 'mu': str(local[p][1]), 'euler_factor': [str(x) for x in local[p][2]]})
                stats['G (orbit, p) filled'] += 1
        else:
            stats['type %s skipped' % t] += 1
            continue
        if not local:
            continue
        ring = Ring(h) if h else None
        bad = set(prime_divisors(N))
        ppc = {p: prime_power_coefficients(local[p][2], 12) for p in local}

        def bad_part(n):
            """(m, val): n = m * (bad part), val = prod a_{p^e} over the bad p, or None if one is not filled."""
            m, val = n, QQ(1)
            for p, e in factor(n):
                if p in bad:
                    if p not in local:
                        return None
                    val *= ppc[p][e]
                    m //= p**e
            return m, val

        def change(table, row_id, label, col, i, old, new):
            plan['changes'].append({'table': table, 'id': row_id, 'label': label, 'column': col, 'index': i,
                                    'old': old, 'new': new})
            stats['cells: %s.%s' % (table, col)] += 1

        # smf_newforms.traces (n = 1..len): val rational, so the trace is val * Tr(a_m)
        tr = list(f['traces'] or [])
        changed = False
        for n in range(2, len(tr) + 1):
            if gcd(n, N) == 1:
                continue
            bp = bad_part(n)
            if bp is None:
                continue
            m, val = bp
            am = d if m == 1 else tr[m - 1]
            if am is None:
                stats['traces: cofactor NULL'] += 1
                continue
            new = val * am
            assert new in ZZ
            new = int(new)
            if t == 'P':
                # independent check: L(F, s) = zeta(s - 1) zeta(s) L(f, s), so Tr a_n(F) = sum_{m | n} sigma_1(n/m) Tr a_m(f)
                g = cmf[f['cmf']]
                if n <= len(g['traces']):
                    want = sum(sigma(n // m, 1) * g['traces'][m - 1] for m in divisors(n))
                    assert new == want, (f['label'], n, new, want)
                    stats['traces: checked against zeta(s-1) zeta(s) L(f, s)'] += 1
            if tr[n - 1] is None:
                change('smf_newforms', f['id'], f['label'], 'traces', n - 1, None, new)
                tr[n - 1] = new
                changed = True
            elif tr[n - 1] != new:
                notes.append(('stored trace differs', f['label'], n, tr[n - 1], new))
                stats['traces: stored value differs (kept)'] += 1
            else:
                stats['traces: stored value agrees'] += 1
        if changed:
            nf_rows.append({'id': f['id'], 'traces': tr})
        if h is None:
            stats['orbits without smf_hecke_nf'] += 1
            continue
        hrow = {'id': h['id']}
        hchanged = False
        an = list(h['an'] or [])
        one = ring.coords(QQ(1))
        for n in range(2, len(an) + 1):
            if gcd(n, N) == 1:
                continue
            bp = bad_part(n)
            if bp is None:
                continue
            m, val = bp
            am = one if m == 1 else an[m - 1]
            if am in (None, 'NULL'):
                stats['an: cofactor NULL'] += 1
                continue
            new = [val * QQ(x) for x in am]
            assert all(x in ZZ for x in new)
            new = [int(x) for x in new]
            if an[n - 1] in (None, 'NULL'):
                change('smf_hecke_nf', h['id'], h['label'], 'an', n - 1, an[n - 1], new)
                an[n - 1] = new
                hchanged = True
            elif [int(x) for x in an[n - 1]] != new:
                notes.append(('stored an differs', h['label'], n, an[n - 1], new))
                stats['an: stored value differs (kept)'] += 1
            else:
                stats['an: stored value agrees'] += 1
        hrow['an'] = an
        for col in ('lambda_p_square_0', 'lambda_p_square_1', 'lambda_p_square_2'):
            v = h.get(col)
            hrow[col] = v
            if v is None:
                continue
            v = list(v)
            for p in local:
                i = PRIMES.index(p)
                if i < len(v) and v[i] not in (None, 'NULL'):
                    change('smf_hecke_nf', h['id'], h['label'], col, i, v[i], 'NULL')
                    v[i] = 'NULL'
                    hchanged = True
            hrow[col] = v
        for col, k in (('lambda_p', 0), ('lambda_p_square', 1)):
            v = list(h.get(col) or [])
            if args.lam == 'rational':
                for p in local:
                    i = PRIMES.index(p)
                    if p >= 100:
                        continue
                    while len(v) <= i:
                        v.append('NULL')     # lambda_p is indexed by the primes < 100 (25 entries)
                    new = [str(local[p][k] * QQ(x)) for x in one]
                    if v[i] in (None, 'NULL'):
                        change('smf_hecke_nf', h['id'], h['label'], col, i, v[i], new)
                        v[i] = new
                        hchanged = True
                    else:
                        notes.append(('stored %s not NULL (kept)' % col, h['label'], p, v[i], new))
                        stats['%s: stored value not NULL (kept)' % col] += 1
            hrow[col] = v if v else h.get(col)
        if hchanged:
            hnf_rows.append(hrow)

    summary = {'lambda_encoding': args.lam, 'stats': dict(stats), 'notes': notes[:200],
               'rows': {'smf_newforms': len(nf_rows), 'smf_hecke_nf': len(hnf_rows)}, 'open_G': plan['open'],
               'G_checks': plan['checks']}
    print(json.dumps(summary, indent=1, default=str))
    base = args.datafile
    json.dump(plan, open(base + '_plan.json', 'w'), default=str, indent=0)
    json.dump(summary, open(base + '_summary.json', 'w'), default=str, indent=1)
    hcols = HNF_COLS_RATIONAL if args.lam == 'rational' else HNF_COLS_NONE
    write_update_file(base + '_newforms.txt', db.smf_newforms, 'id', nf_rows, NF_COLS)
    write_update_file(base + '_hecke_nf.txt', db.smf_hecke_nf, 'id', hnf_rows, hcols)
    if not args.apply:
        print("dry run: nothing written to the database")
        return
    assert db.conn.info.host == 'grace', db.conn.info.host
    # update_from_file builds replacement tables (undo with reload_revert(); see psycodict-reload-revert notes)
    db.smf_newforms.update_from_file(base + '_newforms.txt', label_col='id')
    db.smf_hecke_nf.update_from_file(base + '_hecke_nf.txt', label_col='id')
    print("updated; now run fill_trace_tables.py")


if __name__ == '__main__':
    main()
