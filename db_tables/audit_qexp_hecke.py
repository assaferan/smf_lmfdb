"""
Check the stored Fourier coefficients against the stored Hecke eigenvalues, read-only.

For an orbit of dimension d with coefficients a(T) in K (smf_qexp_coeffs: one coefficient per class,
d rational coordinates, (j + 1) x d for weight det^k Sym^j), the d coordinate functions F_1, ..., F_d
span a space that T(p) must preserve, acting there with the characteristic polynomial of lambda_p
(smf_hecke_nf.lambda_p) over Q: T(p) F = lambda_p F gives T(p) F_e = sum_c L[c, e] F_c, L the matrix
of multiplication by lambda_p in the basis of the coordinates.  So the check needs neither the
basis nor the normalization of the coefficients.  For each prime p (good, or p || N) it computes
(T(p) F_c)(T) at the indices T where every term of the formula reads a stored class, solves for
the matrix A with T(p) F = A F there, and compares A.charpoly() with the charpoly of lambda_p.

T(p) at a good p: Poor-Yuen's formula, as qexp_vector.hecke and qexp_from_eigenforms.hecke,
    a(T; T(p) f) = a(p T) + p^(2k+j-3) a(T / p) + p^(k-2) sum_U adj(U)' a(U' T U / p) adj(U),
U = [[p, i N], [0, 1]] (i mod p) and [[1, 0], [0, p]].  At p || N: Lemma 4.4 of Poor-Shurman-Yuen,
arXiv:2302.00764 (as qexp_from_eigenforms._bad_images), with the same treatment of Sym^j:
    a(T; T(p) f) = a(p T) + p^(k-2) sum_x a(T[[1,0],[-x,p]] / p) + p^(k-2) sum_y a(T[[p,N M y],[0,1]] / p)
                 + p^(2k+j-3) a(T / p) + p^(k-3) e a(T[[a p, N],[c, p]] / p),
M = (N/p)^(-1) mod p, a p - c N/p = 1, e = p - 1 if p | 2 T_12 and -1 otherwise, each a(T[U] / p)
transformed by adj(U) as above.  Checked at level 70, weight (4, 2): T(2), T(5), T(7) reproduce
lambda_2, lambda_5, lambda_7 of 2.K.70.4.2.a.a, .b and .c.  p^2 | N is not implemented (reported).

Index convention (fill_qexp_short): t = (n, r, m) is T = [[n, r/2], [r/2, N m]]; a(t) from the class
key of reduce_signed_fast (scalar: a(t) = (s s_rep)^k a(key)) or, for j > 0, a(t) = act(a(rep), U) with
U = class_transform(t, rep, N).

    sage -python -m smf_lmfdb.db_tables.audit_qexp_hecke [--labels L ...] [--levels N ...]
        [--primes 2,3,5,7,11,13] [--indices 400] [--shard I/N] [--stage FILE.json ...] [--datafile PREFIX]

--stage: the coefficients of stage-2 files (or remove_qexp_orbit backups) instead of the db's, for
the orbits they have (the classes are the db's: the levels' smf_qexp_reduction rows must be loaded).
--shard I/N: the I-th of N interleaved parts of the levels, for running N processes in parallel.
Writes PREFIX.json (one entry per orbit and prime) and prints a summary; exit code 1 if an orbit fails (a prime with too few indices to decide is not a failure: 'undetermined').
"""
import argparse
import json
import os
import sys
from collections import Counter

from lmfdb import db
from sage.all import QQ, ZZ, Matrix, NumberField, PolynomialRing, prime_range, xgcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qexp_from_eigenforms import ring_basis  # noqa: E402
from qexp_classes import reduce_signed_fast as reduce_signed, class_transform, act  # noqa: E402

PRIMES = prime_range(100)


def ckey(qf, tag):
    return (tuple(int(x) for x in qf), (int(tag[0]), int(tag[1])))


class Level:
    """The classes of one level: reduction of any index to its stored representative (cached)."""

    def __init__(self, N, reps):
        self.N = N
        self.reps = reps                    # key -> (n, r, m) of the representative
        self.srep = {}
        self.cache = {}

    def lookup(self, t, vector):
        """(key, s) for scalar weight, (key, U) for j > 0; None if the class is not stored."""
        if (t, vector) not in self.cache:
            qf, tag, s = reduce_signed(t, self.N)
            key = ckey(qf, tag)
            if key not in self.reps:
                self.cache[(t, vector)] = None
            elif vector:
                self.cache[(t, vector)] = (key, class_transform(t, self.reps[key], self.N))
            else:
                if key not in self.srep:
                    _, _, s0 = reduce_signed(self.reps[key], self.N)
                    self.srep[key] = int(s0) if s0 else 1
                self.cache[(t, vector)] = (key, int(s))
        return self.cache[(t, vector)]


def index_of(T, N):
    """(n, r, m) of the matrix T, 'zero' if T is not the index of a nonzero coefficient of a cusp
    form of level N (not half-integral, N not dividing T_22, or not positive definite)."""
    if T[0, 0] not in ZZ or 2 * T[0, 1] not in ZZ or T[1, 1] not in ZZ or ZZ(T[1, 1]) % N:
        return 'zero'
    if T.det() <= 0 or T[0, 0] <= 0:
        return 'zero'
    return (int(T[0, 0]), int(2 * T[0, 1]), int(T[1, 1]) // N)


class Orbit:
    def __init__(self, level, k, j, co):
        self.L, self.k, self.j, self.co = level, k, j, co
        self.d = len(co[next(iter(co))][0]) if j else len(co[next(iter(co))])

    def a(self, T):
        """a(T) as a (j + 1) x d list of rationals; None if its class is not stored."""
        t = index_of(T, self.L.N)
        if t == 'zero':
            return [[0] * self.d for _ in range(self.j + 1)]
        hit = self.L.lookup(t, self.j > 0)
        if hit is None:
            return None
        key, x = hit
        c = self.co.get(key)
        if c is None:                       # a class of the level that this orbit does not store
            return None
        if self.j:
            if x is None:
                return None
            return act(c, x, self.k, self.j)
        s = x
        if s == 0:
            return [[0] * self.d] if self.k % 2 else [[self.L.srep[key] ** self.k * v for v in c]]
        return [[(s * self.L.srep[key]) ** self.k * v for v in c]]


def terms(p, N, k, j, T):
    """[(weight, argument matrix, U or None)]: T(p) a(T) = sum weight * adj(U)' a(argument) adj(U)."""
    out = [(1, p * T, None), (QQ(p) ** (2 * k + j - 3), T / p, None)]
    if N % p:
        Us = [Matrix(ZZ, [[p, i * N], [0, 1]]) for i in range(p)] + [Matrix(ZZ, [[1, 0], [0, p]])]
        out += [(QQ(p) ** (k - 2), U.transpose() * T * U / p, U) for U in Us]
        return out
    M = ZZ(N // p).inverse_mod(p)
    _, a, c = xgcd(ZZ(p), ZZ(N // p))
    c = -c
    assert a * p - c * (N // p) == 1
    Us = [Matrix(ZZ, [[1, 0], [-x, p]]) for x in range(p)] + [Matrix(ZZ, [[p, N * M * y], [0, 1]]) for y in range(p)]
    out += [(QQ(p) ** (k - 2), U.transpose() * T * U / p, U) for U in Us]
    e = (p - 1) if (2 * T[0, 1]) % p == 0 else -1
    U = Matrix(ZZ, [[a * p, N], [c, p]])
    out.append((e * QQ(p) ** (k - 3), U.transpose() * T * U / p, U))
    return out


def tp(orb, p, T):
    """(T(p) a)(T) as a (j + 1) x d list, or None if a term reads a class that is not stored."""
    N, k, j = orb.L.N, orb.k, orb.j
    s = [[QQ(0)] * orb.d for _ in range(j + 1)]
    for w, S, U in terms(p, N, k, j, T):
        x = orb.a(S)
        if x is None:
            return None
        if U is not None and j:
            x = _act_q(x, U.adjugate(), j)
        for i in range(j + 1):
            for c in range(orb.d):
                s[i][c] += w * x[i][c]
    return s


def _act_q(x, U, j):
    """act(x, U, 0, j) for rational entries."""
    den = 1
    for row in x:
        for v in row:
            den = den * QQ(v).denominator() // ZZ(den).gcd(QQ(v).denominator())
    y = act([[int(QQ(v) * den) for v in row] for row in x], U, 0, j)
    return [[QQ(v) / den for v in row] for row in y]


def indices(N, count):
    """Box indices (n, r, m) in order of n + m."""
    s = 2
    while True:
        for n in range(1, s):
            m = s - n
            R = int((4 * N * n * m) ** 0.5) + 1
            for r in range(-R, R + 1):
                if 4 * N * n * m - r * r > 0:
                    yield (n, r, m)
        s += 1
        if s > 200:
            return


def check_prime(orb, p, want, max_indices):
    N = orb.L.N
    X, Y, used, tried = [], [], 0, 0
    for (n, r, m) in indices(N, max_indices):
        tried += 1
        if tried > 40 * max_indices:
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
        if used >= max_indices:
            break
    if not X:
        return {'p': p, 'status': 'undetermined', 'indices': 0}
    Xm = Matrix(QQ, X).transpose()          # d x (rows of all indices)
    Ym = Matrix(QQ, Y).transpose()
    rk = Xm.rank()
    if rk < orb.d:
        return {'p': p, 'status': 'undetermined', 'indices': used, 'rank': int(rk)}
    A = Xm.solve_left(Ym) if Xm.nrows() else None
    if A * Xm != Ym:
        return {'p': p, 'status': 'FAIL: not T(p)-stable', 'indices': used}
    cp = A.charpoly()
    if cp != want:
        return {'p': p, 'status': 'FAIL: charpoly', 'indices': used, 'got': str(cp.factor()), 'want': str(want.factor())}
    return {'p': p, 'status': 'ok', 'indices': used}


def lambda_charpoly(h, p):
    poly = [QQ(c) for c in h['field_poly']]
    R = PolynomialRing(QQ, 'x')
    if len(poly) == 2:
        lam = QQ(h['lambda_p'][PRIMES.index(p)][0])
        return R.gen() - lam
    K = NumberField(R(poly), 'a')
    B = ring_basis(h, K)
    v = [QQ(c) for c in h['lambda_p'][PRIMES.index(p)]]
    lam = K(list(Matrix(QQ, [v]) * B)[0])
    return lam.charpoly('x')


def work(args):
    N, reps, jobs, primes, max_indices = args
    L = Level(N, reps)
    out = []
    for f, h, co in jobs:
        k, j = f['weight']
        orb = Orbit(L, k, j, co)
        for p in primes:
            if N % (p * p) == 0:
                out.append(dict(label=f['label'], p=p, status='skipped: p^2 | N'))
                continue
            lps = h.get('lambda_p') or []
            i = PRIMES.index(p)
            lp = lps[i] if i < len(lps) else None
            if lp is None or any(x is None for x in lp):
                out.append(dict(label=f['label'], p=p, status='skipped: lambda_p unknown'))
                continue
            try:
                res = check_prime(orb, p, lambda_charpoly(h, p), max_indices)
            except Exception as e:      # report, do not stop the audit
                res = {'p': p, 'status': 'error: %s' % e}
            out.append(dict(label=f['label'], **res))
    return out


def main(labels=None, levels=None, primes=(2, 3, 5, 7, 11, 13), max_indices=400, stage=None, datafile='audit_qexp_hecke', shard=None):
    staged = None
    if stage:
        staged = {}
        for fn in stage:
            D = json.load(open(fn))
            rows = D['coeffs'] if 'coeffs' in D else [r for o in D['orbits'] for r in o['coeffs']]
            for r in rows:
                staged.setdefault(int(r['hecke_orbit_code']), {})[ckey(r['qf_legendre'], r['qf_tag'])] = r['coeff']
            del D, rows
        codes = sorted(staged)
    else:
        codes = sorted({r['hecke_orbit_code'] for r in db.smf_qexp_coeffs.search({}, ['hecke_orbit_code'])})
    q = {'hecke_orbit_code': {'$in': codes}}
    if labels:
        q['label'] = {'$in': labels}
    if levels:
        q['level'] = {'$in': levels}
    forms = list(db.smf_newforms.search(q, ['label', 'hecke_orbit_code', 'level', 'weight', 'family']))
    by_level = {}
    for f in forms:
        assert f['family'] == 'K', f['label']
        h = db.smf_hecke_nf.lucky({'hecke_orbit_code': f['hecke_orbit_code']}, ['field_poly', 'lambda_p', 'hecke_ring_numerators', 'hecke_ring_denominators'])
        if h is None:
            print("%s: no smf_hecke_nf row, skipped" % f['label'])
            continue
        if staged is not None:
            co = staged[f['hecke_orbit_code']]
        else:
            co = {ckey(c['qf_legendre'], c['qf_tag']): c['coeff']
                  for c in db.smf_qexp_coeffs.search({'hecke_orbit_code': f['hecke_orbit_code']}, ['qf_legendre', 'qf_tag', 'coeff'])}
        by_level.setdefault(f['level'], []).append((f, h, co))
    args = []
    for N, jobs in sorted(by_level.items()):
        reps = {ckey(r['qf_legendre'], r['qf_tag']): (int(r['qf_orbit_rep'][0]), int(r['qf_orbit_rep'][1]), int(r['qf_orbit_rep'][2]) // N)
                for r in db.smf_qexp_reduction.search({'level': N, 'family': 'K'}, ['qf_legendre', 'qf_tag', 'qf_orbit_rep'])}
        args.append((N, reps, jobs, list(primes), max_indices))
    if shard:
        i, n = shard
        args = [a for t, a in enumerate(args) if t % n == i]
    print("%d orbits at %d levels" % (sum(len(a[2]) for a in args), len(args)), flush=True)
    res = []

    def report(out):
        for r in out:
            if not (r['status'] == 'ok' or r['status'].startswith('skipped') or r['status'] == 'undetermined'):
                print(json.dumps(r), flush=True)
    # one process: cypari2 is not fork-safe (forked workers crashed in qfauto); run --shard I/N in parallel instead
    for a in args:
        out = work(a)
        res += out
        report(out)
        print("level %d done" % a[0], flush=True)
    json.dump(res, open(datafile + '.json', 'w'))
    st = Counter(r['status'] for r in res)
    failed = sorted({r['label'] for r in res if r['status'].startswith('FAIL') or r['status'].startswith('error')})
    per_orbit = Counter()
    for r in res:
        if r['status'] == 'ok':
            per_orbit[r['label']] += 1
    unchecked = sorted({f['label'] for _, _, jobs, _, _ in args for f, _, _ in jobs} - set(per_orbit))
    print("statuses:", dict(st))
    print("orbits failing:", len(failed), failed[:50])
    print("orbits with no prime checked:", len(unchecked), unchecked[:50])
    print("wrote", datafile + '.json')
    return 1 if failed else 0


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--labels', nargs='*')
    ap.add_argument('--levels', nargs='*', type=int)
    ap.add_argument('--primes', default='2,3,5,7,11,13')
    ap.add_argument('--indices', type=int, default=400, help='indices used per orbit and prime (at most)')
    ap.add_argument('--shard', help='I/N: only the levels with index I mod N (run N processes in parallel)')
    ap.add_argument('--stage', nargs='+', help='stage-2 files or remove_qexp_orbit backups: their coefficients instead of the db')
    ap.add_argument('--datafile', default='audit_qexp_hecke')
    a = ap.parse_args()
    shard = tuple(int(x) for x in a.shard.split('/')) if a.shard else None
    sys.exit(main(a.labels, a.levels, [int(x) for x in a.primes.split(',')], a.indices, a.stage, a.datafile, shard))
