"""Right kernels over a number field Kd of matrices whose rows are  c * R0 - mu * R1  with R0, R1
rational and c, mu in Kd constant on a block of rows: the systems T(p) f = lambda_p f of
qexp_from_eigenforms.eigenforms_from_db.

Sage's (and PARI's) kernel over a number field of degree d > 2 is Gaussian elimination with
number field arithmetic, whose coefficients swell: about a day for 270 columns over a field of
degree 15.  Here the kernel is computed modulo primes l (in F_l[x]/(g) = prod F_l[x]/(g_i), g the
defining polynomial of Kd, one kernel over each finite field F_l[x]/(g_i) with PARI's FFM_ker),
the line is normalized as Sage's echelonized kernel basis (first nonzero coordinate 1), the
coordinates in the power basis of Kd are lifted by CRT and rational reconstruction, and the
result is checked exactly over Kd on every row.

Correctness: modulo a prime P of Kd at which the integral rows reduce, rank can only drop, so
dim ker mod P >= dim ker over Kd.  Hence a kernel of dimension 1 mod P and an exact nonzero
vector of the kernel prove that the kernel over Kd is exactly that line; a kernel of dimension 0
mod P proves it is 0.  Kernel dimensions > 1 (only reported, they decide nothing but the next
prime to add) are the minimum over two primes: upper bounds, equal to the true ones but for
finitely many P."""
import functools
import random
import time
from sage.all import QQ, ZZ, Matrix, pari, next_prime, lcm

# The primes are chosen with a private generator, and PARI's random state (factormod uses it) is
# restored on exit: the caller's later computations (bnfinit, unit searches) draw random numbers,
# and their results (a normalization) must not depend on whether this module ran.
_RNG = random.Random(20261218)


def _keep_pari_rand(f):
    @functools.wraps(f)
    def g(*a, **kw):
        st = pari.getrand()
        try:
            return f(*a, **kw)
        finally:
            pari.setrand(st)
    return g

_GP = pari(" ".join("""(Z0s, Z1s, cs, mus, g, l, one) ->
  my(F = factormod(g, l), dims, res, d = poldegree(g), v, j0, out, j0s);
  if (vecmax(F[,2]) > 1, return(0));
  if (one, F = Mat(F[1,]));
  dims = vector(#F~); res = vector(#F~); j0s = vector(#F~);
  for (i = 1, #F~,
    my(t = ffgen(F[i,1]), o = t^0, M, K);
    M = matconcat(vector(#Z0s, j, subst(cs[j], variable(g), t) * o * Z0s[j] - subst(mus[j], variable(g), t) * Z1s[j])~);
    K = matker(M);
    dims[i] = #K;
    if (#K == 1,
      v = K[,1];
      j0 = 1; while (v[j0] == 0, j0++);
      v = v / v[j0];
      j0s[i] = j0;
      res[i] = apply(z -> Mod(Pol(z.pol) * Mod(1, l), F[i,1]), v~)));
  if (one || vecmax(dims) != 1 || vecmin(dims) != 1 || vecmax(j0s) != vecmin(j0s), return([dims, j0s, 0]));
  out = res[1];
  for (i = 2, #F~, out = chinese(out, res[i]));
  [dims, j0s, matrix(#out, d, r, c, polcoef(lift(lift(out[r])), c - 1))]""".split()))


def _integral(g):
    """g in QQ[x] times the lcm of its denominators: the same roots, integer coefficients."""
    return g * lcm([c.denominator() for c in g.list()])


class Blocks:
    """The rows c_j R0_j - mu_j R1_j (c_j, mu_j in Kd), compressed to a basis of the row space of
    [R0_j | R1_j] (rows outside it vanish on every vector where these do), with integer
    entries."""

    def __init__(self, Kd):
        self.Kd = Kd
        self.g = _integral(Kd.polynomial())
        self.d = Kd.degree()
        self.blocks = []      # (c, mu, R0, R1) as given (for the exact check)
        self.pari_blocks = []

    def add(self, c, mu, R0, R1):
        R0 = Matrix(QQ, R0)
        R1 = Matrix(QQ, R1)
        self.blocks.append((self.Kd(c), self.Kd(mu), R0, R1))
        H = R0.augment(R1)
        den = H.denominator()
        H = (den * H).change_ring(ZZ)
        piv = H.pivot_rows()
        H = H.matrix_from_rows(piv)
        n = R0.ncols()
        Z0, Z1 = H.matrix_from_columns(range(n)), H.matrix_from_columns(range(n, 2 * n))
        cd = lcm([x.denominator() for x in self.Kd(c).list()] + [x.denominator() for x in self.Kd(mu).list()])
        x = self.g.parent().gen()
        cp = sum((ZZ(cd * a) * x**i for i, a in enumerate(self.Kd(c).list())), self.g.parent()(0))
        mp = sum((ZZ(cd * a) * x**i for i, a in enumerate(self.Kd(mu).list())), self.g.parent()(0))
        self.pari_blocks.append((pari(Z0), pari(Z1), pari(cp), pari(mp), len(piv)))

    def _args(self):
        B = self.pari_blocks
        return (pari([b[0] for b in B]), pari([b[1] for b in B]), pari([b[2] for b in B]), pari([b[3] for b in B]))

    def _primes(self, start):
        lc = ZZ(self.g.leading_coefficient())
        l = start
        while True:
            l = next_prime(l + 1)
            if lc % l:
                yield l

    @_keep_pari_rand
    def dim(self, tries=2):
        """The kernel dimension modulo primes of degree 1 (tries of them): the minimum."""
        Z0s, Z1s, cs, mus = self._args()
        gp = pari(self.g)
        best = None
        ps = self._primes(2**61 + _RNG.randint(0, 2**59))
        got = 0
        while got < tries:
            l = next(ps)
            # a prime with a root of g mod l: the first factor of factormod is then linear
            fac = gp.factormod(l)
            if max(int(e) for e in fac[1]) > 1 or int(fac[0][0].poldegree()) != 1:
                continue
            r = _GP(Z0s, Z1s, cs, mus, gp, l, 1)
            dm = int(r[0][0])
            best = dm if best is None else min(best, dm)
            got += 1
        return best

    def check(self, v):
        """Exact: c R0 v == mu R1 v on every row of every block, over Kd."""
        Kd = self.Kd
        V = Matrix(QQ, [list(x) for x in v])      # n x d, coordinates in the power basis
        for c, mu, R0, R1 in self.blocks:
            A, B = R0 * V, R1 * V
            for i in range(A.nrows()):
                if c * Kd(list(A.row(i))) != mu * Kd(list(B.row(i))):
                    return False
        return True

    @_keep_pari_rand
    def line(self, max_primes=100000, log=None):
        """The kernel line over Kd, as a vector normalized as Sage's echelonized kernel basis
        (first nonzero coordinate 1), or None if the kernel is 0.  Raises if it is not a line."""
        Kd, d = self.Kd, self.d
        Z0s, Z1s, cs, mus = self._args()
        gp = pari(self.g)
        n = int(self.pari_blocks[0][0].matsize()[1])
        X, L, j0, used, skipped = None, ZZ(1), None, 0, 0
        t0 = time.time()
        next_try = 2
        for l in self._primes(2**62 + _RNG.randint(0, 2**60)):
            if used >= max_primes:
                raise RuntimeError("no reconstruction after %d primes" % used)
            r = _GP(Z0s, Z1s, cs, mus, gp, l, 0)
            if r.type() == 't_INT':
                continue          # g not squarefree mod l
            dims = [int(x) for x in r[0]]
            if min(dims) == 0:
                return None        # a kernel 0 mod a prime: 0 over Kd
            if max(dims) > 1 or r[2].type() == 't_INT':
                skipped += 1       # a bad prime (or a kernel that is not a line)
                if used == 0 and skipped >= 4 and min(dims) > 1:
                    raise ValueError("kernel of dimension %d, not a line" % min(dims))
                continue
            jl = int(r[1][0]) - 1
            Y = Matrix(ZZ, r[2].sage())
            if j0 is None or jl < j0:
                X, L, j0 = Y, ZZ(l), jl          # (a smaller pivot: the earlier primes were bad)
                used = 1
            elif jl > j0:
                skipped += 1
                continue
            else:
                # CRT: X mod L, Y mod l
                u = ZZ(L).inverse_mod(l)
                D = (Y - X).apply_map(lambda z: (z * u) % l)
                X = X + L * D
                L = L * l
                used += 1
            if used >= next_try:
                next_try = used + max(1, used // 4)
                try:
                    W = X.rational_reconstruction(L)
                except (ValueError, ArithmeticError, ZeroDivisionError):
                    W = None
                if W is not None:
                    v = [Kd(list(W.row(i))) for i in range(n)]
                    if v[j0] == 1 and all(x == 0 for x in v[:j0]) and self.check(v):
                        if log is not None:
                            log.update({'primes': used, 'skipped': skipped, 'seconds': round(time.time() - t0, 1)})
                        return v
        return None
