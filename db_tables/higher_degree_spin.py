"""
Hecke eigenvalues of the level-1 Siegel eigenforms of degree n whose (standard) Arthur parameter
is made of classical newforms: the Ikeda and Miyawaki lifts of degree 3 and 4, and, as a check,
the Saito-Kurokawa lifts of degree 2.  No database query: the module is pure arithmetic.

The Arthur parameter is a list of pieces [piece, d] (smf_newforms.arthur_parameter):
  "N.k.a.x"       a classical newform f of weight k_f (2-dimensional), tensored with Sym^(d-1),
  "sym2:N.k.a.x"  its symmetric square (3-dimensional) tensored with Sym^(d-1),
  "1"             the trivial representation (1-dimensional) tensored with Sym^(d-1),
with sum(dim(piece) * d) = 2n + 1: a parameter for SO(2n+1), the dual group of Sp(2n).

Normalization (the classical one, which is the motivic one):
  T(p) F = p^(nk - n(n+1)/2) sum over the cosets of F|M, so alpha_0^2 alpha_1 ... alpha_n =
  p^w, w = nk - n(n+1)/2 (w = 2k - 3, 3k - 6, 4k - 10 for n = 2, 3, 4), and the eigenvalue of T(p)
  is lambda(p) = alpha_0 (1 + alpha_1) ... (1 + alpha_n) = p^(w/2) sum_eps prod_i t_i^(eps_i/2),
  where {1, t_i^(+-1)} is the standard Satake class (unitary normalization) and the 2^n values
  prod t_i^(+-1/2) the spin Satake class.  The square roots t_i^(1/2) are those of the
  parameter: each t_i is a monomial beta_f^a p^(b/2) in the unitary Satake parameters beta_f of
  the classical forms (beta_f + 1/beta_f = a_f(p) / p^((k_f-1)/2)) and p^(1/2), and t_i^(1/2) is
  the monomial with half the exponents, which must again have integral exponents.  This fixes
  the spin class up to a global sign (the sign of a lift of the parameter to Spin(2n+1)); the
  sign of this choice is the one of the lifts at level 1 (checked: Saito-Kurokawa lifts in
  degree 2, a_f(p) + p^(k-1) + p^(k-2); the legacy Sp6Z Miyawaki lift of weight 12).

Spin L-function: L_p(X) = prod over the 2^n spin values gamma of (1 - gamma X)^(-1), gamma =
p^(w/2) * (spin value); its coefficients a_(p^e) are the complete homogeneous symmetric functions
of the gamma (by Newton's identities from the power sums), a_p = lambda(p), and a_n is
multiplicative.

The arithmetic is exact: for each classical form f in the parameter, alpha_f is the class of X_f
in K[X_f]/(X_f^2 - a_f(p) X_f + p^(k_f - 1)), K the Hecke field (alpha_f-bar = a_f(p) - X_f),
and each gamma is a product of alpha_f, alpha_f-bar and an integral power of p.  The symmetric
sums (lambda(p), the power sums) must reduce to constants in K: this is checked.
"""
from itertools import product as cartesian

from sage.all import ZZ, QQ, CC, PolynomialRing, prime_range


def degree_w(n, k):
    """The motivic weight nk - n(n+1)/2 of the spin L-function of degree n and weight k."""
    return n * k - n * (n + 1) // 2


def parse_piece(piece):
    """(kind, label) with kind 'f', 'sym2' or '1'."""
    if piece == '1':
        return '1', None
    if piece.startswith('sym2:'):
        return 'sym2', piece[5:]
    return 'f', piece


def cmf_weight(label):
    return int(label.split('.')[1])


def classical_labels(param):
    """The classical newform labels of the parameter, in order of first appearance."""
    out = []
    for piece, _ in param:
        _, lab = parse_piece(piece)
        if lab is not None and lab not in out:
            out.append(lab)
    return out


def check_parameter(param, n):
    """Orthogonality (f needs even d, sym2 and 1 odd d) and total dimension 2n + 1."""
    dims = {'f': 2, 'sym2': 3, '1': 1}
    tot = 0
    for piece, d in param:
        kind, _ = parse_piece(piece)
        assert d >= 1
        assert (d % 2 == 0) == (kind == 'f'), (param, piece, d)
        tot += dims[kind] * d
    assert tot == 2 * n + 1, (param, tot)


# ---------- the exponent vectors ----------
# A monomial prod_f beta_f^(a_f) * p^(b/2) is the tuple (a_f for f in labels) + (b,).

def standard_monomials(param, labels):
    """The 2n + 1 standard Satake values of the parameter, as exponent tuples."""
    m = len(labels)
    out = []
    for piece, d in param:
        kind, lab = parse_piece(piece)
        if kind == 'f':
            base = [1, -1]
        elif kind == 'sym2':
            base = [2, 0, -2]
        else:
            base = [0]
        for a in base:
            for j in range(d):
                v = [0] * (m + 1)
                if lab is not None:
                    v[labels.index(lab)] = a
                v[m] = d - 1 - 2 * j          # p^((d-1)/2 - j) = (p^(1/2))^(d-1-2j)
                out.append(tuple(v))
    return out


def satake_halves(param, n, labels):
    """(t_1, ..., t_n): the standard class is {0} + {t_i, -t_i} (additively)."""
    mons = standard_monomials(param, labels)
    zero = tuple([0] * (len(labels) + 1))
    assert mons.count(zero) % 2 == 1, mons
    rest = list(mons)
    rest.remove(zero)
    pos = []
    for v in sorted(rest, reverse=True):
        if v == zero:
            pos.append(v)                     # an even number of zeros: pair them up
            continue
        if next(x for x in v if x != 0) > 0:
            pos.append(v)
    zeros = [v for v in pos if v == zero]
    pos = [v for v in pos if v != zero] + zeros[:len(zeros) // 2]
    neg = sorted(tuple(-x for x in v) for v in pos)
    assert sorted(pos + neg) == sorted(rest), (param, pos)
    assert len(pos) == n, (param, n, pos)
    return pos


def spin_monomials(param, n):
    """(labels, the 2^n spin values as exponent tuples prod t_i^(eps_i/2))."""
    check_parameter(param, n)
    labels = classical_labels(param)
    ts = satake_halves(param, n, labels)
    out = []
    for eps in cartesian([1, -1], repeat=n):
        s = [sum(e * t[c] for e, t in zip(eps, ts)) for c in range(len(labels) + 1)]
        assert all(x % 2 == 0 for x in s), ("the parameter does not lift to Spin with these roots", param, s)
        out.append(tuple(x // 2 for x in s))
    return labels, out


# ---------- exact evaluation ----------

class Quad:
    """Elements of K[X_1..X_m]/(X_i^2 - a_i X_i + c_i): dicts {(e_1..e_m) in {0,1}^m: coeff}."""

    def __init__(self, K, a, c):
        self.K, self.a, self.c, self.m = K, a, c, len(a)

    def const(self, x):
        return {tuple([0] * self.m): self.K(x)}

    def gen(self, i):
        e = [0] * self.m
        e[i] = 1
        return {tuple(e): self.K(1)}

    def conj(self, i):
        """a_i - X_i, the other root."""
        out = self.const(self.a[i])
        e = [0] * self.m
        e[i] = 1
        out[tuple(e)] = self.K(-1)
        return out

    def add(self, x, y):
        out = dict(x)
        for e, v in y.items():
            out[e] = out.get(e, 0) + v
        return {e: v for e, v in out.items() if v != 0}

    def mul(self, x, y):
        out = {tuple([0] * self.m): self.K(0)}
        for e1, v1 in x.items():
            for e2, v2 in y.items():
                terms = {tuple([0] * self.m): v1 * v2}
                for i in range(self.m):
                    s = e1[i] + e2[i]
                    new = {}
                    for e, v in terms.items():
                        e = list(e)
                        if s < 2:
                            e[i] = s
                            new[tuple(e)] = new.get(tuple(e), 0) + v
                        else:                 # X^2 = a X - c
                            e[i] = 1
                            new[tuple(e)] = new.get(tuple(e), 0) + v * self.a[i]
                            e[i] = 0
                            new[tuple(e)] = new.get(tuple(e), 0) - v * self.c[i]
                    terms = new
                out = self.add(out, terms)
        return {e: v for e, v in out.items() if v != 0} or self.const(0)

    def power(self, x, e):
        out = self.const(1)
        for _ in range(e):
            out = self.mul(out, x)
        return out

    def scalar(self, x):
        """x as an element of K (it must be a constant)."""
        zero = tuple([0] * self.m)
        assert all(e == zero for e in x), ("not a constant", x)
        return self.K(x.get(zero, 0))


def spin_parameters(n, k, labels, mons, p, ap):
    """(Quad ring, [gamma]): the unnormalized spin values at p as ring elements.
    ap: {label: a_f(p) in K}."""
    w = degree_w(n, k)
    K = ap[labels[0]].parent() if labels else QQ
    wf = [cmf_weight(lab) - 1 for lab in labels]
    R = Quad(K, [K(ap[lab]) for lab in labels], [K(p) ** wfi for wfi in wf])
    gammas = []
    for v in mons:
        a, b = v[:-1], v[-1]
        twoE = w + b - sum(abs(ai) * wfi for ai, wfi in zip(a, wf))
        assert twoE % 2 == 0 and twoE >= 0, ("non-integral spin parameter", n, k, v, twoE)
        g = R.const(ZZ(p) ** (twoE // 2))
        for i, ai in enumerate(a):
            root = R.gen(i) if ai > 0 else R.conj(i)
            g = R.mul(g, R.power(root, abs(ai)))
        gammas.append(g)
    return R, gammas


def hecke_eigenvalue(n, k, labels, mons, p, ap):
    """lambda(p), the eigenvalue of T(p), in K."""
    R, gammas = spin_parameters(n, k, labels, mons, p, ap)
    tot = R.const(0)
    for g in gammas:
        tot = R.add(tot, g)
    return R.scalar(tot)


def local_coefficients(n, k, labels, mons, p, ap, emax):
    """[a_1 = 1, a_p, a_(p^2), ..., a_(p^emax)] of the spin L-function, in K."""
    R, gammas = spin_parameters(n, k, labels, mons, p, ap)
    psums = [None]
    cur = list(gammas)
    for e in range(1, emax + 1):
        if e > 1:
            cur = [R.mul(c, g) for c, g in zip(cur, gammas)]
        tot = R.const(0)
        for c in cur:
            tot = R.add(tot, c)
        psums.append(R.scalar(tot))
    h = [R.K(1)]
    for e in range(1, emax + 1):
        h.append(sum(psums[m] * h[e - m] for m in range(1, e + 1)) / e)
    return h


def dirichlet_coefficients(n, k, labels, mons, nmax, ap_of_p):
    """[a_1, ..., a_nmax] of the spin L-function; ap_of_p(p) = {label: a_f(p)}."""
    K = None
    local = {}
    for p in prime_range(nmax + 1):
        emax = 0
        while p ** (emax + 1) <= nmax:
            emax += 1
        local[p] = local_coefficients(n, k, labels, mons, p, ap_of_p(p), emax)
        K = local[p][0].parent()
    out = []
    for m in range(1, nmax + 1):
        x = K(1) if K is not None else QQ(1)
        for p, e in ZZ(m).factor():
            x *= local[p][e]
        out.append(x)
    return out


# ---------- the Ramanujan check (numerical) ----------

def ramanujan_check(n, k, labels, mons, p, ap_emb, lam_emb, tol=1e-9):
    """For one complex embedding: Deligne's bound for each classical form (|beta_f| = 1), each
    spin value of the absolute value p^((w + b)/2) prescribed by the parameter (b the exponent of
    p^(1/2)), and |lambda(p)| <= sum of these.  ap_emb: {label: complex a_f(p)}; returns a list
    of problems (empty if fine)."""
    w = degree_w(n, k)
    bad = []
    betas = []
    for lab in labels:
        wf = cmf_weight(lab) - 1
        a = CC(ap_emb[lab])
        if abs(a) > 2 * CC(p) ** (wf / 2.0) * (1 + tol):
            bad.append(('Deligne', lab, p))
        x = PolynomialRing(CC, 'x').gen()
        r = (x ** 2 - a * x + CC(p) ** wf).roots(multiplicities=False)
        betas.append(r[0] / CC(p) ** (wf / 2.0) if r else CC(1))
    bound = 0
    total = 0
    for v in mons:
        val = CC(p) ** ((w + v[-1]) / 2.0)
        for b, a in zip(betas, v[:-1]):
            val *= b ** a
        expect = float(p) ** ((w + v[-1]) / 2.0)
        if abs(abs(val) - expect) > tol * expect:
            bad.append(('spin value', v, p, abs(val), expect))
        bound += expect
        total += val
    if abs(CC(lam_emb) - total) > tol * bound:
        bad.append(('lambda vs spin sum', p, lam_emb, total))
    if abs(CC(lam_emb)) > bound * (1 + tol):
        bad.append(('bound', p, abs(CC(lam_emb)), bound))
    return bad
