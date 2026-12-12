"""
Fourier coefficients of a basis of S_k(K(N)) by Jacobi restriction (Breeding-Poor-Yuen,
"Computations of spaces of paramodular forms of general level", J. Korean Math. Soc. 53 (2016)),
one Fricke sign eps at a time.  For the levels where the Borcherds products of qexp_script.sage do
not reach the nonlift newforms, or where enumerating them runs out of memory.

    sage jacobi_restriction.sage N k M eps [KNOWN_SK KNOWN_NONSK]

eps = 0 runs both signs on the same Jacobi bases (they are most of the time at large N k).

F = sum_{m=1}^M phi_m s^m with phi_m in J^cusp_{k, N m} (weilrep, to q-precision P - m, P = 16).
The coefficient of q^n r^r s^m is phi_m(n, r), as weilrep's fourier_jacobi() gives it, at our
index (N n, r, m) (qexp_from_eigenforms: the binary form m x^2 + r x y + N n y^2).  On the region
n + m < P the conditions are:
  - a(T) = sign^k a(class) on each class of qexp_classes.reduce_signed_fast;
  - a(n, r, m) = eps a(m, r, n), the Fricke involution.
The kernel is an upper bound for S_k(K(N))^eps and equals it once its dimension is that of the db
space (check it: the dimensions of the two signs must add up to cusp_dim).  The optional files are
forms known to be in the space, in Williams' format; they must lie in the kernel.  M = 7 is enough
to write the kernel on the whole box n + m < 16 (min(n, m) <= 7; the rest by the Fricke symmetry),
as level_N_weight_k_jr_{plus,minus}.txt in Williams' format, for qexp_batch.

Checked at N = 69, k = 4, eps = +1: kernel dimension 14 = dim S_4(K(69)) from M = 3 on, the 11
known forms (SK lifts and Borcherds products) in it, and the 14 forms give all four newform orbits,
the nonlifts 69.a and 69.b among them.  At N = 13, k = 3, eps = +1: kernel dimension 1, the
Gritsenko lift of J_{3,13} (the db's 13.3.0.a.a).

Needs weilrep on the path; qexp_classes has no lmfdb imports.
"""
import os, sys, time
from collections import defaultdict
from weilrep import *
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else '.')
from qexp_classes import reduce_signed_fast
from sage.all import QQ, ZZ, GF, Matrix, vector, LaurentPolynomialRing, sage_eval

N, k, M, EPS = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
P = 16
t0 = time.time()

# 1. Jacobi bases
bases = {}
for m in range(1, M + 1):
    # Not weilrep's theta-block shortcut (weight <= 3, dimension < 3): it applies V_l to a theta
    # block of index N m / l computed to the requested precision, so the form it returns is known
    # only to q^((P - m) / l).  At index 26 in weight 3 it had precision 6 instead of 14, the
    # missing coefficients read as 0 by dict(), and the kernel at N = 13 lost the Gritsenko lift.
    B = JacobiForms(N * m).cusp_forms_basis(k, P - m, try_theta_blocks=False)
    short = [phi.precision() for phi in B if phi.precision() < P - m]
    assert not short, "index %d: weilrep basis to precision %s < %d" % (N * m, short, P - m)
    bases[m] = [phi.dict() for phi in B]
    print("m=%d index %d: dim %d  (%.0f s)" % (m, N * m, len(B), time.time() - t0), flush=True)
var = [(m, i) for m in range(1, M + 1) for i in range(len(bases[m]))]
col = {v: j for j, v in enumerate(var)}
nv = len(var)

# 2. the region and each coefficient as a linear form in the variables
region = {}
for m in range(1, M + 1):
    for n in range(1, P - m):
        R = int((4 * N * n * m) ** 0.5) + 1
        for r in range(-R, R + 1):
            if 4 * N * n * m - r * r > 0:
                region[(n, r, m)] = {col[(m, i)]: QQ(d.get((n, r), 0)) for i, d in enumerate(bases[m]) if d.get((n, r), 0)}
print("region", len(region), "coefficients; variables", nv, flush=True)

def cls(t):
    n, r, m = t
    qf, tag, sign = reduce_signed_fast((m, r, n), N)
    return (qf, tag), sign

def run(eps):
    # 3. conditions
    rows = []
    def diff(a, b, cb=1):
        row = dict(a)
        for j, c in b.items():
            row[j] = row.get(j, 0) - cb * c
        row = {j: c for j, c in row.items() if c}
        if row:
            rows.append(row)
    byclass = defaultdict(list)
    for t in region:
        key, sign = cls(t)
        if sign == 0 and k % 2:
            rows.append(dict(region[t])) if region[t] else None      # a(t) = 0 in odd weight
            continue
        byclass[key].append((t, sign if sign else 1))
    ncls = 0
    for key, mem in byclass.items():
        (t0_, s0) = mem[0]
        for t, s in mem[1:]:
            diff(region[t], region[t0_], (s * s0) ** k)                   # a(t) = s^k a(class) = (s s0)^k a(t0)
            ncls += 1
    nfr = 0
    for (n, r, m) in region:
        if n != m and (m, r, n) in region and n < m:
            diff(region[(n, r, m)], region[(m, r, n)], eps)
            nfr += 1
    print("conditions: %d class, %d Fricke  (%.0f s)" % (ncls, nfr, time.time() - t0), flush=True)

    A = Matrix(QQ, len(rows), nv, sparse=True)
    for i, row in enumerate(rows):
        for j, c in row.items():
            A[i, j] = c
    p = 1000003
    rk_p = A.change_ring(GF(p)).rank()
    print("rank mod p %d of %d variables: kernel dim <= %d  (%.0f s)" % (rk_p, nv, nv - rk_p, time.time() - t0), flush=True)
    K = A.right_kernel_matrix()
    print("kernel dim over Q:", K.nrows(), "(%.0f s)" % (time.time() - t0), flush=True)

    # 4. the known forms must lie in the kernel (their coefficient vectors on the region)
    def coeffs_of_kernel_vector(x):
        return {t: sum(c * x[j] for j, c in lf.items()) for t, lf in region.items()}
    if len(sys.argv) > 6:
        L = LaurentPolynomialRing(QQ, 'q,r,s'); loc = dict(zip('qrs', L.gens()))
        known = []
        for fn in sys.argv[5:7]:
            s = open(fn).read().strip()
            for part in (x.strip() for x in s.split('-' * 80) if x.strip()):
                src = part.rsplit(' + O(', 1)[0]
                f = sage_eval(src, locals=loc)
                known.append({(e[0], e[1], e[2]): QQ(c) for e, c in f.dict().items() if e[0] + e[2] < P})
        ts = sorted(region)
        KC = [coeffs_of_kernel_vector(x) for x in K.rows()]
        KV = Matrix(QQ, [[c[t] for t in ts] for c in KC])
        KN = Matrix(QQ, [[f.get(t, 0) for t in ts] for f in known])
        rk_k = KN.rank()
        rk_both = KV.stack(KN).rank()
        print("known forms: %d, rank %d; in the kernel's span: %s" % (len(known), rk_k, rk_both == KV.rank()), flush=True)

    # 5. write the kernel forms on the whole box n + m < P (Fricke symmetry for m > M)
    if M < (P - 1) // 2:
        print('M < %d: not writing the forms' % ((P - 1) // 2)); return
    lines = []
    for x in K.rows():
        c = coeffs_of_kernel_vector(x)
        terms = defaultdict(dict)
        for n in range(1, P):
            for m in range(1, P - n):
                R = int((4 * N * n * m) ** 0.5) + 1
                for r in range(-R, R + 1):
                    if 4 * N * n * m - r * r <= 0:
                        continue
                    if (n, r, m) in c:
                        v = c[(n, r, m)]
                    elif (m, r, n) in c:
                        v = eps * c[(m, r, n)]
                    else:
                        raise ValueError("index (%d, %d, %d) not determined: raise M" % (n, r, m))
                    if v:
                        terms[(n, m)][r] = v
        groups = []
        for (n, m) in sorted(terms, key=lambda t: (t[0] + t[1], t[1])):
            rp = " + ".join("(%s)*r^%d" % (v, r) for r, v in sorted(terms[(n, m)].items()))
            groups.append("(%s)*q^%d*s^%d" % (rp, n, m))
        lines.append(" + ".join(groups) + " + O(q, s)^%d" % P)
    out = "level_%d_weight_%d_jr_%s.txt" % (N, k, "plus" if eps == 1 else "minus")
    open(out, "w").write(("\n" + "-" * 80 + "\n").join(lines))
    print("wrote", out, len(lines), "forms  (%.0f s)" % (time.time() - t0), flush=True)


for eps in ([1, -1] if EPS == 0 else [EPS]):
    t0 = time.time()
    print('eps', eps, flush=True)
    run(eps)
