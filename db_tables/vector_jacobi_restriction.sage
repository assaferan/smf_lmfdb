"""
Fourier coefficients of a basis of S_{k,2}(K(N)) (weight det^k Sym^2), one Fricke sign eps, by Jacobi
restriction: the vector-valued analogue of jacobi_restriction.sage.

    sage vector_jacobi_restriction.sage N k M eps [KNOWN.json]

Standard orientation: T = [[n, r/2], [r/2, N m]], F = sum_m Phi_m(tau, z) e(N m omega), and the
coefficient is the symmetric matrix M(T) = [[x11, x12], [x12, x22]].  The Fourier-Jacobi coefficients
are written through scalar Jacobi forms (weilrep) of index L = N m:
    x22 = phi0,  x12 = phi1 + r/(2L) x22,  x11 = phi2 + (r/L) x12 - (A r^2/L^2 + B n/L) x22,
    phi0 in J_{k,L}, phi1 in J_{k+1,L}, phi2 in J_{k+2,L},  A = (k-1)/(2(2k-1)),  B = 1/(2k-1).
This decomposition was read off Satoh brackets of scalar forms (k = 6, 8); it is not proved here.
What supports it: the kernel dimensions agree with the db (cusp_dim, and the db forms by Fricke sign)
at the 25 levels 19-62 of weight (3, 2) and the 10 levels 11-26 of weight (4, 2) tried, and the
kernels are stable under T(p), p = 2, 3, 5, 7 prime to N (Poor-Yuen's formula, carried to Sym^2;
qexp_vector), with Hecke eigenvalues equal to the db's.

Conditions on the region m <= M, n + m < P = 16: M(U^T T U) = det(U)^k U^T M(T) U for generators U
with N | U[0, 1]; M(T) = 0 at singular T; Fricke: M(m, r, n) = eps [[x22/N, x12], [x12, N x11]](n, r, m).
Sign conventions found at those levels: for odd k the db's Fricke sign -1 is eps = +1; for even k
they agree.  With M >= 7 the kernel is written on the whole box n + m < 16 as
vjr_N_k_{plus,minus}.json, {"N", "k", "eps", "forms": [{"n,r,m": [x11, x12, x22]}]}, the input of
qexp_vector eigen.  The optional KNOWN.json is a form that must lie in the kernel.
"""
import sys, time, json, os
SKIP = set(filter(None, os.environ.get('VJR_SKIP', '').split(',')))
from weilrep import *
N, k, Mx, EPS = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
P = 16
A_, B_ = QQ(k - 1) / (2 * (2 * k - 1)), QQ(1) / (2 * k - 1)
t0 = time.time()
def _eis(w, prec):
    c, s = (240, 3) if w == 4 else (-504, 5)
    return [QQ(1)] + [QQ(c * sigma(n, s)) for n in range(1, prec)]

def _mul(d, e, prec):
    out = {}
    for (n, r), c in d.items():
        for j in range(prec - n):
            if e[j]:
                out[(n + j, r)] = out.get((n + j, r), 0) + c * e[j]
    return {t: c for t, c in out.items() if c}

def jacobi_basis(L, w, prec):
    """A basis of J_{w,L} (holomorphic Jacobi forms) as dicts {(n, r): c}, n < prec."""
    if w != 3 or os.environ.get('VJR_W3') == 'weilrep':
        return [phi.dict() for phi in JacobiForms(L).jacobi_forms_basis(w, prec, try_theta_blocks=False)]   # weilrep's theta-block shortcut (weight <= 3) can return non-modular forms
    J = JacobiForms(L)
    d = J.dimension(3)
    p2 = prec
    while True:
        # at low precision the two conditions can leave spurious solutions (index 497, precision 9:
        # 62 for dimension 52): raise the precision of J_7 and J_9 until the dimension is right
        G7 = [phi.dict() for phi in J.jacobi_forms_basis(7, p2, try_theta_blocks=False)]
        G9 = [phi.dict() for phi in J.jacobi_forms_basis(9, p2, try_theta_blocks=False)]
        e4, e6 = _eis(4, p2), _eis(6, p2)
        cols = [_mul(g, e6, p2) for g in G7] + [{t: -c for t, c in _mul(h, e4, p2).items()} for h in G9]
        keys = sorted(set().union(*cols)) if cols else []
        ix = {t: i for i, t in enumerate(keys)}
        A = Matrix(QQ, len(keys), len(cols), sparse=True)
        for jj, col in enumerate(cols):
            for t, c in col.items():
                A[ix[t], jj] = c
        K = A.right_kernel_matrix()
        if K.nrows() == d:
            break
        assert K.nrows() > d, "J_{3,%d}: %d forms from J_7 and J_9 at precision %d, dimension %d" % (L, K.nrows(), p2, d)
        print("  J_{3,%d}: %d > %d at precision %d, raising it" % (L, K.nrows(), d, p2), flush=True)
        p2 += 4
    inv4 = (PowerSeriesRing(QQ, 'q')(e4).add_bigoh(p2) ** -1).padded_list(p2)
    out = []
    for x in K.rows():
        g = {}
        for i, gi in enumerate(G7):
            if x[i]:
                for t, c in gi.items():
                    g[t] = g.get(t, 0) + x[i] * c
        out.append({t: c for t, c in _mul({t: c for t, c in g.items() if c}, inv4, p2).items() if t[0] < prec})
    return out

bases, var = {}, []
for m in range(1, Mx + 1):
    L = N * m
    for c in range(3):
        bases[(m, c)] = jacobi_basis(L, k + c, P - m)
        var += [(m, c, i) for i in range(len(bases[(m, c)]))]
    print("m=%d: dims J_{k,k+1,k+2} = %s  (%.0f s)" % (m, [len(bases[(m, c)]) for c in range(3)], time.time() - t0), flush=True)
col = {v: j for j, v in enumerate(var)}

def add(a, b, s=1):
    out = dict(a)
    for j, c in b.items():
        out[j] = out.get(j, 0) + s * c
    return {j: c for j, c in out.items() if c}

def scale(a, s):
    return {j: s * c for j, c in a.items() if s * c}

entries = {}
for m in range(1, Mx + 1):
    L = N * m
    for n in range(0, P - m):
        R = int(sqrt(4.0 * L * n)) + 1
        for r in range(-R, R + 1):
            if 4 * L * n - r * r < 0:
                continue
            comp = [{col[(m, c, i)]: QQ(d.get((n, r), 0)) for i, d in enumerate(bases[(m, c)]) if d.get((n, r), 0)} for c in range(3)]
            x22 = comp[0]
            x12 = add(comp[1], scale(x22, QQ(r) / (2 * L)))
            x11 = add(add(comp[2], scale(x12, QQ(r) / L)), scale(x22, -(A_ * r * r / L ** 2 + B_ * n / L)))
            entries[(n, r, m)] = (x11, x12, x22)
print("region", len(entries), "indices; variables", len(var), flush=True)

rows = []
def eq(lhs, rhs):
    d = add(lhs, rhs, -1)
    if d:
        rows.append(d)
def matT(t):
    n, r, m = t
    return Matrix(QQ, [[n, QQ(r) / 2], [QQ(r) / 2, N * m]])
def as_t(T):
    if T[1, 1] % N or T[0, 0] not in ZZ or 2 * T[0, 1] not in ZZ:
        return None
    return (ZZ(T[0, 0]), ZZ(2 * T[0, 1]), ZZ(T[1, 1] / N))
gens = [Matrix(ZZ, [[1, 0], [s, 1]]) for s in (1, -1, 2, -2, 3, -3) if 's%d' % abs(s) not in SKIP] + ([Matrix(ZZ, [[1, s * N], [0, 1]]) for s in (1, -1)] if 'nshift' not in SKIP else []) + ([Matrix(ZZ, [[-1, 0], [0, 1]])] if 'neg' not in SKIP else [])
for t, (x11, x12, x22) in entries.items():
    T = matT(t)
    if T.det() == 0 and 'singular' in SKIP:
        continue
    if T.det() == 0:                                   # cusp form: a(T) = 0 at singular T
        for x in (x11, x12, x22):
            if x:
                rows.append(dict(x))
        continue
    for U in gens:
        t2 = as_t(U.transpose() * T * U)
        if t2 is None or t2 not in entries:
            continue
        y11, y12, y22 = entries[t2]
        dU = U.det() ** k
        # (U^T X U) for X = [[x11, x12], [x12, x22]], entries as linear forms
        a, b, c, d = U[0, 0], U[0, 1], U[1, 0], U[1, 1]
        r11 = add(add(scale(x11, a * a), scale(x12, 2 * a * c)), scale(x22, c * c))
        r12 = add(add(scale(x11, a * b), scale(x12, a * d + b * c)), scale(x22, c * d))
        r22 = add(add(scale(x11, b * b), scale(x12, 2 * b * d)), scale(x22, d * d))
        eq(y11, scale(r11, dU)); eq(y12, scale(r12, dU)); eq(y22, scale(r22, dU))
base_rows = rows
def solve(eps):
  global rows
  rows = list(base_rows)
  for t, (x11, x12, x22) in entries.items():
    n, r, m = t
    if 'fricke' not in SKIP and n != m and (m, r, n) in entries and n < m and not ('fricke7' in SKIP and max(n, m) >= Mx):
        y11, y12, y22 = entries[(m, r, n)]
        eq(y11, scale(x22, eps * QQ(1) / N)); eq(y12, scale(x12, eps)); eq(y22, scale(x11, eps * N))
  print("eps", eps, "equations", len(rows), "(%.0f s)" % (time.time() - t0), flush=True)
  A = Matrix(QQ, len(rows), len(var), sparse=True)
  for i, row in enumerate(rows):
    for j, c in row.items():
        A[i, j] = c
  K = A.right_kernel_matrix()
  print("kernel dim:", K.nrows(), "(%.0f s)" % (time.time() - t0), flush=True)
  return K

def finish(K, eps):
    if len(sys.argv) > 5:          # a known form (standard orientation json from vv_bracket*): must lie in the kernel
        D = json.load(open(sys.argv[5]))
        known = {(n, r, m): (QQ(a), QQ(b), QQ(c)) for m, n, r, a, b, c in D["rows"]}
        ts = sorted(t for t in entries if t[0] >= 1 and t[2] <= Mx)
        def vec_of(x):
            return [sum(c * x[j] for j, c in e.items()) for t in ts for e in entries[t]]
        Fp = GF(2147483647)          # rank mod a large prime (exact rank over QQ is too slow at this size)
        KV = Matrix(Fp, [vec_of(x) for x in K.rows()]) if K.nrows() else Matrix(Fp, 0, 3 * len(ts))
        kv = vector(Fp, [v for t in ts for v in known.get(t, (0, 0, 0))])
        print("known form in the kernel's span (mod p):", KV.stack(matrix(kv)).rank() == KV.rank() and kv != 0, "(%.0f s)" % (time.time() - t0), flush=True)
        if os.environ.get('VJR_CHECK_ONLY'):
            return

    # write the kernel forms on the whole box n + m < P (standard orientation), the indices with m > M
    # by the Fricke relation, as json: {"N", "k", "eps", "forms": [{"n,r,m": [x11, x12, x22]}]}
    if Mx >= (P - 1) // 2:
        forms = []
        for x in K.rows():
            val = {t: [sum((c * x[j] for j, c in e.items()), QQ(0)) for e in entries[t]] for t in entries}
            f = {}
            for n in range(1, P):
                for m in range(1, P - n):
                    R = int(sqrt(4.0 * N * n * m)) + 1
                    for r in range(-R, R + 1):
                        if 4 * N * n * m - r * r <= 0:
                            continue
                        if (n, r, m) in val:
                            v = val[(n, r, m)]
                        else:
                            y11, y12, y22 = val[(m, r, n)]          # M(n, r, m) = eps [[x22/N, x12], [x12, N x11]](m, r, n)
                            v = [eps * y22 / N, eps * y12, eps * N * y11]
                        if any(v):
                            f["%d,%d,%d" % (n, r, m)] = [str(a) for a in v]
            forms.append(f)
        out = "vjr_%d_%d_%s.json" % (N, k, "plus" if eps == 1 else "minus")
        json.dump({"N": N, "k": k, "eps": eps, "forms": forms}, open(out, "w"))
        print("wrote", out, len(forms), "forms", flush=True)


for eps in ([1, -1] if EPS == 0 else [EPS]):
    finish(solve(int(eps)), int(eps))
