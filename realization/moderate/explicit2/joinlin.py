"""Joining by linear algebra over the reals (the method of ../explicit/joinnl.py, which works modulo a prime; rewritten).
First part: A1 with n1 stages. Second part, reversed: A2, X2, b2 (n2 stages). The stages of the second part have
U_s = y(X2_s) + O(h^(ex+1)), where 2(ex+1) > p-1, so that at most one child of a vertex is inexact. Then the order conditions are
linear in the unknowns: the scalings z, coefficients beta of null rows of order ex-1, and the weights b1.
Random combinations of the conditions of each degree are used; the result has to be tested separately."""
import numpy as np, random, gmpy2
from gmpy2 import mpfr
from real import trees
G0 = mpfr(0)
def ob(shape): a = np.empty(shape, object); a[...] = mpfr(0); return a

def eliminate(M, nc, tol):
    """reduced row echelon form in place over the first nc columns, full pivoting by rows; returns pivots"""
    r = 0; pv = []
    for j in range(nc):
        if r == len(M): break
        col = [abs(x) for x in M[r:, j]]; k = r + max(range(len(col)), key=col.__getitem__)
        if abs(M[k, j]) < tol: M[r:, j] = mpfr(0); continue
        if k != r: M[[r, k]] = M[[k, r]]
        M[r] = M[r] / M[r, j]
        for i in range(len(M)):
            if i != r and M[i, j] != 0: M[i, j:] = M[i, j:] - M[i, j] * M[r, j:]
        pv.append(j); r += 1
    return pv

def rows_of_order(A1, j, tol):
    """D[d]: rows r with r.Phi(t) = delta(d, |t|-1) |t|/gamma(t) for all trees with at most j+1 vertices; N: basis of the rows with r.Phi(t) = 0"""
    n = len(A1); U = {}; g = {}; Ph = []; rh = []
    for k in range(1, j + 2):
        U[k] = []; g[k] = []
        for t in trees(k):
            X = np.array([mpfr(1)] * n, object); ga = k
            for a, i in t: X = X * U[a][i]; ga *= g[a][i]
            Ph.append(X); rh.append((k - 1, mpfr(k) / ga)); U[k].append(A1 @ X); g[k].append(ga)
    M = ob((len(Ph), n + j + 1))
    for i, (X, (d, c)) in enumerate(zip(Ph, rh)): M[i, :n] = X; M[i, n + d] = c
    pv = eliminate(M, n, tol); rest = max(abs(x) for x in M[len(pv):].ravel()) if len(pv) < len(M) else G0; assert rest < tol * 10 ** 12, ("not all functionals of this order exist", float(rest))
    D = ob((j + 1, n)); free = [q for q in range(n) if q not in pv]; N = ob((len(free), n))
    for i, q in enumerate(pv): D[:, q] = M[i, n:]
    for k, f in enumerate(free):
        N[k, f] = mpfr(1)
        for i, q in enumerate(pv): N[k, q] = -M[i, f]
    return D, N

def join_linear(A1, A2, X2, b2, p, ex, M=40, seed=0, tol=None, fix=None):
    """returns None (inconsistent) or (A, b, info)"""
    n1, n2 = len(A1), len(A2); rnd = random.Random(seed); tol = tol or mpfr(10) ** -50; assert 2 * (ex + 1) > p - 1; R = lambda: mpfr(rnd.randint(-999, 999)) / 500
    D, N = rows_of_order(A1, ex - 1, tol); m = len(N); nu = n2 + n2 * m + n1; print("  joining: n1 %d n2 %d, stage errors O(h^%d), null rows %d, unknowns %d" % (n1, n2, ex + 1, m, nu), flush=True)
    pw = [np.array([mpfr(1)] * n2, object)]
    for d in range(p + 1): pw.append(pw[-1] * X2)
    BT = ob((n2, nu, n1))
    for d in range(ex):
        C = -A2 * pw[d][None, :]
        for s in range(n2): C[s, s] += pw[d + 1][s] / (d + 1)
        BT[:, :n2, :] = BT[:, :n2, :] + C[:, :, None] * D[d][None, None, :]
    for s in range(n2): BT[s, n2 + s * m:n2 + (s + 1) * m, :] = N
    def zp(d, c): t = ob((n2, nu)); t[np.arange(n2), np.arange(n2)] = pw[d] * c; return t
    E = []; rhs = []
    def eq(w1, c, tau, d): e = b2 @ tau; e[-n1:] = e[-n1:] + w1; E.append(e); rhs.append(c / (d + 1))
    one = np.array([mpfr(1)] * n1, object); W = [([one], [mpfr(1)], [zp(0, mpfr(1))])]; Tr = [None]; eq(one, mpfr(1), W[0][2][0], 0)
    for d in range(1, p):
        w1, c, tau = W[d - 1]; t1 = [A1 @ w for w in w1]; tc = [x / d for x in c]; tt = [zp(d, tc[i]) if d <= ex else np.tensordot(BT, w1[i], (2, 0)) + A2 @ tau[i] for i in range(len(c))]; Tr.append((t1, tc, tt)); k = M if d > 1 else 1; new = ([], [], [])
        for a in range(k):
            nw = np.array([mpfr(0)] * n1, object); nc = mpfr(0); nt = ob((n2, nu))
            for i in range(1, d + 1):
                for _ in range(1 if i < d else 2):
                    x = rnd.randrange(len(Tr[i][1])); y = rnd.randrange(len(W[d - i][1])); r = R(); cc = Tr[i][1][x] * W[d - i][1][y]; nw = nw + r * Tr[i][0][x] * W[d - i][0][y]; nc += r * cc
                    if i <= ex and d - i <= ex: nt = nt + zp(d, r * cc)
                    elif i > ex: nt = nt + Tr[i][2][x] * pw[d - i][:, None] * (W[d - i][1][y] * r)
                    else: nt = nt + W[d - i][2][y] * pw[i][:, None] * (Tr[i][1][x] * r)
            new[0].append(nw); new[1].append(nc); new[2].append(nt); eq(nw, nc, nt, d)
        W.append(new)
    F = ob((len(E), nu + 1))
    for i, (e, r) in enumerate(zip(E, rhs)): s = max(abs(x) for x in e); F[i, :nu] = e / s; F[i, nu] = r / s
    pv = eliminate(F, nu, tol); rest = max(abs(x) for x in F[len(pv):, nu]); free = [j for j in range(nu) if j not in pv]
    print("  equations %d rank %d, solution space %d, inconsistency %.2e" % (len(E), len(pv), len(free), rest), flush=True)
    if rest > tol * 10 ** 10: return None
    x = np.array([mpfr(0)] * nu, object)
    for f in free: x[f] = R() if fix is None else mpfr(fix)
    for i, j in enumerate(pv): x[j] = F[i, nu] - sum((F[i, f] * x[f] for f in free), mpfr(0))
    z = x[:n2]; zf = [j for j in range(n2) if j in free or any(abs(F[pv.index(j), f]) > tol for f in free)]; print("  z", ["%.3g" % v for v in z], "not determined:", zf)
    if min(abs(v) for v in z) < tol: return None
    n = n1 + n2; A = ob((n, n)); A[:n1, :n1] = A1
    for s in range(n2):
        A[n1 + s, :n1] = (x @ BT[s]) / z[s]
        for j in range(s): A[n1 + s, n1 + j] = A2[s, j] * z[j] / z[s]
    return A, np.concatenate([x[-n1:], b2 * z]), dict(free=len(free))
