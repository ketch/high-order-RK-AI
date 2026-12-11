"""NOTES2 3.2, last paragraph: Butcher's proof of s > p (Theorem 324B) uses only conditions at trees
Gamma^j(v), |v| <= 5, i.e. in T_5.  By the claim of 3.2, the effective-order conditions on T_5 through order p
are equivalent to effective order 5 plus R(z) = e^z + O(z^(p+1)).  So an argument that uses only T_5 can
exclude s = p only if no p-stage method has effective order 5 with that stability function.
Here: for p = 7, 8, 9, an explicit p-stage method with CLASSICAL order 5 (hence effective order 5, beta = 1)
and b^T A^(k-1) 1 = 1/k!, k <= p, is constructed (scipy least squares, then minimal-norm Gauss-Newton in
mpmath at 60 digits), and the T_5 system is solved order by order through order p (beta on T_5 only).
Its effective order on all trees is also reported (it must be < p unless S_eff(p) = p)."""
import sys, numpy as np
import mpmath as mp
from scipy.optimize import least_squares
from effo import (trees_by_order, order, gamma, rk_character, product, exact_flow, L_matrix, pivot_rows_modp,
                  Solver, tall)

mp.mp.dps = 60
by = trees_by_order(9)
T5 = [t for n in range(1, 6) for t in by[n]]

def unpack(x, s):
    A = np.zeros((s, s)); k = 0
    for i in range(1, s):
        for j in range(i):
            A[i, j] = x[k]; k += 1
    return A, x[k:k + s]

def res_np(x, s, p):
    A, b = unpack(x, s)
    Phi = {}
    def phi(t):
        if t not in Phi:
            v = np.ones(s)
            for c in t:
                v = v * (A @ phi(c))
            Phi[t] = v
        return Phi[t]
    r = [gamma(t) * (b @ phi(t)) - 1.0 for t in T5]
    v = np.ones(s); f = 1
    for k in range(1, p + 1):
        f *= k
        if k >= 6:
            r.append(f * (b @ v) - 1.0)
        v = A @ v
    return np.array(r)

def res_mp(x, s, p):
    A = [[mp.mpf(0)] * s for _ in range(s)]; k = 0
    for i in range(1, s):
        for j in range(i):
            A[i][j] = x[k]; k += 1
    b = list(x[k:k + s])
    al, _ = rk_character(A, b, T5)
    r = [gamma(t) * al[t] - 1 for t in T5]
    v = [mp.mpf(1)] * s; f = 1
    for kk in range(1, p + 1):
        f *= kk
        if kk >= 6:
            r.append(f * mp.fsum(bi * vi for bi, vi in zip(b, v)) - 1)
        v = [mp.fsum(A[i][j] * v[j] for j in range(i)) for i in range(s)]
    return r, A, b

def t5_solve(alpha, p):
    """effective-order equations on T_5 (chain trees over |v| <= 5), order by order; beta on T_5."""
    def inT5(t):
        while order(t) > 5 and len(t) == 1:
            t = t[0]
        return order(t) <= 5
    byp = {n: [t for t in trees_by_order(p)[n] if inT5(t)] for n in range(1, p + 1)}
    trees = [t for n in byp for t in byp[n]]
    e = exact_flow(trees)
    beta = {t: mp.mpf(0) for t in trees}
    out = []
    for n in range(1, p + 1):
        rows = byp[n]
        if n >= 3:
            cols = byp[n - 1]
            L = L_matrix(rows, cols)
            # independent columns, then nonsingular row block (exact, mod a prime)
            LT = [list(c) for c in zip(*L)]
            C, rk = pivot_rows_modp(LT, len(rows))
            Lc = [[r[j] for j in C] for r in L]
            S, rk2 = pivot_rows_modp(Lc, len(C))
            assert rk2 == rk == len(C)
            for u in cols:
                beta[u] = mp.mpf(0)
            r0 = [product(alpha, beta, t) - product(beta, e, t) for t in rows]
            x = mp.lu_solve(mp.matrix([[Lc[i][j] for j in range(len(C))] for i in S]), mp.matrix([-r0[i] for i in S]))
            for jj, j in enumerate(C):
                beta[cols[j]] = x[jj]
        R = [product(alpha, beta, t) - product(beta, e, t) for t in rows]
        out.append(max(abs(gamma(t) * v) for t, v in zip(rows, R)))
    return out, len(trees)

rng = np.random.default_rng(2026)
for p in (7, 8, 9):
    s = p
    n = s * (s - 1) // 2 + s
    best = None
    for start in range(200):
        x0 = rng.normal(0, 0.5, n)
        sol = least_squares(res_np, x0, args=(s, p), method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=5000)
        if np.max(np.abs(sol.fun)) < 1e-12 and np.max(np.abs(sol.x)) < 20:
            best = sol.x; break
    if best is None:
        print('p=%d: no float solution found in 200 starts' % p); continue
    x = [mp.mpf(float(v)) for v in best]
    for it in range(12):
        r, A, b = res_mp(x, s, p)
        nr = max(abs(v) for v in r)
        if nr < mp.mpf(10) ** -55:
            break
        h = mp.mpf(10) ** -25
        J = mp.matrix(len(r), n)
        for k in range(n):
            xp = list(x); xp[k] += h
            rp, _, _ = res_mp(xp, s, p)
            for i in range(len(r)):
                J[i, k] = (rp[i] - r[i]) / h
        dy = mp.lu_solve(J * J.T, mp.matrix(r))
        dx = J.T * dy
        x = [x[k] - dx[k] for k in range(n)]
    r, A, b = res_mp(x, s, p)
    sv = Solver(p)
    al, _ = rk_character(A, b, sv.trees)
    t5res, nT5 = t5_solve(al, p)
    _, full = sv.solve(al, p)
    eff_full = 0
    for k in range(1, p + 1):
        if full[k][0] < mp.mpf(10) ** -40:
            eff_full = k
        else:
            break
    print('p = s = %d: classical order 5 + stability residual %s (start %d, max coef %s) | T_5 system (%d trees '
          'through order %d), per-order max|gamma R|: %s | effective order on all trees: %d (order %d residual %s)'
          % (p, mp.nstr(max(abs(v) for v in r), 3), start, mp.nstr(max(max(abs(v) for v in x), 0), 3), nT5, p,
             ' '.join(mp.nstr(v, 2) for v in t5res), eff_full, eff_full + 1, mp.nstr(full.get(eff_full + 1, (mp.mpf(-1),))[0], 3)),
          flush=True)
