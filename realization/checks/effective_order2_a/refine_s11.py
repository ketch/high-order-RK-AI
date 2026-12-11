"""Checker A, item 5: independent refinement of s11_p9_eff_vpcat_p9s11r20_1.txt at higher precision.
Unknowns: A (strictly lower, 55), b (11), beta on caterpillars of orders 2..8 (127); residuals gamma(t) F(t),
F = (alpha*beta) - (beta*e), on the 256 caterpillars of order <= 9 (indep.py's own trees and cuts).
Levenberg-Marquardt steps with a tiny damping (the solution set may be positive-dimensional), Jacobian by forward
differences with step 10^(-dps/2).  If an exact solution lies next to the file's point, the residual should fall
to about 10^(-dps) + (damping effects); a near-miss would stall at its own nonzero minimum.
Usage: python3 refine_s11.py dps iterations"""
import sys, os
import mpmath as mp
sys.path.insert(0, os.path.expanduser('~/rk_chk_eff_a'))
import indep

dps, nit = int(sys.argv[1]), int(sys.argv[2])
mp.mp.dps = dps
path = os.path.expanduser('~/rk_chk_eff_a/eo/methods/s11_p9_eff_vpcat_p9s11r20_1.txt')
A0, b0, betaf = indep.read(path)
s, p = 11, 9
CAT = {n: [t for t in indep.trees(n) if indep.is_cat(t)] for n in range(1, p + 1)}
rows = [t for n in range(1, p + 1) for t in CAT[n]]
BT = [t for n in range(2, p - 1 + 1) for t in CAT[n]]      # beta unknowns, orders 2..8
LI = [(i, j) for i in range(s) for j in range(i)]
byname = {indep.bracket(t): t for t in BT}
x = [A0[i][j] for (i, j) in LI] + list(b0) + [mp.mpf(0)] * len(BT)
for k, t in enumerate(BT):
    x[len(LI) + s + k] = betaf[indep.bracket(t)]
n = len(x)
gam = {t: indep.gamma(t) for t in rows}


def resid(x):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    for k, (i, j) in enumerate(LI):
        A[i][j] = x[k]
    b = x[len(LI):len(LI) + s]
    beta = {t: mp.mpf(0) for t in rows}
    for k, t in enumerate(BT):
        beta[t] = x[len(LI) + s + k]
    phi = {}
    def Phi(t):
        if t not in phi:
            v = [mp.mpf(1)] * s
            for c in t:
                pc = Phi(c)
                w = [mp.fsum(A[i][j] * pc[j] for j in range(i)) for i in range(s)]
                v = [v[i] * w[i] for i in range(s)]
            phi[t] = v
        return phi[t]
    alpha = {t: mp.fsum(b[i] * Phi(t)[i] for i in range(s)) for t in rows}
    e = {t: mp.mpf(1) / gam[t] for t in rows}
    return [(indep.prod(alpha, beta, t) - indep.prod(beta, e, t)) * gam[t] for t in rows]


h = mp.mpf(10) ** (-(dps // 2))
mu = mp.mpf(10) ** (-(dps * 3) // 4)
r = resid(x)
print("dps %d: %d unknowns, %d residuals; start max |r| = %s" % (dps, n, len(r), mp.nstr(max(abs(v) for v in r), 3)), flush=True)
for it in range(nit):
    J = []
    for k in range(n):
        xp = list(x); xp[k] += h
        rp = resid(xp)
        J.append([(rp[i] - r[i]) / h for i in range(len(r))])      # J[k] = column k
    N = mp.matrix(n, n)
    g = mp.matrix(n, 1)
    for a in range(n):
        Ja = J[a]
        g[a] = -mp.fsum(Ja[i] * r[i] for i in range(len(r)))
        for c in range(a, n):
            v = mp.fsum(Ja[i] * J[c][i] for i in range(len(r)))
            N[a, c] = v; N[c, a] = v
        N[a, a] += mu
    dx = mp.lu_solve(N, g)
    x = [x[k] + dx[k] for k in range(n)]
    r = resid(x)
    print("iteration %d: max |r| = %s, max |dx| = %s" % (it + 1, mp.nstr(max(abs(v) for v in r), 3), mp.nstr(max(abs(dx[k]) for k in range(n)), 3)), flush=True)
A = [[mp.mpf(0)] * s for _ in range(s)]
for k, (i, j) in enumerate(LI):
    A[i][j] = x[k]
b = x[len(LI):len(LI) + s]
dA = max(abs(A[i][j] - A0[i][j]) for (i, j) in LI)
db = max(abs(b[i] - b0[i]) for i in range(s))
print("distance from the file's tableau: max |dA| = %s, max |db| = %s" % (mp.nstr(dA, 3), mp.nstr(db, 3)))
c = [mp.fsum(rw) for rw in A]
print("nodes", [mp.nstr(v, 8) for v in c])
