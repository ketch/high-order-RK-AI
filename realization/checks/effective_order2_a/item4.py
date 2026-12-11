"""Checker A, item 4 (NOTES2 3.4, first defect order): numerical test at the non-D(1) (6, 6) methods.
For each file: beta by indep.py's least squares; delta_chi(v) = chi([v]) + chi(v o .) - chi(.) chi(v).
Checks (a) identity (*) of NOTES.md Theorem 3: delta_alpha(v) = - sum_{root-keeping cuts, P nonempty} alpha(P)
delta_beta(R), |v| <= p-1; (b) m0 (least order with delta_beta != 0) and, at |v| = m0+1, delta_alpha(v) =
- sum_{leaves l} delta_beta(v - l); (c) d^T Phi(v) = delta_alpha(v); d^T c and -2 beta([.])."""
import sys, os
import mpmath as mp
sys.path.insert(0, os.path.expanduser('~/rk_chk_eff_a'))
import indep
mp.mp.dps = 60
M = os.path.expanduser('~/rk_chk_eff_a/eo/methods/')
p = 6
for k in (1, 2, 3, 4, 5, 6, 7, 8):
    A, b, _ = indep.read(M + "s6_p6_eff_p6test_%d.txt" % k)
    s = len(b)
    T = [t for n in range(1, p + 1) for t in indep.trees(n)]
    # beta: recover from g = beta^(-1) is roundabout; recompute beta directly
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
    alpha = {t: mp.fsum(b[i] * Phi(t)[i] for i in range(s)) for t in T}
    e = {t: mp.mpf(1) / indep.gamma(t) for t in T}
    beta = {t: mp.mpf(0) for t in T}
    F = lambda t: indep.prod(alpha, beta, t) - indep.prod(beta, e, t)
    for n in range(3, p + 1):
        rows, cols = indep.trees(n), indep.trees(n - 1)
        F0 = [F(t) for t in rows]
        J = mp.matrix(len(rows), len(cols))
        for kk, u in enumerate(cols):
            beta[u] = mp.mpf(1)
            for r, t in enumerate(rows):
                J[r, kk] = F(t) - F0[r]
            beta[u] = mp.mpf(0)
        x, res = mp.qr_solve(J, mp.matrix([-v for v in F0]))
        for kk, u in enumerate(cols):
            beta[u] = x[kk]
    resmax = max(abs(F(t)) for t in T)
    delta = lambda chi, v: chi[(v,)] + chi[indep.canon(v + ((),))] - chi[()] * chi[v]
    c = [mp.fsum(r) for r in A]
    d = [mp.fsum(b[i] * A[i][j] for i in range(s)) + b[j] * c[j] - b[j] for j in range(s)]
    errA = errC = mp.mpf(0)
    for v in [t for n in range(1, p) for t in indep.trees(n)]:
        rhs = -mp.fsum(mp.fprod(alpha[u] for u in P) * delta(beta, R) for (P, R) in indep.cuts(v) if R is not None and P != ())
        errA = max(errA, abs(delta(alpha, v) - rhs))
        errC = max(errC, abs(delta(alpha, v) - mp.fsum(d[i] * Phi(v)[i] for i in range(s))))
    dbeta = {v: delta(beta, v) for n in range(1, p - 1) for v in indep.trees(n)}
    m0 = next((n for n in range(1, p - 1) if max(abs(dbeta[v]) for v in indep.trees(n)) > mp.mpf(10) ** -40), None)
    line = "file %d: eff. residual %s, D(1) defect %s, (*) error %s, d^T Phi = delta_alpha error %s, m0 = %s" % (
        k, mp.nstr(resmax, 3), mp.nstr(max(abs(x) for x in d), 3), mp.nstr(errA, 3), mp.nstr(errC, 3), m0)
    if m0 is not None:
        errB = mp.mpf(0)
        for v in indep.trees(m0 + 1):
            par, kids = indep.to_nodes(v)
            leaves = [j for j in range(1, len(par)) if not kids[j]]
            sm = mp.mpf(0)
            for l in leaves:
                sm += dbeta[indep.subtree(kids, 0, frozenset([l]))]
            errB = max(errB, abs(delta(alpha, v) + sm))
        line += ", leaf-sum identity error at order m0+1: %s, max |delta_alpha| there %s" % (
            mp.nstr(errB, 3), mp.nstr(max(abs(delta(alpha, v)) for v in indep.trees(m0 + 1)), 3))
        line += "; d^T c = %s, -2 beta([.]) = %s" % (mp.nstr(mp.fsum(d[i] * c[i] for i in range(s)), 6), mp.nstr(-2 * beta[((),)], 6))
    print(line, flush=True)
