"""Checker A, item 2 (NOTES2 3.2): is there an explicit 7-stage method that satisfies every effective-order
condition on the cut-closed family T_5 = {Gamma^j(v) : |v| <= 5} through order 7?  By the chain-tree claim this is
equivalent to: effective order 5 (all trees of order <= 5) and b^T A^(k-1) 1 = 1/k! for k = 6, 7.  If such a method
exists, no argument that uses only the conditions on T_5 (such as Butcher's Theorem 324B) can prove S_eff(7) >= 8.
Search: float64 least squares (scipy) on [effective order 5 with beta unknown on orders 2..4] + [two tall-tree
conditions], random starts; then Gauss-Newton refinement in mpmath (60 digits); then a direct check of the T_5
conditions through order 7 with beta on T_5 found order by order by least squares (indep.py code).
Usage: python3 search75.py seed nstarts"""
import sys, os
import numpy as np
from scipy.optimize import least_squares
import mpmath as mp
sys.path.insert(0, os.path.expanduser('~/rk_chk_eff_a'))
import indep

s = 7
T5 = [t for n in range(1, 6) for t in indep.trees(n)]
B = [t for n in range(2, 5) for t in indep.trees(n)]    # beta unknowns, orders 2..4
LI = [(i, j) for i in range(s) for j in range(i)]
nA = len(LI)


def unpack(x, lib):
    A = [[lib(0)] * s for _ in range(s)]
    for k, (i, j) in enumerate(LI):
        A[i][j] = x[k]
    b = list(x[nA:nA + s])
    beta = {t: lib(0) for t in T5}
    for k, t in enumerate(B):
        beta[t] = x[nA + s + k]
    return A, b, beta


def resid(x, lib=float, fsum=sum):
    A, b, beta = unpack(x, lib)
    phi = {}
    def Phi(t):
        if t not in phi:
            v = [lib(1)] * s
            for c in t:
                pc = Phi(c)
                w = [fsum([A[i][j] * pc[j] for j in range(i)] + [lib(0)]) for i in range(s)]
                v = [v[i] * w[i] for i in range(s)]
            phi[t] = v
        return phi[t]
    alpha = {t: fsum([b[i] * Phi(t)[i] for i in range(s)]) for t in T5}
    e = {t: lib(1) / indep.gamma(t) for t in T5}
    def pr(chi, psi, t):
        tot = lib(0)
        for f, tr in indep.cuts(t):
            v = lib(1)
            for u in f:
                v = v * chi[u]
            if tr is not None:
                v = v * psi[tr]
            tot = tot + v
        return tot
    r = [(pr(alpha, beta, t) - pr(beta, e, t)) * indep.gamma(t) for t in T5]
    x1 = [lib(1)] * s
    import math
    for k in range(1, 8):
        if k >= 6:
            r.append((fsum([b[i] * x1[i] for i in range(s)]) - lib(1) / math.factorial(k)) * math.factorial(k))
        x1 = [fsum([A[i][j] * x1[j] for j in range(i)] + [lib(0)]) for i in range(s)]
    return r


def main():
    seed, nst = int(sys.argv[1]), int(sys.argv[2])
    rng = np.random.default_rng(seed)
    n = nA + s + len(B)
    found = None
    for st in range(nst):
        x0 = rng.uniform(-1, 1, n) * 0.6
        sol = least_squares(lambda x: np.array(resid(list(x))), x0, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=20000)
        nr = np.max(np.abs(sol.fun))
        print("start %d: max residual %.2e, max |x| %.2f" % (st, nr, np.max(np.abs(sol.x))), flush=True)
        if nr < 1e-11 and np.max(np.abs(sol.x)) < 50:
            found = sol.x
            break
    if found is None:
        print("no solution found"); return
    # Gauss-Newton (minimum-norm steps) in mpmath
    mp.mp.dps = 60
    x = [mp.mpf(float(v)) for v in found]
    for it in range(12):
        r = resid(x, lib=mp.mpf, fsum=mp.fsum)
        nr = max(abs(v) for v in r)
        print("refine %d: max residual %s" % (it, mp.nstr(nr, 3)), flush=True)
        if nr < mp.mpf(10) ** -55:
            break
        h = mp.mpf(10) ** -30
        J = mp.matrix(len(r), n)
        for k in range(n):
            xp = list(x); xp[k] += h
            rp = resid(xp, lib=mp.mpf, fsum=mp.fsum)
            for i in range(len(r)):
                J[i, k] = (rp[i] - r[i]) / h
        # minimum-norm step: dx = -J^T (J J^T)^(-1) r
        JJt = J * J.T
        y = mp.lu_solve(JJt, mp.matrix([-v for v in r]))
        dx = J.T * y
        x = [x[k] + dx[k] for k in range(n)]
    A, b, _ = unpack(x, mp.mpf)
    # write the method
    out = os.path.expanduser('~/rk_chk_eff_a/s7_effo5_stab7_seed%d.txt' % seed)
    with open(out, 'w') as f:
        f.write("# checker A: 7 stages, effective order 5 (all trees) and b^T A^(k-1) 1 = 1/k! for k <= 7 (numerical)\n")
        for i in range(s):
            for j in range(i):
                f.write("a %d %d %s\n" % (i + 1, j + 1, mp.nstr(A[i][j], 58)))
        for i in range(s):
            f.write("b %d %s\n" % (i + 1, mp.nstr(b[i], 58)))
    print("written", out)
    # direct check on T_5 through order 7: beta on T_5 order by order by least squares
    p = 7
    T = {}
    for nn in range(1, p + 1):
        T[nn] = sorted(set(t for t in indep.trees(nn) if chain_ok(t)))
    print("T_5 trees per order:", [len(T[nn]) for nn in range(1, p + 1)])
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
    alpha = {t: mp.fsum(b[i] * Phi(t)[i] for i in range(s)) for nn in T for t in T[nn]}
    e = {t: mp.mpf(1) / indep.gamma(t) for nn in T for t in T[nn]}
    beta = {t: mp.mpf(0) for nn in T for t in T[nn]}
    F = lambda t: indep.prod(alpha, beta, t) - indep.prod(beta, e, t)
    for nn in range(1, p + 2 if False else p + 1):
        rows = T[nn]; cols = [u for u in T[nn - 1] if not (nn > 5 and is_tall(u))] if nn >= 3 else []
        # for nn > 5, beta on the tall tree of order nn-1 is left at 0: by the chain-tree claim it is not determined
        F0 = [F(t) for t in rows]
        if cols:
            J = mp.matrix(len(rows), len(cols))
            for k, u in enumerate(cols):
                beta[u] = mp.mpf(1)
                for r_, t in enumerate(rows):
                    J[r_, k] = F(t) - F0[r_]
                beta[u] = mp.mpf(0)
            xx, _ = mp.qr_solve(J, mp.matrix([-v for v in F0]))
            for k, u in enumerate(cols):
                beta[u] = xx[k]
        print("T_5, order %d: %d conditions, max |gamma F| = %s" % (nn, len(rows), mp.nstr(max(abs(F(t)) * indep.gamma(t) for t in rows), 3)))
    # and on all trees of order 6 (outside T_5 too): effective order is not 6 (expected)
    allT = {nn: indep.trees(nn) for nn in range(1, 7)}
    alpha2 = {t: mp.fsum(b[i] * Phi(t)[i] for i in range(s)) for nn in allT for t in allT[nn]}
    e2 = {t: mp.mpf(1) / indep.gamma(t) for nn in allT for t in allT[nn]}
    beta2 = {t: mp.mpf(0) for nn in allT for t in allT[nn]}
    F2 = lambda t: indep.prod(alpha2, beta2, t) - indep.prod(beta2, e2, t)
    for nn in range(1, 7):
        rows = allT[nn]; cols = allT[nn - 1] if nn >= 3 else []
        F0 = [F2(t) for t in rows]
        if cols:
            J = mp.matrix(len(rows), len(cols))
            for k, u in enumerate(cols):
                beta2[u] = mp.mpf(1)
                for r_, t in enumerate(rows):
                    J[r_, k] = F2(t) - F0[r_]
                beta2[u] = mp.mpf(0)
            xx, _ = mp.qr_solve(J, mp.matrix([-v for v in F0]))
            for k, u in enumerate(cols):
                beta2[u] = xx[k]
        print("all trees, order %d: max |gamma F| = %s" % (nn, mp.nstr(max(abs(F2(t)) * indep.gamma(t) for t in rows), 3)))
    c = [mp.fsum(r) for r in A]
    print("nodes", [mp.nstr(v, 6) for v in c], "max coef", mp.nstr(max([abs(v) for r in A for v in r] + [abs(v) for v in b]), 4),
          "b_7 a_76...a_21 =", mp.nstr(b[6] * mp.fprod(A[i + 1][i] for i in range(6)), 8), "(1/5040 =", mp.nstr(mp.mpf(1) / 5040, 8), ")")


def is_tall(t):
    while t != ():
        if len(t) != 1:
            return False
        t = t[0]
    return True


def chain_ok(t):
    """t in T_5: t = Gamma^j(v) with |v| <= 5"""
    while indep.order(t) > 5:
        if len(t) != 1:
            return False
        t = t[0]
    return True


if __name__ == '__main__':
    main()
