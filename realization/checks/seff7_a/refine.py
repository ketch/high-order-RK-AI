"""Checker A: high-precision refinement of effective-order solutions with my own evaluation (chk_lib.py).

Unknowns x = (method coordinates, d on the trees of order 2..p-1 of the family); equations gamma(t) E(t) for the
trees of order 2..p of the family (E(.) = 0 holds by construction: bhat_1 = 1, resp. b_1 = 1 - sum b_j).
Initial d: order by order, E at order n is affine in d on order n-1 (least squares, regularized).
Iteration: Levenberg-Marquardt with mu = ||r||^2 (Yamashita-Fukushima), central-difference Jacobian at the working
precision with step 10^(-dps/3) (error ~ 10^(-2 dps/3)).  Works for real and complex unknowns (residual holomorphic).

Drivers: check_c.py (part c), check_d.py (part d), controls.py.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from chk_lib import *

def fam_trees(p, fam):
    T = all_trees(p)
    if fam == "all": return T
    if fam == "leaves3": return [t for t in T if leaves(t) <= 3]
    raise ValueError(fam)

def check_closed(F):
    S = set(F)
    for t in F:
        for tr, h in trunks(t):
            assert tr in S and all(x in S for x in h), "family not closed"

class Problem:
    def __init__(self, kind, s, p, fam="all", fixc2=None, cplx=False):
        self.kind, self.s, self.p, self.fixc2, self.cplx = kind, s, p, fixc2, cplx
        self.F = fam_trees(p, fam); check_closed(self.F)
        self.eqt = [t for t in self.F if 2 <= order(t) <= p]
        self.dtr = [t for t in self.F if 2 <= order(t) <= p - 1]
        self.nm = (s * (s - 1) // 2 + s - 1) - (1 if (kind == "newton" and fixc2 is not None) else 0)
    def unpack(self, xm):
        O, Z = mp.mpf(1), mp.mpf(0)
        if self.kind == "newton":
            c, Ah, bh = newton_unpack(xm, self.s, O, Z, c2=self.fixc2)
            return newton_weights(c, Ah, bh, self.F, O, Z)
        A, b = ab_unpack(xm, self.s, Z, O)
        return rk_weights(A, b, self.F, O, Z)
    def resid(self, x):
        al = self.unpack(x[:self.nm])
        return eff_residual(al, x[self.nm:], self.eqt, self.dtr, mp.mpf(1), mp.mpf(0))
    def init_d(self, xm):
        al = self.unpack(xm)
        d = {t: mp.mpf(0) for t in self.dtr}
        for n in range(3, self.p + 1):
            rows = [t for t in self.eqt if order(t) == n]
            cols = [t for t in self.dtr if order(t) == n - 1]
            def Ev(dd):
                return mp.matrix(eff_residual(al, [dd[t] for t in self.dtr], rows, self.dtr, mp.mpf(1), mp.mpf(0)))
            r0 = Ev(d)
            L = mp.matrix(len(rows), len(cols))
            for k, u in enumerate(cols):
                d2 = dict(d); d2[u] = mp.mpf(1)
                col = Ev(d2) - r0
                for i in range(len(rows)): L[i, k] = col[i]
            LH = L.H
            M = LH * L
            for k in range(len(cols)): M[k, k] += mp.mpf(10) ** (-(3 * mp.mp.dps) // 4)
            sol = mp.lu_solve(M, -(LH * r0))
            for k, u in enumerate(cols): d[u] = sol[k]
        return [d[t] for t in self.dtr]

def jac(f, x, h):
    n = len(x); cols = []
    for j in range(n):
        xp = list(x); xm = list(x); xp[j] += h; xm[j] -= h
        rp, rm = f(xp), f(xm)
        cols.append([(a - b) / (2 * h) for a, b in zip(rp, rm)])
    J = mp.matrix(len(cols[0]), n)
    for j in range(n):
        for i in range(len(cols[0])): J[i, j] = cols[j][i]
    return J

def lm(prob, x, target, maxit=40, log=print):
    h = mp.mpf(10) ** (-(mp.mp.dps // 3))
    r = mp.matrix(prob.resid(x))
    hist = []
    for it in range(maxit):
        nr = max(abs(v) for v in r); hist.append(nr)
        log(f"   it {it}: max|r| = {mp.nstr(nr, 3)}")
        if nr < target: break
        J = jac(prob.resid, x, h)
        JH = J.H; M = JH * J; g = JH * r
        F = mp.fsum(abs(v) ** 2 for v in r); mu = max(F, mp.mpf(10) ** (-(4 * mp.mp.dps) // 5))
        ok = False
        for trial in range(25):
            Mm = M.copy()
            for k in range(M.rows): Mm[k, k] += mu
            try:
                dx = mp.lu_solve(Mm, -g)
            except ZeroDivisionError:
                mu *= 100; continue
            xn = [x[k] + dx[k] for k in range(len(x))]
            rn = mp.matrix(prob.resid(xn))
            if mp.fsum(abs(v) ** 2 for v in rn) < F:
                x, r, ok = xn, rn, True; break
            mu *= 100
        if not ok:
            log("   no decrease; stop"); break
    return x, r, hist

def svals(prob, x):
    import numpy as np
    h = mp.mpf(10) ** (-(mp.mp.dps // 3))
    J = jac(prob.resid, x, h)
    Jn = np.array([[complex(J[i, j]) for j in range(J.cols)] for i in range(J.rows)])
    if not prob.cplx: Jn = Jn.real
    return np.linalg.svd(Jn, compute_uv=True), Jn

def read_sol(fn):
    out = []; hdr = None
    for ln in open(fn):
        if ln.startswith("#"): hdr = ln.strip(); continue
        out.append((hdr, [mp.mpf(v) for v in ln.split()]))
    return out
