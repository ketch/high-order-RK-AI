"""Numerical check of Lemma 2/4 (two-kill) on a random non-minimal spine solution.

Finds a point of Sp(p,s) with c_s held at a value != 1, forms u = x b + y A^T b + z C b with
u_{s-1} = u_s = 0, computes its weight r = x*1 + y*(1-t) + z*t, and checks that the leading s-2
stages with weights u satisfy G(r; p-1, s-2).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from scipy.optimize import least_squares
from gspine import GSpine
from spinejit import Spine, random_start

p, s, cs = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
sp = Spine(s, p, 0)
free = np.ones(sp.nx, bool); free[s - 2] = False
def full(y):
    x = np.empty(sp.nx); x[free] = y; x[s - 2] = cs; return x
for k in range(50):
    rng = np.random.default_rng(k)
    A, b = random_start(s, rng); A[-1] *= cs / A[-1].sum()
    R = least_squares(lambda y: sp.res(full(y)), sp.from_full(A, b)[free], jac=lambda y: sp(full(y))[1][:, free],
                      method="lm" if sp.nw >= free.sum() else "trf", max_nfev=3000, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    if np.max(np.abs(sp.res(full(R.x)))) < 1e-12:
        break
x = full(R.x); A, b, c = sp.to_full(x)
print("solution found, start", k, "max res", np.max(np.abs(sp.res(x))), "c_s", c[-1])
M = np.vstack([b, A.T @ b, c * b])          # rows: b, A^T b, Cb
xyz = np.linalg.svd(M[:, -2:].T)[2][-1]      # null vector of the 2x3 system u_{s-1} = u_s = 0
u = xyz @ M
r = [xyz[0] + xyz[1], -xyz[1] + xyz[2]]      # x*1 + y*(1-t) + z*t
print("u_{s-1}, u_s:", u[-2:], " weight r =", r)
g = GSpine(s - 2, p - 1, None, [F(-r[0]).limit_denominator(10**15), F(-r[1]).limit_denominator(10**15)])
# GSpine(None, W2) uses target +Phi_{W2}; we need target Phi_r, so pass W2 = r
g = GSpine(s - 2, p - 1, None, [F(r[0]).limit_denominator(10**15), F(r[1]).limit_denominator(10**15)])
Ab = A[:s - 2, :s - 2].copy(); Ab[:, 0] = 0; Ab[:, 0] = c[:s - 2] - Ab.sum(1)
xb = g.sp.from_full(Ab, u[:s - 2])
print("max residual of the leading block in G(r; p-1, s-2):", np.max(np.abs(g.res(xb) * g.sig)))
