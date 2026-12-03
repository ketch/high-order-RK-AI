"""Random-start LM for G(r; p, s) with r = q_0 + ... + q_{d-1} t^{d-1} + t^d (monic, q unknown).
usage: python gw_search.py p s d nstarts [seed] [1mt]   (1mt: weight (1-t)*r)
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from scipy.optimize import least_squares
from gspine import GSpine, phis
from spinejit import random_start
p, s, d, ns = map(int, sys.argv[1:5]); seed = int(sys.argv[5]) if len(sys.argv) > 5 else 0
fac = [F(1), F(-1)] if (len(sys.argv) > 6 and sys.argv[6] == "1mt") else [F(1)]  # optional factor (1-t)
from gspine import poly_mul
g = GSpine(s, p, None, [F(1)])
Ph = np.array([phis(g.sp.par, g.sp.op, poly_mul(fac, [F(0)] * j + [F(1)])) for j in range(d + 1)])  # Phi of fac*t^j
sig = np.abs(Ph).sum(0)
def resjac(z):
    x, q = z[:g.sp.nx], z[g.sp.nx:]
    sp = g.sp; sp(x)
    bb = np.zeros(s); bb[1:] = x[-(s - 1):]
    T = Ph[d] + q @ Ph[:d]
    r = (sp.V @ bb - T) / sig
    J = np.zeros((g.nw, len(z)))
    J[:, :sp.dV.shape[2]] = np.einsum("i,wiq->wq", bb, sp.dV) / sig[:, None]
    J[:, sp.dV.shape[2]:sp.nx] = sp.V[:, 1:] / sig[:, None]
    J[:, sp.nx:] = -Ph[:d].T / sig[:, None]
    return r, J
best = []
for k in range(ns):
    rng = np.random.default_rng(seed * 1000 + k)
    A, b = random_start(s, rng)
    z0 = np.concatenate([g.sp.from_full(A, b), rng.uniform(-2, 2, d)])
    R = least_squares(lambda z: resjac(z)[0], z0, jac=lambda z: resjac(z)[1], method=("lm" if g.nw >= len(z0) else "trf"), max_nfev=3000,
                      xtol=1e-15, ftol=1e-15, gtol=1e-15)
    mr = np.max(np.abs(resjac(R.x)[0])); mc = np.max(np.abs(R.x))
    best.append((mr, mc, R.x[g.sp.nx:]))
best.sort(key=lambda t: t[0])
print(f"G(monic deg {d}; {p},{s}): {sum(1 for t in best if t[0] < 1e-11 and t[1] < 1e3)}/{ns} solved; best:")
for t in best[:5]:
    print(f"  maxres {t[0]:.2e} maxcoef {t[1]:.2e} q {np.round(t[2], 4)}")
