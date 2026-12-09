"""Checker b: for one depth profile, run starts, keep the best point, then continue LM for longer and
print max residual and max |coefficient| along the way (does the residual go to 0 at bounded x?)."""
import sys, time, numpy as np
from scipy.optimize import least_squares
import dsearch as d
p = int(sys.argv[1]); widths = [int(t) for t in sys.argv[2].split(',')]; starts = int(sys.argv[3]); seed = int(sys.argv[4])
W = d.words(p); ex = np.array([float(d.exact(w)) for w in W]); s, lev, pos = d.setup(p, widths)
res, jac = d.make_res(p, s, pos, W, ex); nx = len(pos) + s
rng = np.random.default_rng(seed); best = (np.inf, None); t0 = time.time()
for k in range(starts):
    if time.time() - t0 > 25: break
    sol = least_squares(res, rng.normal(scale=0.5, size=nx), jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    r = np.max(np.abs(res(sol.x)))
    if r < best[0]: best = (r, sol.x)
x = best[1]
print(f"profile {widths}: best of {k+1} starts: maxres {best[0]:.2e}, max|x| {np.max(abs(x)):.2e}")
for it in range(8):
    sol = least_squares(res, x, jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    x = sol.x; J = jac(x)[:len(W)]; sv = np.linalg.svd(J, compute_uv=False)
    print(f"  continue {it}: maxres {np.max(abs(res(x))):.2e}  max|x| {np.max(abs(x)):.3e}  sigma_min/sigma_max(J) {sv[-1]/sv[0]:.1e}  nfev {sol.nfev}")
np.set_printoptions(precision=4, linewidth=150)
A = np.zeros((s, s)); A[tuple(np.array(pos).T)] = x[:len(pos)]
print("c =", A.sum(1)); print("b =", x[len(pos):])
