"""High-precision refinement of a numerical order-11 method (manager's step 2, 2026-12-03).

The solution set is positive-dimensional (J rank-deficient but consistent). We take a local chart:
  - at the float point, pivoted QR of J (3047 x nvar, rkjit) picks r = numerical rank independent
    columns ("free" unknowns) and then r independent rows of J[:, free] (a square subsystem);
  - the other nvar - r unknowns are FIXED at their float values, which are exact dyadic rationals;
  - chord Newton on the square subsystem in Arb ball arithmetic (python-flint, DPS digits), with the
    float LU of the square Jacobian at the start point: y <- y - Jsq^{-1} r_sq(y).
Then all 3047 residuals gamma(t) b.Phi(t) - 1 (trees of order <= 11) are evaluated at the final point
in Arb, and the order-12 residuals in float. Writes FILE.hp.json (point as decimal strings, chart).
Usage: python hp_newton.py FILE [DPS] [maxsteps]"""
import json
import sys
import time

import numpy as np
import scipy.linalg as sl
import flint
from flint import arb

sys.path.insert(0, ".")
from rkjit import TriJac, residual_fn
from rkfast import Evaluator

fn = sys.argv[1]
DPS = int(sys.argv[2]) if len(sys.argv) > 2 else 220
maxsteps = int(sys.argv[3]) if len(sys.argv) > 3 else 40
flint.ctx.dps = DPS
x = np.loadtxt(fn, comments="#")
s = int(round((-1 + np.sqrt(1 + 8 * len(x))) / 2)); n = len(x)
tj = TriJac(s, 11)
r, J = tj(x)
sv = np.linalg.svd(J, compute_uv=False)
gaps = sv[:-1] / sv[1:]
rank = int(np.sum(sv > 1e-8 * sv[0]))
print(f"{fn}: s {s} nvar {n} float max|r| {np.max(np.abs(r)):.2e}; rank {rank}; "
      f"sv around the gap: {' '.join(f'{v:.2e}' for v in sv[rank - 4:rank + 4])}", flush=True)
_, _, pc = sl.qr(J, pivoting=True, mode="economic")
free = np.sort(pc[:rank]); fixed = np.sort(pc[rank:])
_, _, pr = sl.qr(J[:, free].T, pivoting=True, mode="economic")
rows = np.sort(pr[:rank])
Jsq = J[np.ix_(rows, free)]
svq = np.linalg.svd(Jsq, compute_uv=False)
print(f"square subsystem {rank} x {rank}: cond {svq[0] / svq[-1]:.2e} (sv max {svq[0]:.2e}, min {svq[-1]:.2e})",
      flush=True)
lu = sl.lu_factor(Jsq)

ev = Evaluator(s, 11, dtype=object, one=arb(1))
X = np.array([arb(float(v)) for v in x], dtype=object)       # exact dyadic values
t0 = time.time()
hist = []
for k in range(maxsteps):
    R = ev.residual(X)
    rmid = np.array([float(R[i].mid()) for i in rows])
    rmax = max(abs(float(R[i].mid())) for i in range(len(R)))
    hist.append(rmax)
    print(f"step {k}: max|r| over all 3047 {rmax:.3e}, subsystem {np.max(np.abs(rmid)):.3e}, "
          f"{time.time() - t0:.0f} s", flush=True)
    if np.max(np.abs(rmid)) < 10.0 ** (-(DPS - 15)):
        break
    dy = sl.lu_solve(lu, rmid)
    if k:
        print(f"   |dy| {np.max(np.abs(dy)):.3e}", flush=True)
    for j, d in zip(free, dy):
        X[j] = X[j] - arb(float(d))
R = ev.residual(X)
mids = np.array([abs(float(v.mid())) for v in R]); rads = np.array([float(v.rad()) for v in R])
xf = np.array([float(v.mid()) for v in X])
r12 = residual_fn(TriJac(s, 12))(xf)[3047:]
print(f"final: max|mid r| over the 3047 trees of order <= 11 = {mids.max():.3e} (max ball radius {rads.max():.1e}); "
      f"outside the subsystem {np.delete(mids, rows).max():.3e}; max|x - x_float| {np.max(np.abs(xf - x)):.2e}; "
      f"order 12 max|r| {np.max(np.abs(r12)):.3g}", flush=True)
json.dump({"file": fn, "dps": DPS, "rank": rank, "free": free.tolist(), "fixed": fixed.tolist(),
           "rows": rows.tolist(), "hist": hist, "x": [X[i].mid().str(DPS, radius=False) for i in range(n)],
           "max_res_all": mids.max(), "max_res_outside": float(np.delete(mids, rows).max())},
          open(fn + ".hp.json", "w"))
