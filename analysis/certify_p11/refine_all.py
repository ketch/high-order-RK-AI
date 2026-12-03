"""High-precision refinement of an order-11 candidate using ALL 3047 order conditions.

Chart: rank r from the largest clear singular-value gap of the float Jacobian J (3047 x n, rkjit);
pivoted QR picks r 'free' unknowns; the others are fixed at their float values (exact dyadics).
Chord Gauss-Newton on the free unknowns with the float least-squares solve on ALL equations:
  y <- y - J[:, free]^+ r_all(x),   residuals r_all in Arb (python-flint) at DPS digits.
If the zero set near x is a manifold of codimension r that the chart parametrizes, every residual
converges (linearly at rate ~ eps * cond). Writes OUT.json with the point (decimal strings) and chart.
Usage: python refine_all.py FILE OUT [DPS] [maxsteps]"""
import json, sys, time
import numpy as np, scipy.linalg as sl
import flint
from flint import arb
sys.path.insert(0, "."); sys.path.insert(0, "search")
from rkjit import TriJac, residual_fn
from rkfast import Evaluator

fn, out = sys.argv[1], sys.argv[2]
DPS = int(sys.argv[3]) if len(sys.argv) > 3 else 250
maxsteps = int(sys.argv[4]) if len(sys.argv) > 4 else 60
flint.ctx.dps = DPS
x = np.loadtxt(fn, comments="#")
n = len(x); s = int(round((-1 + np.sqrt(1 + 8 * n)) / 2))
r, J = TriJac(s, 11)(x)
sv = np.linalg.svd(J, compute_uv=False)
ratio = sv[:-1] / sv[1:]
k = int(np.argmax(ratio[:n - 1])); rank = k + 1
print(f"{fn}: s {s} n {n} float max|r| {np.max(np.abs(r)):.2e}; rank at largest gap {rank} "
      f"(sv {sv[k]:.3e} -> {sv[k+1]:.3e}, ratio {ratio[k]:.2e}); sv[rank-5:rank+3] "
      + " ".join(f"{v:.2e}" for v in sv[rank - 5:rank + 3]), flush=True)
_, _, pc = sl.qr(J, pivoting=True, mode="economic")
free = np.sort(pc[:rank]); fixed = np.sort(pc[rank:])
Jf = J[:, free]
Q, R = np.linalg.qr(Jf)
svf = np.linalg.svd(Jf, compute_uv=False)
print(f"J[:, free] {Jf.shape}: sv max {svf[0]:.2e} min {svf[-1]:.2e}", flush=True)
ev = Evaluator(s, 11, dtype=object, one=arb(1))
X = np.array([arb(float(v)) for v in x], dtype=object)
t0 = time.time(); hist = []
for it in range(maxsteps):
    Rr = ev.residual(X)
    rm = np.array([float(v.mid()) for v in Rr])
    hist.append(float(np.max(np.abs(rm))))
    print(f"step {it}: max|r| {hist[-1]:.3e}  {time.time() - t0:.0f} s", flush=True)
    if hist[-1] < 10.0 ** (-(DPS - 25)):
        break
    if it >= 3 and hist[-1] > 0.1 * hist[-2]:
        print("STALL: residual not decreasing", flush=True); break
    dy = sl.solve_triangular(R, Q.T @ rm)
    for j, d in zip(free, dy):
        X[j] = X[j] - arb(float(d))
Rr = ev.residual(X)
mids = np.array([abs(float(v.mid())) for v in Rr]); rads = np.array([float(v.rad()) for v in Rr])
xf = np.array([float(v.mid()) for v in X])
r12 = residual_fn(TriJac(s, 12))(xf)[3047:]
print(f"final: max|r| (3047 trees, order<=11) {mids.max():.3e} (ball radius {rads.max():.1e}); "
      f"max|x - x_float| {np.max(np.abs(xf - x)):.2e}; order-12 max|r| {np.max(np.abs(r12)):.4g}", flush=True)
json.dump({"file": fn, "dps": DPS, "rank": rank, "sv": sv.tolist(), "free": free.tolist(),
           "fixed": fixed.tolist(), "hist": hist,
           "x": [X[i].mid().str(DPS, radius=False) for i in range(n)], "max_res": float(mids.max())},
          open(out, "w"))
