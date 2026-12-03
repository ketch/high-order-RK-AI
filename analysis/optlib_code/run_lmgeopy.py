"""Arm: search/lm.py (Cholesky LM, port of LeastSquaresOptim LM) + search/rkjit.TriJac on the shared starts.
Usage: python run_lmpy.py s p k0 k1"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, "/Users/user/Research/Projects/2026_high_order_exact_RK/search")
from rkjit import TriJac, residual_fn
from lm_geo import lm_geo
s, p, k0, k1 = map(int, sys.argv[1:5])
X0 = np.loadtxt(f"starts_s{s}_p{p}.txt")
tj = TriJac(s, p, True); f = residual_fn(tj)
fun = lambda x: f(x).copy()
jac = lambda x: tj(x)[1].copy()
fun(X0[0]); jac(X0[0])
for k in range(k0, k1):
    t0 = time.time()
    try:
        with np.errstate(all="ignore"):
            x, it, nf, nj = lm_geo(fun, jac, X0[k], 4000)
        r = fun(x); mx = np.max(np.abs(r)); st = "ok" if np.all(np.isfinite(r)) else "nonfinite"
    except np.linalg.LinAlgError:
        x, it, mx, st = X0[k], -1, np.inf, "LinAlgError"
    print(f"lmgeopy {s} {p} {k} {int(mx < 1e-10)} {mx:.3e} {np.max(np.abs(x)):.2e} {it} {time.time()-t0:.2f} {st}", flush=True)
