"""search/lm.py (Cholesky LM) + search/rkjit.TriJac on the shared starts (data/starts_s{s}_p{p}.txt).
Usage: python3 lmpy_driver.py s p k0 k1 outdir. Same log format as ns_driver.jl (arm 'lmpy');
a Cholesky failure is logged with status LinAlgError and counted as a failure."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("RK_SEARCH", os.path.join(HERE, "../../../search")))
from rkjit import TriJac, residual_fn
from lm import lm
s, p, k0, k1 = map(int, sys.argv[1:5]); outdir = sys.argv[5]; os.makedirs(outdir, exist_ok=True)
X0 = np.loadtxt(os.path.join(HERE, f"data/starts_s{s}_p{p}.txt"))
tj = TriJac(s, p, True); f = residual_fn(tj)
fun = lambda x: f(x).copy()
jac = lambda x: tj(x)[1].copy()
fun(X0[0]); jac(X0[0])
log = open(os.path.join(outdir, f"log_lmpy_s{s}_p{p}_k{k0}-{k1}.txt"), "a")
for k in range(k0, k1):
    t0 = time.time()
    try:
        with np.errstate(all="ignore"):
            x, it, nf, nj = lm(fun, jac, X0[k], "chol", 4000)
        r = fun(x); mx = np.max(np.abs(r)); st = "ok" if np.all(np.isfinite(r)) else "nonfinite"
    except np.linalg.LinAlgError:
        x, it, mx, st = X0[k], -1, np.inf, "LinAlgError"
    succ = int(mx < 1e-10)
    print(f"lmpy {s} {p} {k} {succ} {mx:.3e} {np.max(np.abs(x)):.2e} {it} {time.time()-t0:.2f} {st}", file=log, flush=True)
    if succ:
        np.savetxt(os.path.join(outdir, f"sol_lmpy_s{s}_p{p}_k{k}.txt"), x, fmt="%.17e")
