"""WORKER: the project's rkjit-based reduced search (search/reduced_search_fast.py, solver=minpack) on shared
starts, driven start by start from stdin so that a controller can alternate it with the Julia worker on one CPU.

Same residual and Jacobian as reduced_search_fast.py: order conditions of x(z) from rkjit (numba), Jacobian
J_x(x(z)) @ dx/dz with dx/dz, D(1) and the bound penalty (bound 50) from JAX forward mode; scipy
least_squares(method="lm") (MINPACK) with xtol = ftol = gtol = 1e-15 and max_nfev = 3000.
Starts: ../data/rstarts_s{s}_p{p}.txt (gen_reduced_starts.py). Reads a 0-based start index per line, writes
"done k" after each, "quit" ends. Per-start process CPU time from time.process_time().
Usage: python minpack_reduced_worker.py s p outdir tag
Log line: rminpack s p k success max_order_res max_D1 maxcoef nfev wall_s cpu_s status njev
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("RK_SEARCH", os.path.join(HERE, "../../../../search")))
from reduced_search_fast import make_parts  # noqa: E402
from rkjit import TriJac, residual_fn  # noqa: E402

s, p = int(sys.argv[1]), int(sys.argv[2])
outdir, tag = sys.argv[3], sys.argv[4]
os.makedirs(outdir, exist_ok=True)
Z = np.loadtxt(os.path.join(HERE, "..", "data", f"rstarts_s{s}_p{p}.txt"))
tj = TriJac(s, p)
rf = residual_fn(tj)
both, dboth = make_parts(s, 50.0)


def fun(z):
    x, e = both(z)
    return np.concatenate([rf(np.asarray(x)), np.asarray(e)])


def jac(z):
    x, _ = both(z)
    dx, de = dboth(z)
    _, J = tj(np.asarray(x))
    return np.vstack([J @ np.asarray(dx), np.asarray(de)])


nord = len(tj.w)
# check against reduced.make_reduced_residual (JAX) at the first start, as the Julia worker does
r0 = np.loadtxt(os.path.join(HERE, "..", "data", f"rres0_s{s}_p{p}.txt"))
J0 = np.loadtxt(os.path.join(HERE, "..", "data", f"rjac0_s{s}_p{p}.txt"))
assert np.max(np.abs(fun(Z[0]) - r0)) < 1e-12 * (1 + np.max(np.abs(r0)))
assert np.max(np.abs(jac(Z[0]) - J0)) < 1e-12 * np.max(np.abs(J0))
least_squares(fun, Z[0], jac=jac, method="lm", max_nfev=5)   # warm-up (JIT)
log = open(os.path.join(outdir, f"log_rminpack_s{s}_p{p}_{tag}.txt"), "a")
print("ready", flush=True)
for line in sys.stdin:
    line = line.strip()
    if line == "quit" or not line:
        break
    k = int(line)
    t0, c0 = time.time(), time.process_time()
    res = least_squares(fun, Z[k], jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    dt, dc = time.time() - t0, time.process_time() - c0
    r = fun(res.x)
    ro, rd = np.max(np.abs(r[:nord])), np.max(np.abs(r[nord:nord + s]))
    x = np.asarray(both(res.x)[0])
    succ = int(ro < 1e-10 and rd < 1e-10)
    print(f"rminpack {s} {p} {k} {succ} {ro:.4g} {rd:.4g} {np.max(np.abs(x)):.3g} {res.nfev} {dt:.2f} {dc:.2f} "
          f"status{res.status} {res.njev}", file=log, flush=True)
    if succ:
        np.savetxt(os.path.join(outdir, f"rsol_minpack_s{s}_p{p}_k{k}.txt"), x, fmt="%.17e")
    print(f"done {k}", flush=True)
log.close()
