"""Multi-start LM search in a quadstruct.py design.

Usage: python3 qs_search.py DESIGN nstarts seed outdir [--maxfev=3000] [--bound=inf] [--wD=1]
                            [--zscale=0.3] [--solver=minpack|chol] [--eval=fast|jax]
                            [--hold=i,j,...] [--only=k1,k2,...]
--only=k1,k2: rerun only these starts (the random starts of the others are drawn and skipped, so
start k is the same point as in the original run with this seed); use with a larger --maxfev to follow
up near-misses. --range=k0,k1 is the same for starts k0..k1-1 (to split one seed's starts among
workers; quadstruct_ns/export_design.py writes the same starts for the Julia driver).
--hold=3,4: the nodes of stages 3 and 4 (free in the design) are drawn uniformly from (0.05, 0.95)
at each start and held fixed during that start; LM varies the other parameters. With pivots in
columns whose nodes are fixed or held, every row of A is then polynomial in the varied parameters.
--eval=fast (default): order conditions and Jacobian from the numba kernel rkjit.py (Zhang's
instruction table), chained with the JAX Jacobian of the parametrization (quadstruct.make_fast).
--solver=chol: the Cholesky LM of lm.py, run for maxfev iterations; a failed Cholesky factorization
is logged as CHOLFAIL.
Log line per start:
    k  max|order res|  max|D(1) res|  max|coef|  nfev  seconds
Success: max|order res| < 1e-10 (the tableau has order p whatever D(1) says); the parameters and the
tableau (A lower part, b) are saved.
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import quadstruct as Q  # noqa: E402
from lm import lm  # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--"))
    name, nstarts, seed, outdir = args[0], int(args[1]), int(args[2]), args[3]
    maxfev = int(opts.get("maxfev", 3000))
    bound = float(opts.get("bound", "inf"))
    wD = float(opts.get("wD", 1.0))
    zscale = float(opts.get("zscale", 0.3))
    solver = opts.get("solver", "minpack")
    ev = opts.get("eval", "fast")
    hold = [int(v) for v in opts["hold"].split(",")] if "hold" in opts else []
    only = {int(v) for v in opts["only"].split(",")} if "only" in opts else None
    if "range" in opts:
        k0, k1 = map(int, opts["range"].split(","))
        assert only is None and k1 <= nstarts
        only = set(range(k0, k1))
    d = Q.DESIGNS[name]
    hidx = [d.node_param[d.node_group[i]] for i in hold]      # KeyError if a held node is not free
    vidx = np.array([k for k in range(d.nparams) if k not in hidx], dtype=int)
    os.makedirs(outdir, exist_ok=True)
    F, J, X, nord = (Q.make_fast if ev == "fast" else Q.make)(d, wD=wD, bound=bound)
    xh = np.zeros(d.nparams)

    def full(v):
        x = xh.copy()
        x[vidx] = v
        return x
    fun = lambda v: np.asarray(F(full(v)))
    jac = lambda v: np.asarray(J(full(v)))[:, vidx]
    rng = np.random.default_rng(seed)
    tag = f"_k{opts['range'].replace(',', '-')}" if "range" in opts else ""
    log = open(os.path.join(outdir, f"log_{name}_seed{seed}{tag}.txt"), "a")
    print(f"# {name} params={d.nparams} maxfev={maxfev} bound={bound} wD={wD} zscale={zscale}"
          f" solver={solver} eval={ev} hold={hold}",
          file=log, flush=True)
    for k in range(nstarts):
        x0 = Q.random_start(d, rng, zscale=zscale)
        for k_ in hidx:
            x0[k_] = rng.uniform(0.05, 0.95)
        if only is not None and k not in only:
            continue
        xh[:] = x0
        x0 = x0[vidx]
        t0 = time.time()
        if solver == "minpack":
            res = least_squares(fun, x0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=maxfev)
            x, nfev = res.x, res.nfev
        else:
            try:
                x, nfev, _, _ = lm(fun, jac, x0, "chol", maxfev)
            except np.linalg.LinAlgError:
                print(f"{k} CHOLFAIL {time.time() - t0:.1f}", file=log, flush=True)
                continue
        r = fun(x)
        x = full(x)
        ro = np.max(np.abs(r[:nord]))
        rd = np.max(np.abs(r[nord:nord + d.s])) if wD else np.nan
        y = np.asarray(X(x))
        print(f"{k} {ro:.3e} {rd:.3e} {np.max(np.abs(y)):.2e} {nfev} {time.time() - t0:.1f}",
              file=log, flush=True)
        if ro < 1e-10:
            np.savez(os.path.join(outdir, f"sol_{name}_seed{seed}_{k}.npz"), x=x, y=y)


if __name__ == "__main__":
    main()
