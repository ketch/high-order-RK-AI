"""Calibrate search/lm.py (Cholesky LM) against scipy MINPACK LM on a structured2 design.

Usage: python3 calib_lm.py DESIGN worker nworkers nstarts_total iters outdir
Start k (k = worker, worker + nworkers, ...) is drawn from default_rng([1, k]), so every start is
the same for both solvers. Per start both solvers run, in alternating order (k even: scipy first),
so CPU contention affects both alike. One line per (start, solver):
    k solver outcome max_residual cpu_seconds nfun njac
outcome: ok (max residual < 1e-9), fail, cholfail (LinAlgError), nonfinite.
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import designs  # noqa: E402
import structured2 as S2  # noqa: E402
from lm import lm  # noqa: E402

TOL = 1e-9


def main():
    name, worker, nworkers, ntot, iters, outdir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), \
        int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    os.makedirs(outdir, exist_ok=True)
    d = designs.DESIGNS[name]
    S = S2.System(d, d["p"])
    fun, jac = S.res, S.jac
    log = open(os.path.join(outdir, f"calib_{name}_w{worker}.txt"), "a")
    print(f"# {name} iters={iters} nparams={S.nparams}", file=log, flush=True)

    def run_scipy(x0):
        t = time.process_time()
        res = least_squares(fun, x0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=iters)
        r = fun(res.x)
        mx = np.max(np.abs(r))
        out = "nonfinite" if not np.isfinite(mx) else ("ok" if mx < TOL else "fail")
        return out, mx, time.process_time() - t, res.nfev, res.njev

    def run_chol(x0):
        t = time.process_time()
        try:
            x, it, nf, nj = lm(fun, jac, x0, "chol", iters)
        except np.linalg.LinAlgError:
            return "cholfail", np.nan, time.process_time() - t, -1, -1
        r = fun(x)
        mx = np.max(np.abs(r))
        out = "nonfinite" if not np.isfinite(mx) else ("ok" if mx < TOL else "fail")
        return out, mx, time.process_time() - t, nf, nj

    for k in range(worker, ntot, nworkers):
        x0 = S.random_start(np.random.default_rng([1, k]))
        order = [("scipy", run_scipy), ("chol", run_chol)]
        if k % 2:
            order.reverse()
        for nm, f in order:
            out, mx, cpu, nf, nj = f(x0.copy())
            print(f"{k} {nm} {out} {mx:.3e} {cpu:.2f} {nf} {nj}", file=log, flush=True)


if __name__ == "__main__":
    main()
