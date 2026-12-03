"""Multi-start L-BFGS search in the style of Zhang's RKTKSearch, with an LM polish.

Each start:
  1. L-BFGS on f(x) = 0.5*||r(x)||^2, gradient by the adjoint pass of rkfast.Evaluator
     (no Jacobian needed). The run is abandoned as soon as max|a_ij|, |b_i| exceeds --coefcap
     (Zhang uses 100), since runs that drift to large coefficients rarely converge.
  2. If max|r| (unweighted residual) is below --polish_at, a short Levenberg-Marquardt polish with
     the analytic Jacobian.
Success: max |gamma(t) b.Phi(t) - 1| < 1e-10 (same test as search.py).

Result (2026-12-03, ZHANG_IDEAS.md): on (6,7) all 40 starts stalled near max residual 1e-3..1e-2
after 20000 iterations, while LM (search.py) succeeds on about 14% of starts. Not recommended as is;
kept for reference.

Usage: python3 lbfgs_search.py p s nstarts seed outdir [--weighted] [--maxiter=20000]
       [--coefcap=100] [--polish_at=1e-6]
Log line per start: start status maxres_weighted maxcoef iterations seconds
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares, minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rkfast import Evaluator  # noqa: E402
from search import random_start  # noqa: E402


class CoefCap(Exception):
    pass


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    p, s, nstarts, seed = map(int, args[:4])
    outdir = args[4]
    weighted = "weighted" in opts
    maxiter = int(opts.get("maxiter", 20000))
    coefcap = float(opts.get("coefcap", 100))
    polish_at = float(opts.get("polish_at", 1e-6))
    os.makedirs(outdir, exist_ok=True)
    ev = Evaluator(s, p, weighted=weighted)
    evw = Evaluator(s, p, weighted=True)        # success test, as in search.py
    evu = Evaluator(s, p, weighted=False)
    rng = np.random.default_rng(seed)
    tag = "w" if weighted else "u"
    log = open(os.path.join(outdir, f"lbfgs{tag}_p{p}_s{s}_seed{seed}.txt"), "a")
    print(f"# p={p} s={s} weighted={weighted} maxiter={maxiter} coefcap={coefcap} polish_at={polish_at}",
          file=log, flush=True)
    for k in range(nstarts):
        x0 = random_start(rng, s, "nodes")
        t0 = time.time()
        it = [0]

        def cb(xk):
            it[0] += 1
            if np.max(np.abs(xk)) > coefcap:
                raise CoefCap

        status = "lbfgs"
        try:
            res = minimize(ev.cost_gradient, x0, jac=True, method="L-BFGS-B", callback=cb,
                           options=dict(maxiter=maxiter, maxfun=2 * maxiter, ftol=0.0, gtol=1e-14,
                                        maxcor=20))
            x = res.x
        except CoefCap:
            status = "capped"
            x = None
        if x is not None:
            ru = np.max(np.abs(evu.residual(x)))
            if ru < polish_at:
                pol = least_squares(lambda y: evw.residual(y), x,
                                    jac=lambda y: evw.residual_jacobian(y)[1], method="lm",
                                    xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200)
                x = pol.x
                status = "polished"
            mx = np.max(np.abs(evw.residual(x)))
            mc = np.max(np.abs(x))
        else:
            mx, mc = np.inf, np.inf
        ok = mx < 1e-10
        print(f"{k} {'OK' if ok else status} {mx:.3e} {mc:.2e} {it[0]} {time.time() - t0:.2f}",
              file=log, flush=True)
        if ok:
            np.save(os.path.join(outdir, f"sol{tag}_p{p}_s{s}_seed{seed}_{k}.npy"), x)


if __name__ == "__main__":
    main()
