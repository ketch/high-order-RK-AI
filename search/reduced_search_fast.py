"""reduced_search.py with the fast numba evaluator (rkjit.TriJac) for the order conditions.

Same parametrization (reduced.py), same random starts (same seed gives the same starts), same
residual layout [order conditions; D(1); bound penalty], same success criterion and log format.
The order-condition Jacobian is J_x(x(z)) @ dx/dz, with dx/dz and the D(1)/penalty rows from JAX.

Usage: python3 reduced_search_fast.py s p nstarts seed outdir [--maxfev=3000] [--bound=50] [--solver=minpack|lm]
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from reduced import build  # noqa: E402
from reduced_search import start  # noqa: E402
from rkjit import TriJac, residual_fn  # noqa: E402

jax.config.update("jax_enable_x64", True)


def make_parts(s, bound, mu=1.0, wD=1.0):
    """One jitted call for (x(z), extra rows) and one for their Jacobians, to limit JAX dispatches."""
    il = np.tril_indices(s, -1)

    def both(z):
        A, b = build(z, s)
        x = jnp.concatenate([A[il], b])
        c = A @ jnp.ones(s)
        e = jnp.concatenate([wD * (b @ A - b * (1 - c)), mu * jnp.maximum(0.0, jnp.abs(x) - bound)])
        return x, e

    return jax.jit(both), jax.jit(jax.jacfwd(both))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--"))
    s, p, nstarts, seed = map(int, args[:4])
    outdir = args[4]
    maxfev = int(opts.get("maxfev", 3000))
    bound = float(opts.get("bound", 50))
    solver = opts.get("solver", "minpack")
    os.makedirs(outdir, exist_ok=True)
    tj = TriJac(s, p)
    rf = residual_fn(tj)
    both, dboth = make_parts(s, bound)

    def fun(z):
        x, e = both(z)
        r = rf(np.asarray(x))
        return np.concatenate([r, np.asarray(e)])

    def jac(z):
        x, _ = both(z)
        dx, de = dboth(z)
        _, J = tj(np.asarray(x))
        return np.vstack([J @ np.asarray(dx), np.asarray(de)])

    def xz(z):
        return both(z)[0]

    rng = np.random.default_rng(seed)
    nord = len(tj(np.asarray(xz(start(np.random.default_rng(0), s))))[0])
    log = open(os.path.join(outdir, f"log_s{s}_p{p}_seed{seed}.txt"), "a")
    print(f"# reduced-fast s={s} p={p} bound={bound} maxfev={maxfev} solver={solver}", file=log, flush=True)
    for k in range(nstarts):
        z0 = start(rng, s)
        t0 = time.time()
        if solver == "minpack":
            res = least_squares(fun, z0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=maxfev)
            z, nfev = res.x, res.nfev
        else:
            from lm import lm
            try:
                z, it, nfev, nj = lm(fun, jac, z0, "chol", maxfev)
            except np.linalg.LinAlgError:
                print(f"{k} cholesky-failure", file=log, flush=True)
                continue
        r = fun(z)
        ro, rd = np.max(np.abs(r[:nord])), np.max(np.abs(r[nord:nord + s]))
        x = np.asarray(xz(z))
        print(f"{k} {ro:.3e} {rd:.3e} {np.max(np.abs(x)):.2e} {nfev} {time.time() - t0:.1f}",
              file=log, flush=True)
        if ro < 1e-10 and rd < 1e-10:
            np.save(os.path.join(outdir, f"sol_s{s}_p{p}_seed{seed}_{k}.npy"), z)


if __name__ == "__main__":
    main()
