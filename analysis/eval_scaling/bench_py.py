"""Single-threaded timing and peak memory of one evaluation method at one (s, p).

Usage: python3 bench_py.py s p METHOD [secs]
METHOD:
  rkjit_res     search/rkjit.residual_fn                         residual only
  rkjit_rj      search/rkjit.TriJac                              residual + Jacobian
  rkjit_jtr     TriJac, then J.T @ r                             gradient via J
  slots_rj      rkjit2.TriJacSlots (dP buffers reused)           residual + Jacobian
  adj_grad      rkjit2.Grad (reverse mode, no J)                 0.5||r||^2 and J^T r
  rkfast_grad   search/rkfast.Evaluator.cost_gradient (numpy)    0.5||r||^2 and J^T r
  jax_res       search/rkorder.make_residual, f                  residual only
  jax_jac       search/rkorder.make_residual, jacfwd             Jacobian
  la_jtj        J.T @ J with single-threaded BLAS (J from TriJac) normal-equations matrix
  la_qr         numpy QR of J (R only)                           what MINPACK-style LM factors
Prints one JSON line: setup seconds, ms per call, calls timed, peak RSS (MB).
Peak RSS is the process maximum (includes the Python/numba/JAX runtime: compare against 'base').
"""
import json
import os
import resource
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "search"))
import numpy as np  # noqa: E402


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0     # Linux: KB


def timeit(fn, x, secs):
    fn(x)
    n, t0 = 0, time.perf_counter()
    while True:
        fn(x)
        n += 1
        el = time.perf_counter() - t0
        if (el >= secs and n >= 3) or n >= 100000:
            return el / n * 1e3, n


def main():
    s, p, meth = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    secs = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0
    base = rss_mb()
    n = s * (s - 1) // 2 + s
    x = 0.4 * np.sin(1.0 + np.arange(n))            # same point as bench_jl.jl
    t0 = time.perf_counter()
    if meth.startswith("rkjit") or meth.startswith("la_"):
        from rkjit import TriJac, residual_fn
        tj = TriJac(s, p)
        if meth == "rkjit_res":
            fn = residual_fn(tj)
        elif meth == "rkjit_rj":
            fn = tj
        elif meth == "rkjit_jtr":
            def fn(y):
                r, J = tj(y)
                return J.T @ r
        else:
            r, J = tj(x)
            J = J.copy()
            if meth == "la_jtj":
                def fn(_):
                    return J.T @ J
            else:
                def fn(_):
                    return np.linalg.qr(J, mode="r")
    elif meth == "slots_rj":
        from rkjit2 import TriJacSlots
        fn = TriJacSlots(s, p)
    elif meth == "adj_grad":
        from rkjit2 import Grad
        fn = Grad(s, p)
    elif meth == "rkfast_grad":
        from rkfast import Evaluator
        fn = Evaluator(s, p).cost_gradient
    elif meth in ("jax_res", "jax_jac"):
        from rkorder import make_residual
        f, J, _ = make_residual(s, p)
        g = f if meth == "jax_res" else J
        def fn(y):
            return np.asarray(g(y))
    else:
        raise SystemExit(f"unknown method {meth}")
    out = fn(x)                                    # compile / warm up
    setup = time.perf_counter() - t0
    chk = {}
    if meth in ("rkjit_rj", "slots_rj", "jax_jac"):     # checksums for cross-implementation agreement
        J = out[1] if isinstance(out, tuple) else out
        chk = dict(sumJ=float(np.sum(J)), sumJ2=float(np.sum(J * J)))
    if meth in ("rkjit_res", "jax_res"):
        chk = dict(sumr=float(np.sum(out)), sumr2=float(np.sum(out * out)))
    ms, calls = timeit(fn, x, secs)
    print(json.dumps(dict(s=s, p=p, method=meth, setup_s=round(setup, 2), ms=ms, calls=calls,
                          peak_rss_mb=round(rss_mb(), 1), base_rss_mb=round(base, 1), **chk)), flush=True)


if __name__ == "__main__":
    main()
