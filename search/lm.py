"""Levenberg-Marquardt solver: a line-by-line Python port of LeastSquaresOptim.jl's
LevenbergMarquardt (v0.8.10), solving the damped normal equations by Cholesky ("chol") or the
augmented system by least squares ("qr").

lm(fun, jac, x0, solver, iterations) -> (x, iterations_used, n_fun, n_jac)
A failed Cholesky factorization raises numpy.linalg.LinAlgError; callers should record that as
its own outcome, not as an ordinary non-convergence.

With rkjit.TriJac this was 3-12x faster per start than scipy MINPACK + JAX at (11,8) and (13,9)
(one laptop core, 2026-12-03). Success rates differ from MINPACK: at (7,6) on 200 identical
starts, 26 successes (32 s) vs 22 (90 s), only 7 in common; 27 starts ended in a Cholesky
failure or non-finite residual. Calibrate before relying on it (analysis/JULIA_VS_PYTHON.md).
Written by the Julia-vs-Python assessment agent.
"""
import sys, time

import numpy as np, scipy.linalg as sla

def lm(fun, jac, x, solver, iterations, tol=1e-15):
    MIN_DIAG, MAX_DIAG, MIN_Q, MIN_D, MAX_D = 1e-6, 1e32, 1e-3, 1e-16, 1e16
    x = x.copy(); f = fun(x); ssr = f @ f; Delta = 10.0; dec = 2.0; need_J = True
    nf, nj = 1, 0
    for it in range(1, iterations + 1):
        if need_J:
            J = jac(x); nj += 1; need_J = False
        dtd = np.sum(J * J, axis=0)
        dtd = np.clip(dtd, MIN_DIAG * dtd.mean(), MAX_DIAG * dtd.mean()) / Delta
        if solver == "chol":
            H = J.T @ J; H[np.diag_indices_from(H)] += dtd
            dx = sla.cho_solve(sla.cho_factor(H), J.T @ f)
        else:
            M = np.vstack([J, np.diag(np.sqrt(dtd))]); u = np.concatenate([f, np.zeros(len(x))])
            dx = np.linalg.lstsq(M, u, rcond=None)[0]
        g = J.T @ f; maxg = np.max(np.abs(g))
        x -= dx
        ft = fun(x); nf += 1; tssr = ft @ ft
        fp = J @ dx - f; pssr = fp @ fp; pred = abs(ssr - pssr)
        rho = (ssr - tssr) / pred if pred > 0 else 0.0
        acc = rho > MIN_Q
        conv = (acc and abs(tssr - ssr) <= tol * (abs(ssr) + tol)) or np.max(np.abs(dx)) <= tol or maxg <= tol
        if acc:
            f = ft; ssr = tssr; Delta = min(Delta / max(1 / 3, 1.0 - (2.0 * rho - 1.0) ** 3), MAX_D); dec = 2.0; need_J = True
        else:
            x += dx; Delta = max(Delta / dec, MIN_D); dec *= 2.0
        if conv:
            break
    return x, it, nf, nj
