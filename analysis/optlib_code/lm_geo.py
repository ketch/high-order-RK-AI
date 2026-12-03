"""Prototype: search/lm.py (Cholesky LM, port of LeastSquaresOptim) + geodesic acceleration as in
NonlinearSolve.jl / Transtrum & Sethna (arXiv:1201.5885, Sec. 3): h = 0.1, alpha = 0.75.
A step whose acceleration ratio 2|a|/|v| exceeds alpha is treated as rejected (damping increased)."""
import numpy as np, scipy.linalg as sla

def lm_geo(fun, jac, x, iterations, tol=1e-15, h=0.1, alpha=0.75, geodesic=True):
    MIN_DIAG, MAX_DIAG, MIN_Q, MIN_D, MAX_D = 1e-6, 1e32, 1e-3, 1e-16, 1e16
    x = x.copy(); f = fun(x); ssr = f @ f; Delta = 10.0; dec = 2.0; need_J = True
    nf, nj = 1, 0
    for it in range(1, iterations + 1):
        if need_J:
            J = jac(x); nj += 1; need_J = False
        dtd = np.sum(J * J, axis=0)
        dtd = np.clip(dtd, MIN_DIAG * dtd.mean(), MAX_DIAG * dtd.mean()) / Delta
        H = J.T @ J; H[np.diag_indices_from(H)] += dtd
        cf = sla.cho_factor(H)
        g = J.T @ f; maxg = np.max(np.abs(g))
        v = -sla.cho_solve(cf, g)
        step, ok = v, True
        if geodesic:
            fh = fun(x + h * v); nf += 1
            rvv = (2.0 / h) * ((fh - f) / h - J @ v)
            a = -sla.cho_solve(cf, J.T @ rvv)
            if 2 * np.linalg.norm(a) <= alpha * np.linalg.norm(v):
                step = v + 0.5 * a
            else:
                ok = False
        if ok:
            xt = x + step
            ft = fun(xt); nf += 1; tssr = ft @ ft
            fp = f + J @ step; pssr = fp @ fp; pred = abs(ssr - pssr)
            rho = (ssr - tssr) / pred if pred > 0 else 0.0
            acc = rho > MIN_Q
        else:
            acc = False
        conv = (acc and abs(tssr - ssr) <= tol * (abs(ssr) + tol)) or np.max(np.abs(step)) <= tol or maxg <= tol
        if acc:
            x = xt; f = ft; ssr = tssr
            Delta = min(Delta / max(1 / 3, 1.0 - (2.0 * rho - 1.0) ** 3), MAX_D); dec = 2.0; need_J = True
        else:
            Delta = max(Delta / dec, MIN_D); dec *= 2.0
        if conv:
            break
    return x, it, nf, nj
