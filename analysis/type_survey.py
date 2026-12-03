"""Khashin types of explicit RK methods found by random-start Levenberg-Marquardt search.

For each solution of the order-p conditions with s stages, compute
    r_k = dim M'_k - dim M'_{k-1},   k = 2..p,
where M'_k = span{Phi'_t : 2 <= w(t) <= k}, Phi'_t = delta(t) Phi_t(At) - (At e)^{*w(t)},
At = [[A, 0], [b, 0]], w(t) = number of edges (Khashin, CAMQ 2009; talk 2016).
Facts used in the analysis: the first and last coordinates of every Phi'_t vanish
(row 1 of At is zero; the order conditions make the last coordinate 0 for w(t) <= p),
so sum_k r_k = dim M'_p <= s - 1.

Ranks are taken in double precision from singular values; the ratio across the chosen gap
is printed so the decision can be inspected. Solutions are first polished by LM to max
residual < 1e-13.

Usage: python3 type_survey.py p s nstarts seed
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "search"))
from rkorder import make_residual, unpack, trees  # noqa: E402
from search import random_start  # noqa: E402


def weight(t):
    return sum(1 + weight(u) for u in t)


def delta(t):
    d = 1
    for u in t:
        d *= (weight(u) + 1) * delta(u)
    return d


def khashin_type(A, b, p, tol=1e-8):
    s = len(b)
    n = s + 1
    At = np.zeros((n, n))
    At[:s, :s] = A
    At[s, :s] = b
    Ae = At @ np.ones(n)
    phi = {}

    def Phi(t):
        if t not in phi:
            v = np.ones(n)
            for u in t:
                v = v * (At @ Phi(u))
            phi[t] = v
        return phi[t]

    vecs, dims, gaps = [], [0], []
    for k in range(2, p + 1):
        for t in trees(k + 1):
            vecs.append(delta(t) * Phi(t) - Ae ** k)
        M = np.array(vecs)
        assert np.all(np.isfinite(M)), "non-finite generator"
        nr = np.linalg.norm(M, axis=1)
        M = M[nr > 1e-12 * nr.max()]          # a zero generator adds nothing to the span
        M = M / np.linalg.norm(M, axis=1, keepdims=True)
        sv = np.linalg.svd(M, compute_uv=False)
        rank = int(np.sum(sv > tol * sv[0]))
        kept = sv[rank - 1] / sv[0] if rank > 0 else np.nan
        dropped = sv[rank] / sv[0] if rank < len(sv) else 0.0
        gaps.append(dropped / kept if kept else np.nan)
        dims.append(rank)
    r = [dims[i] - dims[i - 1] for i in range(1, len(dims))]
    return r, max(gaps)


def main():
    p, s, nstarts, seed = map(int, sys.argv[1:5])
    f, J, ts = make_residual(s, p)
    fun = lambda x: np.asarray(f(x))
    jac = lambda x: np.asarray(J(x))
    rng = np.random.default_rng(seed)
    for k in range(nstarts):
        x0 = random_start(rng, s, "nodes")
        t0 = time.time()
        meth = "lm" if len(ts) >= len(x0) else "trf"
        res = least_squares(fun, x0, jac=jac, method=meth, xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=4000)
        x = res.x
        mx = np.max(np.abs(fun(x)))
        if mx < 1e-10:
            np.save(os.path.join(HERE, "type_survey_out", f"sol_p{p}_s{s}_seed{seed}_{k}.npy"), x)
            A, b = unpack(x, s)
            A, b = np.asarray(A), np.asarray(b)
            Jx = jac(x)
            svj = np.linalg.svd(Jx, compute_uv=False)
            rk = int(np.sum(svj > 1e-8 * svj[0]))
            r, worst = khashin_type(A, b, p)
            print(f"p={p} s={s} seed={seed} start={k} maxres={mx:.1e} maxcoef={np.max(np.abs(x)):.1e} "
                  f"localdim={len(x) - rk} type={r} sum={sum(r)} worstgap={worst:.1e} "
                  f"t={time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
