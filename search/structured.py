"""Structured (Stepanov-type) numerical search for explicit RK methods.

A design fixes, for each stage i = 1..s:
  node[i]   : None (free), a number (fixed node), or a label "L2".."L5" etc. naming a quadrature node;
  weighted  : whether b_i may be nonzero (False -> b_i = 0 is imposed);
  order[i]  : the stage order (Stepanov, Def. 4.2) imposed at stage i: Q_i(t) = 0 for 2 <= |t| <= order[i].
Optionally D(1) (d_0 = bA - b.(1-c)^T = 0) is imposed.

Residuals: all order conditions gamma(t) b.Phi(t) - 1 for |t| <= p, plus the structural equations.
Solved by Levenberg-Marquardt from random starts that respect the design.

Usage (as a module): see run_design(); command line: python3 structured.py DESIGN_NAME nstarts seed outdir
"""
import json
import os
import sys
import time

import numpy as np
import jax
import jax.numpy as jnp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rkorder import all_trees, gamma, order, unpack  # noqa: E402

jax.config.update("jax_enable_x64", True)


def gauss_lobatto(n):
    """Nodes and weights of the n-point Lobatto rule on [0, 1] (endpoints included)."""
    from numpy.polynomial import legendre as L
    # interior nodes: roots of P'_{n-1} on [-1, 1]
    coef = np.zeros(n)
    coef[-1] = 1
    inner = np.sort(np.real(L.legroots(L.legder(coef))))
    x = np.concatenate([[-1.0], inner, [1.0]])
    Pn1 = L.legval(x, coef)
    w = 2.0 / (n * (n - 1) * Pn1**2)
    return (x + 1) / 2, w / 2


def radau_right(n):
    """Nodes and weights of the n-point Radau rule on [0, 1] including the right endpoint 1."""
    from numpy.polynomial import legendre as L
    a = np.zeros(n + 1)
    a[n] = 1
    bb = np.zeros(n + 1)
    bb[n - 1] = 1
    x = np.sort(np.real(L.legroots(a - bb)))          # P_n - P_{n-1}: includes x = 1
    x = (x + 1) / 2
    V = np.vander(x, n, increasing=True).T
    w = np.linalg.solve(V, 1.0 / np.arange(1, n + 1))
    return x, w


def make_system(design, p):
    s = len(design["node"])
    ts = all_trees(p)
    g = np.array([gamma(t) for t in ts], dtype=float)
    so_trees = {i: [t for t in ts if 2 <= order(t) <= design["order"][i]] for i in range(s)}
    fixed_nodes = [(i, float(v)) for i, v in enumerate(design["node"]) if v is not None]
    zero_b = [i for i in range(s) if not design["weighted"][i]]
    eq_nodes = design.get("equal", [])          # list of (i, j): c_i = c_j
    impose_D1 = design.get("D1", True)

    def residual(x):
        A, b = unpack(x, s)
        c = A.sum(axis=1)
        phi, Aphi = {}, {}

        def get_phi(t):
            if t not in phi:
                v = jnp.ones(s)
                for u in t:
                    v = v * get_Aphi(u)
                phi[t] = v
            return phi[t]

        def get_Aphi(t):
            if t not in Aphi:
                Aphi[t] = A @ get_phi(t)
            return Aphi[t]

        out = [g * jnp.stack([b @ get_phi(t) for t in ts]) - 1.0]
        # stage order: Q_i(t) = (A Phi(t))_i - c_i^{|t|}/t! = 0, scaled by t!
        rows = []
        for i in range(s):
            for t in so_trees[i]:
                rows.append(gamma(t) * get_Aphi(t)[i] - c[i] ** order(t))
        if rows:
            out.append(jnp.stack(rows))
        if fixed_nodes:
            out.append(jnp.stack([c[i] - v for i, v in fixed_nodes]))
        if eq_nodes:
            out.append(jnp.stack([c[i] - c[j] for i, j in eq_nodes]))
        if zero_b:
            out.append(jnp.stack([b[i] for i in zero_b]))
        if impose_D1:
            out.append(b @ A - b * (1 - c))
        return jnp.concatenate(out)

    nord = len(ts)
    return jax.jit(residual), jax.jit(jax.jacfwd(residual)), nord


def random_start(rng, design):
    s = len(design["node"])
    c = np.zeros(s)
    for i in range(1, s):
        v = design["node"][i]
        c[i] = float(v) if v is not None else rng.uniform(0.05, 0.95)
    for i, j in design.get("equal", []):
        c[i] = c[j]
    A = np.zeros((s, s))
    for i in range(1, s):
        w = rng.normal(size=i)
        w = w - w.mean() + 1.0 / i
        A[i, :i] = c[i] * w
    b = np.where(design["weighted"], rng.uniform(0.0, 1.0, s), 0.0)
    b = b / b.sum()
    il = np.tril_indices(s, -1)
    return np.concatenate([A[il], b])


def run_design(design, p, nstarts, seed, outdir, max_nfev=3000, log_name=None):
    os.makedirs(outdir, exist_ok=True)
    f, J, nord = make_system(design, p)
    fun = lambda x: np.asarray(f(x))
    jac = lambda x: np.asarray(J(x))
    rng = np.random.default_rng(seed)
    name = log_name or design["name"]
    log = open(os.path.join(outdir, f"log_{name}_seed{seed}.txt"), "a")
    x0 = random_start(rng, design)
    print(f"# design {json.dumps(design)} p={p} equations={len(fun(x0))} (order {nord}) unknowns={len(x0)}",
          file=log, flush=True)
    found = 0
    for k in range(nstarts):
        x0 = random_start(rng, design) if k else x0
        t0 = time.time()
        res = least_squares(fun, x0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=max_nfev)
        r = fun(res.x)
        mx_all, mx_ord = np.max(np.abs(r)), np.max(np.abs(r[:nord]))
        print(f"{k} max_all {mx_all:.3e} max_order {mx_ord:.3e} nfev {res.nfev} t {time.time() - t0:.1f}"
              f" maxcoef {np.max(np.abs(res.x)):.2e}", file=log, flush=True)
        if mx_all < 1e-11:
            found += 1
            np.save(os.path.join(outdir, f"sol_{name}_seed{seed}_{k}.npy"), res.x)
    return found
