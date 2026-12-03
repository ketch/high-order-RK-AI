"""Inspect the best least-squares point of the stage-order constraints of stages 1..K of a design:
which equations stay violated. Usage: python hi/prefix_inspect.py DESIGN K [tries]"""
import sys
import numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from scipy.optimize import least_squares
sys.path.insert(0, ".")
import designs_hi as H
import structured2 as S2
from rkorder import trees, order, gamma

name, K = sys.argv[1], int(sys.argv[2]); tries = int(sys.argv[3]) if len(sys.argv) > 3 else 6
d = H.DESIGNS[name]; d = dict(d, node=d["node"][:K], order=d["order"][:K])
small = [t for n in range(1, max(d["order"]) + 1) for t in trees(n)]
s = K; il = np.tril_indices(s, -1)
fixed = [(i, float(v)) for i, v in enumerate(d["node"]) if v is not None and i > 0]
labels = []
for i in range(1, s):
    for t in small:
        if 2 <= order(t) <= d["order"][i]:
            labels.append((i + 1, t))
labels += [("node", i + 1) for i, _ in fixed]
def resid(x):
    A = jnp.zeros((s, s)).at[il].set(x); c = A.sum(axis=1); phi = {}; out = []
    for t in sorted(small, key=order):
        v = jnp.ones(s)
        for u in t:
            v = v * (A @ phi[u])
        phi[t] = v
    for i in range(1, s):
        for t in small:
            if 2 <= order(t) <= d["order"][i]:
                out.append(gamma(t) * (A @ phi[t])[i] - c[i] ** order(t))
    out += [c[i] - v for i, v in fixed]
    return jnp.stack(out)
f = jax.jit(resid); J = jax.jit(jax.jacfwd(resid))
rng = np.random.default_rng(3); best = None
for _ in range(tries):
    x0 = S2.sequential_guess(d, small, rng)[il]
    r = least_squares(lambda x: np.asarray(f(x)), x0, jac=lambda x: np.asarray(J(x)), method="trf",
                      xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    m = np.max(np.abs(f(r.x)))
    if best is None or m < best[0]:
        best = (m, r.x)
m, x = best
A = np.zeros((s, s)); A[il] = x; c = A.sum(1)
rv = np.asarray(f(x)); Jm = np.asarray(J(x))
sv = np.linalg.svd(Jm, compute_uv=False)
print(name, "K", K, "orders", d["order"], "best max|r|", m, "neqs", len(rv), "nvars", len(x),
      "rank J", int(np.sum(sv > 1e-9 * sv[0])))
print("c", np.round(c, 4))
print("|A| max per row", np.round(np.abs(A).max(1), 3))
for k in np.argsort(-np.abs(rv))[:8]:
    print("  ", labels[k], rv[k])
