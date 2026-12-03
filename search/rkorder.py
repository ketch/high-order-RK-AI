"""Order-condition residuals and Jacobians for explicit RK methods, for numerical search.

Unknowns x = (strictly lower part of A, row by row; then b), length s(s-1)/2 + s.
Nodes are c = A 1. The residual for tree t is
    r_t = gamma(t) * b . Phi(t) - 1          (weighted, default)
or  r_t = b . Phi(t) - 1/gamma(t)            (unweighted).
"""
from functools import lru_cache

import numpy as np
import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)


@lru_cache(maxsize=None)
def trees(n):
    if n == 1:
        return [()]
    out = set()

    def gen(remaining, maxsize, acc):
        if remaining == 0:
            out.add(tuple(sorted(acc)))
            return
        for m in range(min(remaining, maxsize), 0, -1):
            for t in trees(m):
                gen(remaining - m, m, acc + [t])
    gen(n - 1, n - 1, [])
    return sorted(out)


@lru_cache(maxsize=None)
def order(t):
    return 1 + sum(order(u) for u in t)


@lru_cache(maxsize=None)
def gamma(t):
    g = order(t)
    for u in t:
        g *= gamma(u)
    return g


def all_trees(p):
    return [t for n in range(1, p + 1) for t in trees(n)]


def unpack(x, s):
    m = s * (s - 1) // 2
    il = np.tril_indices(s, -1)
    A = jnp.zeros((s, s)).at[il].set(x[:m])
    b = x[m:m + s]
    return A, b


def pack(A, b):
    s = len(b)
    il = np.tril_indices(s, -1)
    return np.concatenate([np.asarray(A)[il], np.asarray(b)])


def make_residual(s, p, weighted=True):
    ts = all_trees(p)
    g = np.array([gamma(t) for t in ts], dtype=float)

    def residual(x):
        A, b = unpack(x, s)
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

        vals = jnp.stack([b @ get_phi(t) for t in ts])
        if weighted:
            return g * vals - 1.0
        return vals - 1.0 / g

    f = jax.jit(residual)
    J = jax.jit(jax.jacfwd(residual))
    return f, J, ts


def nparams(s):
    return s * (s - 1) // 2 + s
