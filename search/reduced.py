"""Reduced parametrization of explicit RK methods with Khashin's assumptions up to level 3.

Built in (both known 13-stage order-9 methods satisfy all of these exactly):
  * c = A 1 (row sums), c_2 fixed (Khashin 2009, Prop. 3.11: under C(2) and D(1) the order
    does not depend on c_2), default c_2 = 1;
  * b_2 = 0;
  * C(2) at every stage k >= 3:  sum_j a_kj c_j = c_k^2 / 2   (eliminates a_k2);
  * level 3 (dim B'_3 = 1), Khashin's ANODE 2013 slides, for k >= 4:
        a_k3 = ( c_k^2 (c_k - c_3) - sum_{i=4}^{k-1} a_ki c_i (3 c_i - 2 c_3) ) / c_3^2.
Left as residuals: all order conditions (trees of order <= p) and D(1),
    sum_i b_i a_ij = b_j (1 - c_j),  j = 1..s.

Free unknowns z: c_3..c_s, a_kj for 5 <= k <= s and 4 <= j <= k-1 (row by row), b_j for j != 2.
"""
import numpy as np
import jax
import jax.numpy as jnp

from rkorder import make_residual

jax.config.update("jax_enable_x64", True)


def layout(s):
    nc = s - 2
    aidx = [(k, j) for k in range(5, s + 1) for j in range(4, k)]
    nb = s - 1
    return nc, aidx, nb


def nfree(s):
    nc, aidx, nb = layout(s)
    return nc + len(aidx) + nb


def build(z, s, c2=1.0):
    """z -> (A, b) as jnp arrays."""
    nc, aidx, nb = layout(s)
    c = jnp.concatenate([jnp.array([0.0, c2]), z[:nc]])
    afree = z[nc:nc + len(aidx)]
    bfree = z[nc + len(aidx):]
    b = jnp.concatenate([bfree[:1], jnp.zeros(1), bfree[1:]])
    pos = {kj: i for i, kj in enumerate(aidx)}
    A = jnp.zeros((s, s))
    A = A.at[1, 0].set(c2)
    c3 = c[2]
    for k in range(3, s + 1):           # 1-based stage index
        row = jnp.zeros(s)
        for j in range(4, k):
            row = row.at[j - 1].set(afree[pos[(k, j)]])
        ck = c[k - 1]
        if k >= 4:
            ssum = sum(row[i - 1] * c[i - 1] * (3 * c[i - 1] - 2 * c3) for i in range(4, k))
            row = row.at[2].set((ck ** 2 * (ck - c3) - ssum) / c3 ** 2)
        # C(2): sum_{j>=2} a_kj c_j = ck^2/2  ->  a_k2
        s2 = sum(row[j - 1] * c[j - 1] for j in range(3, k))
        row = row.at[1].set((ck ** 2 / 2 - s2) / c2)
        row = row.at[0].set(ck - jnp.sum(row[1:]))
        A = A.at[k - 1].set(row)
    return A, b


def make_reduced_residual(s, p, bound=50.0, mu=1.0, wD=1.0, c2=1.0):
    f_order, _, ts = make_residual(s, p, weighted=True)
    il = np.tril_indices(s, -1)

    def full(z):
        A, b = build(z, s, c2)
        x = jnp.concatenate([A[il], b])
        c = A @ jnp.ones(s)
        D1 = b @ A - b * (1 - c)
        return jnp.concatenate([f_order(x), wD * D1, mu * jnp.maximum(0.0, jnp.abs(x) - bound)])

    def to_x(z):
        A, b = build(z, s, c2)
        return jnp.concatenate([A[il], b])

    return jax.jit(full), jax.jit(jax.jacfwd(full)), jax.jit(to_x), len(ts)


def from_tableau(A, b):
    """Inverse of build for a tableau that satisfies the built-in assumptions (for checks)."""
    s = len(b)
    c = A.sum(1)
    nc, aidx, nb = layout(s)
    z = np.concatenate([c[2:], [A[k - 1, j - 1] for k, j in aidx], [b[0]], b[2:]])
    return z, c[1]
