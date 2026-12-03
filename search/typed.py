"""Type-constrained residuals for explicit RK methods (Khashin's lower Butcher filtration).

Notation (Khashin 2009, 2013): extended matrix At = [[A, 0], [b, 0]] of size n = s+1,
ct = At e,  w_k = k At (ct^{*(k-1)}) - ct^{*k},  M'_k = span{Phi'_t : 2 <= w(t) <= k}.
M'_2 = span{w_2}, and for k >= 3

    M'_k = M'_{k-1} + span{w_k} + ct * M'_{k-1} + At M'_{k-1} + sum_{i+j=k, i,j>=2} M'_i * M'_j

(* = componentwise product). This follows from Khashin's Lemmas 5.2-5.4 and Corollary 5.5, and
is checked numerically against the tree-by-tree definition in check_typed.py.

The type is r_k = dim M'_k - dim M'_{k-1}. To impose  dim M'_k <= m_k  smoothly we keep an
orthonormal basis B_k (n x m_k): B_2 = w_2/|w_2|, and B_k = orth([B_{k-1}, C_k R_k]), where C_k
holds the generators of level k (columns scaled by 1/sqrt(|col|^2 + 1e-6)) and R_k is a fixed random matrix with
r_k columns. The residual for level k is (I - B_k B_k^T) C_k, which vanishes exactly when every
generator lies in the m_k-dimensional space spanned by B_k. For generic R_k this is equivalent to
dim M'_k <= m_k once dim M'_{k-1} <= m_{k-1} holds.
"""
import numpy as np
import jax
import jax.numpy as jnp

from rkorder import make_residual, unpack

jax.config.update("jax_enable_x64", True)


def generator_counts(r, kmax):
    """r: dict k -> r_k for k = 2..kmax (r_2 = 1). Returns m (dims) and q (generator counts)."""
    m = {2: 1}
    q = {}
    for k in range(3, kmax + 1):
        m[k] = m[k - 1] + r[k]
        qk = m[k - 1] + 1 + 2 * m[k - 1]
        for i in range(2, k // 2 + 1):
            j = k - i
            if j < 2:
                continue
            qk += m[i] * (m[i] + 1) // 2 if i == j else m[i] * m[j]
        q[k] = qk
    return m, q


def level_generators(k, B, ct, At, n):
    """Columns spanning M'_k given orthonormal bases B[i] of M'_i, i < k (B[k-1] included)."""
    cols = [B[k - 1]]
    wk = k * At @ (ct ** (k - 1)) - ct ** k
    cols.append(wk[:, None])
    cols.append(ct[:, None] * B[k - 1])
    cols.append(At @ B[k - 1])
    for i in range(2, k // 2 + 1):
        j = k - i
        if j < 2:
            continue
        Bi, Bj = B[i], B[j]
        if i == j:
            iu = np.triu_indices(Bi.shape[1])
            prod = (Bi[:, :, None] * Bi[:, None, :])[:, iu[0], iu[1]]
        else:
            prod = (Bi[:, :, None] * Bj[:, None, :]).reshape(n, -1)
        cols.append(prod)
    C = jnp.concatenate(cols, axis=1)
    # Scale columns to roughly unit size, but never magnify a column smaller than 1e-3: a column
    # that is zero up to rounding must stay negligible, or it would add a spurious direction.
    norms = jnp.sqrt(jnp.sum(C ** 2, axis=0) + 1e-6)
    return C / norms


def extended(x, s):
    A, b = unpack(x, s)
    n = s + 1
    At = jnp.zeros((n, n)).at[:s, :s].set(A).at[s, :s].set(b)
    return At


def make_typed_residual(s, p, r, kmax, seed=0, omega=1.0, bound=50.0, mu=1.0, weighted=True):
    """Residual = [order conditions (all trees, order <= p); omega * rank residuals for
    k = 3..kmax; mu * max(0, |x| - bound)]."""
    m, q = generator_counts(r, kmax)
    rng = np.random.default_rng(seed)
    R = {k: jnp.asarray(rng.normal(size=(q[k], r[k]))) for k in range(3, kmax + 1)}
    f_order, _, ts = make_residual(s, p, weighted)
    n = s + 1

    def typed(x):
        At = extended(x, s)
        ct = At @ jnp.ones(n)
        w2 = 2 * At @ ct - ct ** 2
        B = {2: (w2 / jnp.sqrt(jnp.sum(w2 ** 2)))[:, None]}
        res = []
        for k in range(3, kmax + 1):
            C = level_generators(k, B, ct, At, n)
            Q, _ = jnp.linalg.qr(jnp.concatenate([B[k - 1], C @ R[k]], axis=1))
            B[k] = Q
            res.append((C - Q @ (Q.T @ C)).ravel())
        return jnp.concatenate(res)

    def full(x):
        return jnp.concatenate([f_order(x), omega * typed(x),
                                mu * jnp.maximum(0.0, jnp.abs(x) - bound)])

    F = jax.jit(full)
    J = jax.jit(jax.jacfwd(full))
    return F, J, jax.jit(typed), m, q, len(ts)


def parse_type(s, p):
    """'1,2,2,2,2,1' -> {3: 1, 4: 2, ...}; r_2 = 1 is implied; entries are r_3..r_kmax."""
    vals = [int(v) for v in s.split(",")]
    r = {2: 1}
    for i, v in enumerate(vals):
        r[3 + i] = v
    return r, 2 + len(vals)
