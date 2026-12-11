"""Additions to ../game_search/env.py (imported unchanged).

special_nodes2(S, m, H, Lc): special nodes of the constraint matrix of a move *including* the rows U_(Lc-1)
  (the restriction "not useful below level Lc"); env.State.special_nodes ignores those rows. Returns
  (roots in F_P, degree of the rank-drop locus after removing 0 and earlier nodes, generic rank).
  The locus is gcd(det(L1 X(y) R1), det(L2 X(y) R2)) for random L, R, as in env.State.special_nodes.
"""
import numpy as np
from env import P, Jpoly, Tpoly
from linalg import rank, det, interpolate, pgcd, pmod, _pdiv, roots


def constraint_rows(S, y, m, H, Lc, fresh):
    X = S.chain_rows(y, m, H, fresh=fresh)
    L = H + m
    if Lc > 0:
        extra = [np.concatenate([u, np.zeros(L - len(u), dtype=np.int64)]) for u in S.U(Lc - 1)]
        if extra:
            X = np.vstack([X, np.array(extra, dtype=np.int64)]) if X.shape[0] else np.array(extra, dtype=np.int64)
    return X


def special_nodes2(S, m, H, Lc=0, maxdeg=80):
    if H < 1 or H + m - 1 > S.k:
        return [], -1, -1
    rng = S.rng
    X0 = constraint_rows(S, 0, m, H, Lc, True)
    X1 = constraint_rows(S, 1, m, H, Lc, True)
    if X0.shape[0] == 0:
        return [], -1, 0
    D1 = (X1 - X0) % P
    if not np.any(D1):
        return [], -1, rank(X0.copy())
    yr = int(rng.integers(2, P))
    r0 = rank((X0 + yr * D1) % P)
    if r0 == 0 or r0 > maxdeg:
        return [], -1, r0
    polys = []
    for _ in range(2):
        Lm = rng.integers(0, P, size=(r0, X0.shape[0])).astype(np.int64)
        Rm = rng.integers(0, P, size=(X0.shape[1], r0)).astype(np.int64)
        from linalg import matmul
        A0 = matmul(matmul(Lm, X0), Rm)
        A1 = matmul(matmul(Lm, D1), Rm)
        xs = [int(v) for v in rng.integers(2, P, size=r0 + 1)]
        ys = [det((A0 + x * A1) % P) for x in xs]
        polys.append(interpolate(xs, ys))
    g = pgcd(polys[0], polys[1])
    for c0 in set(S.c):
        lin = np.array([(-c0) % P, 1], dtype=np.int64)
        while g.shape[0] > 1 and pmod(g, lin).shape[0] == 0:
            g = _pdiv(g, lin)
    deg = g.shape[0] - 1
    out = []
    for y in roots(g, rng):
        if y == 0 or y in S.c:
            continue
        if rank((X0 + y * D1) % P) < r0:
            out.append(y)
    return out, deg, r0
