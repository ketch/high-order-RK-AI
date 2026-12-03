"""Fast order-condition residuals, Jacobian and gradient for explicit RK methods.

Follows the ideas of D. K. Zhang's RungeKuttaToolKit.jl (MIT license; Numer. Algorithms 96 (2024)):

1. Butcher instruction table. Every needed tree is built from earlier ones by ONE operation:
   - extension  [u]    : Phi = A Phi(u)                 (matrix-vector product)
   - rooted sum u # v  : Phi = Phi(u) * Phi(v)          (elementwise product)
   Multi-leg trees are split into two factors that are both in the table; missing factors are
   added greedily (the factor that completes the most trees first), as in Zhang's
   `complete_subtrees`. Here instructions are also grouped by depth, so that each depth level is
   evaluated with a few vectorized numpy calls (one matmul for all extensions, one elementwise
   product for all rooted sums) instead of one call per tree.
2. Forward-mode Jacobian with respect to all parameters at once (dPhi has one extra axis).
3. Reverse-mode (adjoint) gradient of 0.5*||r||^2, at a cost of about two residual evaluations,
   for gradient-only optimizers such as L-BFGS (Zhang's RKTKSearch uses L-BFGS this way).

Conventions match rkorder.py: unknowns x = (strictly lower part of A row by row, then b);
residual r_t = gamma(t) * b.Phi(t) - 1 (weighted) or b.Phi(t) - 1/gamma(t) (unweighted);
trees are ordered as rkorder.all_trees(p).
"""
from collections import defaultdict
from itertools import combinations

import numpy as np
import scipy.sparse as sp

from rkorder import all_trees, gamma


# ---------------------------------------------------------------- tree helpers
def canon(children):
    return tuple(sorted(children))


def bipartitions(children):
    """All unordered splits of a multiset of children into two nonempty multisets."""
    ch = list(children)
    n = len(ch)
    seen = set()
    for k in range(1, n // 2 + 1):
        for idx in combinations(range(n), k):
            left = canon(ch[i] for i in idx)
            right = canon(ch[i] for i in range(n) if i not in idx)
            key = (left, right) if left <= right else (right, left)
            if key not in seen:
                seen.add(key)
                yield key


def necessary(trees):
    """Trees plus everything their evaluation needs, without choosing splits yet.
    A tree with one child needs the child; a tree with k >= 2 children needs each one-leg
    tree (child,) and, recursively, the child."""
    out = set()

    def add(t):
        if t in out:
            return
        out.add(t)
        if len(t) >= 2:
            for u in t:
                add((u,))
        for u in t:
            add(u)
    for t in trees:
        add(t)
    return out


def has_split(S, t):
    if len(t) <= 1:
        return True
    if len(t) == 2:
        return ((t[0],) in S) and ((t[1],) in S)
    return any(l in S and r in S for l, r in bipartitions(t))


def complete(trees):
    """Zhang's greedy completion: add factors until every multi-leg tree has a split whose
    two factors are both present."""
    S = necessary(trees)
    while True:
        missing = [t for t in S if not has_split(S, t)]
        if not missing:
            return S
        votes = defaultdict(set)
        for t in missing:
            for l, r in bipartitions(t):
                if l in S and r not in S:
                    votes[r].add(t)
                elif r in S and l not in S:
                    votes[l].add(t)
                elif l == r:
                    votes[l].add(t)
        assert votes, "no factor completes any tree"
        best = min(votes, key=lambda f: (-len(votes[f]), len(str(f)), str(f)))
        S |= necessary([best])


class Table:
    """Instruction table, grouped by depth.

    levels: list of (ext_out, ext_in, sum_out, sum_l, sum_r) integer index arrays, one entry per
    depth >= 1. Index 0 is the trivial tree (Phi = 1)."""

    def __init__(self, trees):
        S = complete(trees)
        depth, split = {(): 0}, {}

        def nverts(t):
            return 1 + sum(nverts(u) for u in t)
        for t in sorted(S, key=nverts):
            if t == ():
                continue
            if len(t) == 1:
                depth[t] = depth[t[0]] + 1
                split[t] = (t[0], None)
            else:
                cands = []
                if len(t) == 2:
                    cands = [((t[0],), (t[1],))]
                else:
                    cands = [(l, r) for l, r in bipartitions(t) if l in S and r in S]
                assert cands, f"no split for {t}"
                l, r = min(cands, key=lambda lr: (max(depth[lr[0]], depth[lr[1]]), str(lr)))
                depth[t] = max(depth[l], depth[r]) + 1
                split[t] = (l, r)
        order = sorted(S, key=lambda t: (depth[t], str(t)))
        assert order[0] == ()
        self.index = {t: i for i, t in enumerate(order)}
        self.n = len(order)
        self.n_ext = sum(1 for t in order if len(t) == 1)
        self.n_sum = sum(1 for t in order if len(t) >= 2)
        self.levels = []
        for d in range(1, max(depth.values()) + 1):
            eo, ei, so, sl, sr = [], [], [], [], []
            for t in order:
                if depth[t] != d:
                    continue
                l, r = split[t]
                if r is None:
                    eo.append(self.index[t]); ei.append(self.index[l])
                else:
                    so.append(self.index[t]); sl.append(self.index[l]); sr.append(self.index[r])
            self.levels.append(tuple(np.array(v, dtype=np.int64) for v in (eo, ei, so, sl, sr)))
        self.selected = np.array([self.index[t] for t in trees], dtype=np.int64)
        # sparse scatter matrices for the adjoint pass: (S @ X)[i] = sum of rows of X sent to i;
        # they handle repeated indices, which plain fancy-index assignment does not
        n = self.n

        def scatter(idx):
            return sp.csr_matrix((np.ones(len(idx)), (idx, np.arange(len(idx)))), shape=(n, len(idx)))
        self.scatter = [(scatter(sl), scatter(sr), scatter(ei)) for eo, ei, so, sl, sr in self.levels]
        self.scatter_sel = scatter(self.selected)


# ---------------------------------------------------------------- evaluator
class Evaluator:
    def __init__(self, s, p, weighted=True, trees=None, dtype=float, one=1.0):
        """dtype=object with one=mpmath.mpf(1) (or fractions.Fraction(1)) gives the same
        algorithms in arbitrary precision or exact arithmetic (residual and residual_jacobian;
        cost_gradient uses scipy.sparse and is float only)."""
        self.s, self.p = s, p
        self.dtype, self.one = dtype, one
        self.trees = list(trees) if trees is not None else all_trees(p)
        self.table = Table(self.trees)
        g = np.array([gamma(t) for t in self.trees], dtype=float)
        if dtype is float:
            self.w, self.c0 = (g, 1.0) if weighted else (np.ones_like(g), 1.0 / g)
        else:
            gi = np.array([one * gamma(t) for t in self.trees], dtype=object)
            onev = np.array([one] * len(self.trees), dtype=object)
            self.w, self.c0 = (gi, one) if weighted else (onev, onev / gi)
        self.il = np.tril_indices(s, -1)
        self.m = len(self.il[0])
        self.nvar = self.m + s

    def unpack(self, x):
        A = np.zeros((self.s, self.s), dtype=self.dtype)
        if self.dtype is not float:
            A[:] = self.one * 0
        A[self.il] = x[:self.m]
        return A, np.asarray(x[self.m:], dtype=self.dtype)

    def phi(self, A):
        P = np.empty((self.table.n, self.s), dtype=self.dtype)
        P[0] = self.one
        for eo, ei, so, sl, sr in self.table.levels:
            if len(eo):
                P[eo] = P[ei] @ A.T
            if len(so):
                P[so] = P[sl] * P[sr]
        return P

    def residual(self, x):
        A, b = self.unpack(x)
        P = self.phi(A)
        return self.w * (P[self.table.selected] @ b) - self.c0

    def residual_jacobian(self, x):
        """r and J = dr/dx, forward mode with all parameters at once."""
        A, b = self.unpack(x)
        s, m, T = self.s, self.m, self.table
        P = self.phi(A)
        dP = np.zeros((T.n, s, m), dtype=self.dtype)   # derivatives w.r.t. the m entries of A
        if self.dtype is not float:
            dP[:] = self.one * 0
        I, Jc = self.il
        ar = np.arange(m)
        for eo, ei, so, sl, sr in T.levels:
            if len(eo):
                # d(A v) = A dv + dA v ; dA for parameter k=(i,j) puts v_j into row i
                dP[eo] = np.matmul(A, dP[ei])
                dP[eo[:, None], I[None, :], ar[None, :]] += P[ei][:, Jc]
            if len(so):
                dP[so] = dP[sl] * P[sr][:, :, None] + P[sl][:, :, None] * dP[sr]
        sel = T.selected
        r = self.w * (P[sel] @ b) - self.c0
        Jm = np.empty((len(sel), self.nvar), dtype=self.dtype)
        Jm[:, :m] = self.w[:, None] * np.matmul(b, dP[sel])
        Jm[:, m:] = self.w[:, None] * P[sel]
        return r, Jm

    def cost_gradient(self, x):
        """f = 0.5*||r||^2 and its gradient, by reverse mode (adjoint) through the table."""
        assert self.dtype is float, "cost_gradient is implemented for float only"
        A, b = self.unpack(x)
        T = self.table
        P = self.phi(A)
        sel = T.selected
        r = self.w * (P[sel] @ b) - self.c0
        wr = self.w * r
        gb = P[sel].T @ wr
        G = T.scatter_sel @ np.outer(wr, b)    # adjoint of each Phi row
        gA = np.zeros((self.s, self.s))
        for (eo, ei, so, sl, sr), (Ssl, Ssr, Sei) in zip(reversed(T.levels), reversed(T.scatter)):
            if len(so):
                Gs = G[so]
                G += Ssl @ (Gs * P[sr]) + Ssr @ (Gs * P[sl])
            if len(eo):
                Ge = G[eo]
                gA += Ge.T @ P[ei]
                G += Sei @ (Ge @ A)
        g = np.concatenate([gA[self.il], gb])
        return 0.5 * float(r @ r), g
