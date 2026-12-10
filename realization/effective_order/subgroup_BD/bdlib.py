"""Rooted trees, characters, the Butcher product, and the D(1..n) relations (independent code, 2026-12-10).

Trees: a tree is the sorted tuple of its children; the one-vertex tree is ().  Characters are dicts
tree -> number (Fraction, float or complex); the empty tree has value 1 implicitly.
Product convention: (chi*psi)(t) = sum over root-keeping vertex sets R of t (including R empty)
chi(forest t minus R) psi(R)  ("chi first, then psi").
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product as iprod
import random

LEAF = ()


def canon(children):
    return tuple(sorted(children))


@lru_cache(maxsize=None)
def order(t):
    return 1 + sum(order(c) for c in t)


@lru_cache(maxsize=None)
def trees(n):
    if n == 1:
        return (LEAF,)
    out = set()
    for k in range(1, n):
        for t in trees(n - k):
            for s in trees(k):
                out.add(canon(t + (s,)))
    return tuple(sorted(out))


def trees_upto(N):
    return [t for n in range(1, N + 1) for t in trees(n)]


@lru_cache(maxsize=None)
def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


@lru_cache(maxsize=None)
def cuts(t):
    """All (trunk, forest) with trunk a nonempty root-keeping vertex set of t (as a tree), forest the
    tuple of the cut-off subtrees.  Each vertex subset is listed once."""
    opts = []
    for c in t:
        o = [(None, (c,))] + list(cuts(c))
        opts.append(o)
    res = []
    for choice in iprod(*opts):
        trunk = canon(tuple(r for r, f in choice if r is not None))
        forest = tuple(x for r, f in choice for x in f)
        res.append((trunk, forest))
    return tuple(res)


def fval(chi, forest):
    v = 1
    for s in forest:
        v = v * chi[s]
    return v


def prod(chi, psi, N):
    out = {}
    for t in trees_upto(N):
        v = chi[t]
        for R, P in cuts(t):
            v = v + fval(chi, P) * psi[R]
        out[t] = v
    return out


def inverse(chi, N):
    inv = {}
    for t in trees_upto(N):  # increasing order
        v = chi[t]
        for R, P in cuts(t):
            if R != t:
                v = v + fval(chi, P) * inv[R]
        inv[t] = -v
    return inv


def exact_flow(T, N):
    return {t: Fr(T) ** order(t) / gamma(t) for t in trees_upto(N)}


def identity(N, zero=Fr(0)):
    return {t: zero for t in trees_upto(N)}


def root_leaves(t):
    return sum(1 for c in t if c == LEAF)


def graft_leaves(v, k):        # v o .^k : k new leaves at the root of v
    return canon(v + (LEAF,) * k)


def bracket_leaves(v, k1):     # [v, .^(k1)] : new root with children v and k1 leaves
    return canon((v,) + (LEAF,) * k1)


def defect(chi, k, v):
    """D^k_chi(v) = k chi([v, .^(k-1)]) + chi(v o .^k) - chi(.)^k chi(v)."""
    return k * chi[bracket_leaves(v, k - 1)] + chi[graft_leaves(v, k)] - chi[LEAF] ** k * chi[v]


def relations(n, N):
    """All (k, v) with 1 <= k <= n and |v| + k <= N."""
    return [(k, v) for k in range(1, n + 1) for m in range(1, N - k + 1) for v in trees(m)]


def pivot_of(t, n):
    """If t is the pivot tree [v, .^(k-1)] of a relation (k, v), k <= n, return (k, v), else None."""
    l = root_leaves(t)
    w = [c for c in t if c != LEAF]
    if len(w) == 1 and l + 1 <= n:
        return (l + 1, w[0])
    if len(w) == 0 and 1 <= l <= n:
        return (l, LEAF)
    return None


def random_S(n, N, T, rnd=None, num=None):
    """A random element of S_n through order N with chi(.) = T.  Non-pivot trees get random values
    (num() if given, else random small rationals), pivot trees are solved from their relation."""
    rnd = rnd or random.Random(1)
    if num is None:
        num = lambda: Fr(rnd.randint(-9, 9), rnd.randint(1, 5))
    chi = {LEAF: T}
    for M in range(2, N + 1):
        for t in sorted(trees(M), key=lambda t: -root_leaves(t)):
            pv = pivot_of(t, n)
            if pv is None:
                chi[t] = num()
            else:
                k, v = pv
                if v == LEAF:      # (k+1) chi(b_k) = T^(k+1)
                    chi[t] = T ** (k + 1) / (k + 1)
                else:              # other tree v o .^k has more root leaves: already set
                    chi[t] = (T ** k * chi[v] - chi[graft_leaves(v, k)]) / k
    return chi


def random_char(N, T, rnd):
    chi = {t: Fr(rnd.randint(-9, 9), rnd.randint(1, 5)) for t in trees_upto(N)}
    chi[LEAF] = T
    return chi


def rk_char(A, b, N):
    s = len(b)
    W = {}
    for t in trees_upto(N):
        w = [1] * s
        for c in t:
            Ac = [sum(A[i][j] * W[c][j] for j in range(s)) for i in range(s)]
            w = [w[i] * Ac[i] for i in range(s)]
        W[t] = w
    return {t: sum(b[i] * W[t][i] for i in range(s)) for t in W}


# ---------- exact linear algebra over Q ----------
def rref(M):
    """Row-reduce a list of lists of Fractions; returns (R, pivots)."""
    M = [row[:] for row in M]
    piv = []
    r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def rank(M):
    return len(rref(M)[1]) if M else 0


def nullspace(M, ncol):
    if not M:
        return [[Fr(int(i == j)) for i in range(ncol)] for j in range(ncol)]
    R, piv = rref(M)
    free = [c for c in range(ncol) if c not in piv]
    basis = []
    for f in free:
        x = [Fr(0)] * ncol
        x[f] = Fr(1)
        for i, p in enumerate(piv):
            x[p] = -R[i][f]
        basis.append(x)
    return basis


def solve_random(M, rhs, ncol, rnd):
    """A random solution of M x = rhs (exact); raises if inconsistent."""
    aug = [row[:] + [r] for row, r in zip(M, rhs)]
    R, piv = rref(aug)
    if ncol in piv:
        raise ValueError("inconsistent system")
    free = [c for c in range(ncol) if c not in piv]
    x = [Fr(0)] * ncol
    for f in free:
        x[f] = Fr(rnd.randint(-9, 9), rnd.randint(1, 4))
    for i, p in enumerate(piv):
        x[p] = R[i][ncol] - sum(R[i][f] * x[f] for f in free)
    return x
