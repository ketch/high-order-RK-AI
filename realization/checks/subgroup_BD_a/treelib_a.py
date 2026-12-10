"""Checker a: independent rooted-tree / Butcher-group library (exact rational arithmetic).

Trees are canonical nested tuples: the one-vertex tree is (), and [t1,...,tm] is the sorted tuple of the
canonical children.  A character is a dict tree -> Fraction (value on the empty forest is 1).

Product convention (checked against tableau composition in calib_a.py):
    (chi psi)(t) = chi(t) + sum_{R nonempty root-keeping} chi(t \\ R) psi(R),
i.e. chi is applied first (chi on the cut-off forest, psi on the trunk containing the root).
"""
from fractions import Fraction
from itertools import product as iproduct
from functools import lru_cache
import random

LEAF = ()


def canon(children):
    return tuple(sorted(children))


def order(t):
    return 1 + sum(order(c) for c in t)


def graft(u, w):
    """u o w: w grafted at the root of u."""
    return canon(u + (w,))


def bracket(*ts):
    return canon(ts)


def with_leaves(v, k):
    """v o .^k"""
    return canon(v + (LEAF,) * k)


def bushy(k):
    """b_k = [.^k], order k+1"""
    return (LEAF,) * k


def trees_up_to(N):
    """dict M -> sorted list of trees of order M, M = 1..N (grow by adding a leaf anywhere)."""
    levels = {1: [LEAF]}

    def add_leaf_everywhere(t):
        out = {canon(t + (LEAF,))}
        for i, c in enumerate(t):
            rest = t[:i] + t[i + 1:]
            for c2 in add_leaf_everywhere(c):
                out.add(canon(rest + (c2,)))
        return out

    for M in range(2, N + 1):
        s = set()
        for t in levels[M - 1]:
            s |= add_leaf_everywhere(t)
        levels[M] = sorted(s)
    return levels


@lru_cache(maxsize=None)
def cuts(t):
    """All nonempty root-keeping vertex subsets R of t, as a list of (trunk, forest) with forest a
    sorted tuple of trees.  Each labelled subset counted once (multiplicities kept as repeats)."""
    options_per_child = []
    for c in t:
        opts = [(None, (c,))]  # child cut off completely
        for (tr, fo) in cuts(c):
            opts.append((tr, fo))
        options_per_child.append(opts)
    out = []
    for combo in iproduct(*options_per_child):
        kept = tuple(tr for (tr, fo) in combo if tr is not None)
        forest = tuple(x for (tr, fo) in combo for x in fo)
        out.append((canon(kept), tuple(sorted(forest))))
    return out


def fval(chi, forest):
    v = Fraction(1)
    for x in forest:
        v *= chi[x]
    return v


def mult(chi, psi, trees):
    """chi first, then psi; trees = iterable of trees (closed under taking subtrees)."""
    out = {}
    for t in trees:
        s = chi[t]
        for (tr, fo) in cuts(t):
            s += fval(chi, fo) * psi[tr]
        out[t] = s
    return out


def inverse(chi, levels, N):
    """chi^{-1} by recursion on order from (chi chi^-1)(t) = 0."""
    inv = {}
    for M in range(1, N + 1):
        for t in levels[M]:
            s = chi[t]
            for (tr, fo) in cuts(t):
                if tr == t:
                    continue  # coefficient fval(chi, ()) = 1 times inv[t]
                s += fval(chi, fo) * inv[tr]
            inv[t] = -s
    return inv


def all_trees(levels, N):
    return [t for M in range(1, N + 1) for t in levels[M]]


def exact_flow(levels, N, T=Fraction(1)):
    @lru_cache(maxsize=None)
    def gamma(t):
        g = order(t)
        for c in t:
            g *= gamma(c)
        return g
    return {t: Fraction(T) ** order(t) / gamma(t) for t in all_trees(levels, N)}


def identity(levels, N):
    return {t: Fraction(0) for t in all_trees(levels, N)}


def Dk(chi, k, v):
    """D^k_chi(v) = k chi([v, .^(k-1)]) + chi(v o .^k) - chi(.)^k chi(v)."""
    return k * chi[canon((v,) + (LEAF,) * (k - 1))] + chi[with_leaves(v, k)] - chi[LEAF] ** k * chi[v]


def relations(levels, N, n):
    """list of (k, v) with 1 <= k <= n and |v| + k <= N."""
    out = []
    for M in range(2, N + 1):
        for k in range(1, min(n, M - 1) + 1):
            for v in levels[M - k]:
                out.append((k, v))
    return out


def rk_character(A, b, levels, N):
    """alpha(t) = b^T Phi(t), Phi(.) = 1, Phi([t1..tm]) = prod_i A Phi(t_i) (componentwise)."""
    s = len(b)
    Phi = {}

    def phi(t):
        if t in Phi:
            return Phi[t]
        vec = [Fraction(1)] * s
        for c in t:
            pc = phi(c)
            Apc = [sum(A[i][j] * pc[j] for j in range(s)) for i in range(s)]
            vec = [vec[i] * Apc[i] for i in range(s)]
        Phi[t] = vec
        return vec

    return {t: sum(b[i] * phi(t)[i] for i in range(s)) for t in all_trees(levels, N)}


def compose_tableaux(A1, b1, A2, b2):
    """method 1 then method 2: A = [[A1, 0], [1 b1^T, A2]], b = (b1, b2)."""
    s1, s2 = len(b1), len(b2)
    A = [[Fraction(0)] * (s1 + s2) for _ in range(s1 + s2)]
    for i in range(s1):
        for j in range(s1):
            A[i][j] = A1[i][j]
    for i in range(s2):
        for j in range(s1):
            A[s1 + i][j] = b1[j]
        for j in range(s2):
            A[s1 + i][s1 + j] = A2[i][j]
    return A, list(b1) + list(b2)


def random_char(levels, N, rng, lo=-5, hi=5, den=7):
    return {t: Fraction(rng.randint(lo, hi), rng.randint(1, den)) for t in all_trees(levels, N)}


def tree_str(t):
    if t == LEAF:
        return "."
    return "[" + ",".join(tree_str(c) for c in t) + "]"
