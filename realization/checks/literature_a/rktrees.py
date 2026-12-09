"""Independent order-condition checker (exact rational arithmetic) for explicit RK methods.

Written 2026-12-09 for the check of the literature notes. Rooted trees are canonical nested
sorted tuples; the order condition for tree t is b . g(t) = 1/gamma(t), where
g(leaf) = 1 (vector of ones) and g([t1,...,tm]) = prod_k (A g(tk)) (componentwise product).
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement


@lru_cache(None)
def trees(n):
    """All rooted trees with n nodes, as canonical sorted tuples of children."""
    if n == 1:
        return [()]
    out = set()

    def forests(m, maxtree):
        # multisets of trees with total m nodes; trees listed in nondecreasing canonical order
        if m == 0:
            yield ()
            return
        for k in range(1, m + 1):
            for t in trees(k):
                key = (k, t)
                if maxtree is not None and key < maxtree:
                    continue
                for rest in forests(m - k, key):
                    yield (key,) + rest

    for f in forests(n - 1, None):
        out.add(tuple(sorted(t for _, t in f)))
    return sorted(out)


def order(t):
    return 1 + sum(order(c) for c in t)


@lru_cache(None)
def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def make_checker(A, b):
    s = len(b)
    A = [[F(x) for x in row] for row in A]
    b = [F(x) for x in b]
    cache = {}

    def g(t):
        if t in cache:
            return cache[t]
        v = [F(1)] * s
        for c in t:
            gc = g(c)
            Agc = [sum(A[i][j] * gc[j] for j in range(s)) for i in range(s)]
            v = [v[i] * Agc[i] for i in range(s)]
        cache[t] = v
        return v

    def residual(t):
        return sum(b[i] * g(t)[i] for i in range(s)) - F(1, gamma(t))

    return residual


def order_report(A, b, pmax):
    """Return list of (n, number of trees, number satisfied) for n = 1..pmax and the classical order."""
    res = make_checker(A, b)
    rep = []
    p = 0
    ok_so_far = True
    for n in range(1, pmax + 1):
        T = trees(n)
        nsat = sum(1 for t in T if res(t) == 0)
        rep.append((n, len(T), nsat))
        if ok_so_far and nsat == len(T):
            p = n
        else:
            ok_so_far = False
    return rep, p


def levels(A):
    """Level of each stage (stage 1 has level 0) from the nonzero pattern of strictly lower A."""
    s = len(A)
    lev = []
    for i in range(s):
        deps = [lev[j] for j in range(i) if A[i][j] != 0]
        lev.append(1 + max(deps) if deps else 0)
    return lev


if __name__ == "__main__":
    print([len(trees(n)) for n in range(1, 11)])  # expect 1 1 2 4 9 20 48 115 286 719
