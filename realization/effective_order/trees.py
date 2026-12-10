"""Rooted trees, elementary weights and the Butcher-group product, for effective-order conditions.

Conventions (checked by `selftest()`):
- A tree is a sorted tuple of its children (each a tree); () is the one-vertex tree.
- B-series y1 = y0 + sum_t h^|t| a(t) F(t) / sigma(t); exact flow e(t) = 1/gamma(t);
  an RK method has a(t) = b . Phi(t) (elementary weight).
- Product "a then b" (a applied first): (a*b)(t) = sum over admissible cuts of a(pruned forest) * b(trunk),
  with a(empty forest) = 1, b(empty trunk) = 1 (Hairer-Lubich-Wanner, GNI, Section III.1.4).
- Effective order p (Butcher 2016, Subsection 388): there is a character beta with
  (alpha*beta)(t) = (beta*e)(t) for all |t| <= p, i.e. Phi_alpha = beta^{-1} o flow o beta.
  beta(one-vertex tree) = 0 may be assumed (beta -> beta*e^theta keeps the identity); beta on trees of
  order p cancels, so beta is needed on trees of order 2..p-1.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
import math


def trees_of_order(n):
    return _trees(n)


@lru_cache(None)
def _trees(n):
    if n == 1:
        return [()]
    out = set()
    # root plus a multiset of children with total order n-1
    for forest in _forests(n - 1):
        out.add(tuple(sorted(forest)))
    return sorted(out, key=lambda t: (repr(t)))


@lru_cache(None)
def _forests(n, maxkey=None):
    """All multisets (as sorted tuples) of trees with total order n."""
    res = set()
    if n == 0:
        return [()]
    for k in range(1, n + 1):
        for t in _trees(k):
            for rest in _forests(n - k):
                res.add(tuple(sorted((t,) + rest)))
    return sorted(res)


def order(t):
    return 1 + sum(order(c) for c in t)


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def sigma(t):
    s = 1
    from collections import Counter
    for c, m in Counter(t).items():
        s *= math.factorial(m) * sigma(c) ** m
    return s


@lru_cache(None)
def keep_root_cuts(t):
    """Admissible cuts keeping the root: list of (forest tuple sorted, trunk tree), with repetition."""
    opts_per_child = []
    for c in t:
        opts = [((c,), None)]  # cut the edge to c
        opts += [(f, tr) for (f, tr) in keep_root_cuts(c)]
        opts_per_child.append(opts)
    out = []
    for choice in product(*opts_per_child):
        forest = tuple(sorted(sum((f for f, _ in choice), ())))
        trunk = tuple(sorted(tr for _, tr in choice if tr is not None))
        out.append((forest, trunk))
    return out


@lru_cache(None)
def coproduct(t):
    """dict (forest, trunk) -> multiplicity, trunk None = empty (the cut removing the whole tree)."""
    d = {((t,), None): 1}
    for f, tr in keep_root_cuts(t):
        d[(f, tr)] = d.get((f, tr), 0) + 1
    return d


def product_char(a, b, t):
    """(a*b)(t), a applied first. a, b: dicts tree -> value."""
    s = 0
    for (f, tr), m in coproduct(t).items():
        v = m
        for u in f:
            v = v * a[u]
        if tr is not None:
            v = v * b[tr]
        s += v
    return s


def all_trees(p):
    return [t for n in range(1, p + 1) for t in trees_of_order(n)]


def rk_char(A, b, trees):
    s = len(b)
    phi = {}
    out = {}
    for t in trees:  # trees sorted by order, children come first
        v = [1] * s
        for c in t:
            pc = phi[c]
            w = [sum(A[i][j] * pc[j] for j in range(s)) for i in range(s)]
            v = [v[i] * w[i] for i in range(s)]
        phi[t] = v
        out[t] = sum(b[i] * v[i] for i in range(s))
    return out


def exact_char(trees):
    return {t: Fraction(1, gamma(t)) for t in trees}


def selftest(p=6):
    T = all_trees(p)
    counts = [len(trees_of_order(n)) for n in range(1, p + 1)]
    assert counts[:6] == [1, 1, 2, 4, 9, 20][:p], counts
    e = exact_char(T)
    e2 = {t: Fraction(2 ** order(t), gamma(t)) for t in T}
    for t in T:
        assert product_char(e, e, t) == e2[t]
    # sum_{|t|=n} n!/(sigma gamma) = (n-1)! (number of increasingly labelled trees = recursive trees)
    for n in range(1, p + 1):
        assert sum(Fraction(math.factorial(n), sigma(t) * gamma(t)) for t in trees_of_order(n)) == math.factorial(n - 1)
    return True


if __name__ == "__main__":
    print(selftest(7))
