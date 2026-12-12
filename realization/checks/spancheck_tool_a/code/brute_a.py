"""Check A of the spancheck tool: an independent brute-force reference (written without reading the tool's
tests/brute.py beyond its header). Trees are sorted tuples of root subtrees (leaf = ()), the same canonical form
as spancheck.tree output, so trees can be compared directly.

Field: Q (Fraction) or F_P (ints mod P). Elementary weights u(t) = prod_i (A u(t_i)), condition b.u(t) = 1/gamma(t).
"""
from fractions import Fraction
from functools import lru_cache

A000081 = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766]


def trees_by_order(pmax):
    """T[n] = list of all rooted trees with n vertices (each a sorted tuple of children)."""
    T = {1: [()]}
    allsmaller = [()]  # all trees of order < n, in a fixed list
    for n in range(2, pmax + 1):
        res = set()

        # forests of total order n-1: nonincreasing sequences of indices into allsmaller
        def rec(remaining, maxidx, children):
            if remaining == 0:
                res.add(tuple(sorted(children)))
                return
            for k in range(maxidx, -1, -1):
                t = allsmaller[k]
                sz = order(t)
                if sz <= remaining:
                    rec(remaining - sz, k, children + [t])
        rec(n - 1, len(allsmaller) - 1, [])
        T[n] = sorted(res)
        assert n >= len(A000081) or len(T[n]) == A000081[n], (n, len(T[n]))
        allsmaller = allsmaller + T[n]
    return T


@lru_cache(maxsize=None)
def order(t):
    return 1 + sum(order(c) for c in t)


@lru_cache(maxsize=None)
def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


class Qf:
    name = 'Q'

    def conv(self, x):
        return Fraction(x)

    def inv_int(self, k):
        return Fraction(1, k)

    def norm(self, x):
        return x


class Fp:
    def __init__(self, P):
        self.P = P
        self.name = 'F_%d' % P

    def conv(self, x):
        x = Fraction(x)
        return x.numerator * pow(x.denominator, -1, self.P) % self.P

    def inv_int(self, k):
        return pow(k, -1, self.P)

    def norm(self, x):
        return x % self.P


def residuals(A, b, pmax, F, T=None):
    """dict tree -> residual b.u(t) - 1/gamma(t) (in F), for all trees of order <= pmax"""
    s = len(b)
    T = T or trees_by_order(pmax)
    U = {}

    def u(t):
        if t in U:
            return U[t]
        v = [F.conv(1)] * s
        for c in t:
            uc = u(c)
            Auc = [F.norm(sum(A[i][j] * uc[j] for j in range(s))) for i in range(s)]
            v = [F.norm(x * y) for x, y in zip(v, Auc)]
        U[t] = v
        return v
    out = {}
    for n in range(1, pmax + 1):
        for t in T[n]:
            out[t] = F.norm(sum(x * y for x, y in zip(b, u(t))) - F.inv_int(gamma(t)))
    return out


def first_failure(res, pmax, T):
    """(first failing order or None, list of failing trees of that order)"""
    for n in range(1, pmax + 1):
        bad = [t for t in T[n] if res[t] != 0]
        if bad:
            return n, bad
    return None, []
