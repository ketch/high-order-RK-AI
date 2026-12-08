"""Rooted trees and exact order checks; self-contained.

A tree is a sorted tuple of its subtrees. Works for any coefficient type with +, *, ==.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement

@lru_cache(None)
def trees(n):
    """All rooted trees with n vertices."""
    if n == 1: return ((),)
    out = set()
    def rec(rem, maxk, acc):
        if rem == 0:
            out.add(tuple(sorted(acc))); return
        for k in range(min(rem, maxk), 0, -1):
            for t in trees(k): rec(rem - k, k, acc + [t])
    rec(n - 1, n - 1, [])
    return tuple(sorted(out))

COUNTS = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719]
for _n, _c in enumerate(COUNTS[:8], 1): assert len(trees(_n)) == _c

@lru_cache(None)
def size(t): return 1 + sum(size(u) for u in t)
@lru_cache(None)
def gamma(t):
    g = size(t)
    for u in t: g *= gamma(u)
    return g

def residuals(A, b, p, one=Fraction(1), pmin=1):
    """dict tree -> b.Phi(t) - 1/gamma(t), for pmin <= |t| <= p."""
    s = len(b); zero = one - one; memo = {}
    nz = [[(j, A[i][j]) for j in range(i) if A[i][j] != 0] for i in range(s)]
    for i in range(s):
        for j in range(i, s): assert A[i][j] == 0, "not explicit"
    def APhi(t):
        if t not in memo:
            f = phi(t)
            v = []
            for i in range(s):
                a = zero
                for j, x in nz[i]: a = a + x * f[j]
                v.append(a)
            memo[t] = v
        return memo[t]
    def phi(t):
        v = [one] * s
        for u in t:
            w = APhi(u); v = [x * y for x, y in zip(v, w)]
        return v
    res = {}
    for n in range(pmin, p + 1):
        for t in trees(n):
            f = phi(t); a = zero
            for x, y in zip(b, f):
                if x != 0: a = a + x * y
            res[t] = a - one * Fraction(1, gamma(t)) if not isinstance(one, float) else a - 1 / gamma(t)
    return res

def exact_order(A, b, pmax=12, one=Fraction(1)):
    """Largest p <= pmax such that all conditions up to p hold exactly."""
    for n in range(1, pmax + 1):
        r = residuals(A, b, n, one, n)
        if any(v != 0 for v in r.values()):
            return n - 1, sum(v != 0 for v in r.values()), len(r)
    return pmax, 0, 0

if __name__ == "__main__":
    h = Fraction(1, 2)
    A = [[0]*4, [h,0,0,0], [0,h,0,0], [0,0,1,0]]; b = [Fraction(1,6), Fraction(1,3), Fraction(1,3), Fraction(1,6)]
    assert exact_order(A, b)[0] == 4
    print("selftest ok")
