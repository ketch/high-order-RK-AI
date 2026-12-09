"""Checker b: rooted-tree counts (A000081 by the standard Euler-transform recursion), N_p = trees of order 1..p,
and the least s with s(s+1)/2 >= N (generic length bound), for all trees and for caterpillars (2^{p-1}).
Also enumerates rooted trees up to order 9 explicitly and counts caterpillars (every vertex has at most one non-leaf child)."""
from math import isqrt
def a000081(n):
    a = [0, 1]
    for m in range(1, n):
        s = 0
        for k in range(1, m + 1):
            d_sum = sum(d * a[d] for d in range(1, k + 1) if k % d == 0)
            s += d_sum * a[m - k + 1]
        a.append(s // m)
    return a  # a[n] = number of rooted trees with n vertices
def least_s(N):
    s = isqrt(2 * N)
    while s * (s + 1) // 2 < N: s += 1
    while s > 0 and (s - 1) * s // 2 >= N: s -= 1
    return s
# explicit enumeration: trees as sorted tuples of child trees
from functools import lru_cache
from itertools import combinations_with_replacement
def trees(n, memo={}):
    if n in memo: return memo[n]
    if n == 1: memo[1] = [()]; return memo[1]
    out = set()
    def forests(m, maxt):
        if m == 0: yield (); return
        for k in range(1, m + 1):
            for t in trees(k):
                if maxt is None or (k, t) <= maxt:
                    for f in forests(m - k, (k, t)):
                        yield ((k, t),) + f
    for f in forests(n - 1, None):
        out.add(tuple(sorted((t for _, t in f), key=repr)))
    memo[n] = sorted(out, key=repr); return memo[n]
def is_cat(t):
    return sum(1 for ch in t if ch != ()) <= 1 and all(is_cat(ch) for ch in t)

if __name__ == '__main__':
    a = a000081(32)
    print("A000081 1..12:", a[1:13])
    for p in (10, 12, 15, 20, 31):
        N = sum(a[1:p + 1]); Nc = 2 ** (p - 1)
        print(f"p={p}: N_p={N} ({N:.3e}) generic l_p >= {least_s(N)};  2^(p-1)={Nc}, generic in G_cat >= {least_s(Nc)}")
    for n in range(1, 10):
        T = trees(n)
        print(n, len(T), a[n], "caterpillars:", sum(is_cat(t) for t in T), "2^(n-2)=", 2 ** (n - 2) if n >= 2 else 1)
