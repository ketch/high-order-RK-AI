"""Depth of the pipeline construction (pipe.py) predicted by the recursion observed in the builds (NOTES Section 3):
lambda(2) = 1; generation (q, K): lambda(K+1) = lambda(q) + (K - q) + r_K - 1; endpoint: depth = lambda(n) + e + r_e + 2,
p = n + e + 2, 0 <= e <= n. DP over generation sequences and splits. Usage: python3 depthdp.py PMAX"""
import sys
from functools import lru_cache


def r_(i):
    r = 0
    while r * (r + 1) // 2 < i:
        r += 1
    return r


@lru_cache(None)
def lam(m):
    """least lambda(m) and the generation list"""
    if m == 2:
        return 1, ((1, 1),)
    best = None
    K = m - 1
    for q in range(2, K + 1):
        if K <= 2 * q + 1 and q < m:
            lq, g = lam(q)
            v = lq + (K - q) + r_(K) - 1
            if best is None or v < best[0]:
                best = (v, g + ((q, K),))
    return best


def best_depth(p):
    out = []
    for n in range(2, p):
        e = p - n - 2
        if 0 <= e <= n:
            l, g = lam(n)
            out.append((l + e + r_(e) + 2, n, g))
    return min(out)


if __name__ == '__main__':
    for p in range(6, int(sys.argv[1]) + 1):
        d, n, g = best_depth(p)
        print(p, d, d - p, n, list(g))


@lru_cache(None)
def all_gens(m, cap=40):
    """the cap best generation lists (by lambda) for dense order m (top-k dynamic programming)"""
    if m == 2:
        return ((1, ((1, 1),)),)
    out = []
    K = m - 1
    for q in range(2, K + 1):
        if K <= 2 * q + 1:
            for lq, g in all_gens(q, cap):
                out.append((lq + (K - q) + r_(K) - 1, g + ((q, K),)))
    out.sort()
    return tuple(out[:cap])


def candidates(p, slack=1, maxn=12, dnmax=3):
    c = []
    for n in range(2, min(p, (p - 1) // 2 + dnmax + 1)):
        e = p - n - 2
        if 0 <= e <= n:
            for l, g in all_gens(n):
                c.append((l + e + r_(e) + 2, n, g))
    c.sort()
    b = c[0][0]
    return [x for x in c if x[0] <= b + slack][:maxn]
