"""Stage lower bounds for explicit RKN methods from Lemma 1 and Theorem 3 (NOTES.md Section 3.6).

d_k (and dh_k) lower bounds, valid for 2k <= p-1:
  d_0 = d_1 = 0;  d_{j+2} >= d_j + 1 (Lemma 1);  d_{j+4} >= d_j + delta(j) with (delta+1)(delta+6) >= j+1 (Theorem 3,
  needs 2(j+4) <= p-1).  (The START/END refinements of Section 3.2 are not used, so the result can be < p-1.)
Count: p = 2q+1: n >= q+1 + d_q + dh_q;  p = 2q: n >= q + d_{q-1} + dh_q  (dh uses only 2k <= ... no uniqueness needed,
but Theorem 3 for rows needs 2(j+4) <= p-1, so dh_q is bounded with the same recursion up to q-1 and one Lemma-1 step).
Prints the bound max(count, p-1) and the leading-order comparison with p^{3/2}.
"""
import math
import sys


def delta_min(j):
    dl = 0
    while (dl + 1) * (dl + 6) < j + 1:
        dl += 1
    return dl


def dlow(K, kmax_thm):
    """lower bounds d_0..d_K; Theorem 3 step j -> j+4 used only if j+4 <= kmax_thm."""
    d = [0] * (K + 1)
    for k in range(2, K + 1):
        v = d[k - 2] + 1 if k >= 3 else 0   # Lemma 1 needs j >= 1: d_3 >= d_1+1, d_2 >= 0
        if k >= 4 and k <= kmax_thm:
            v = max(v, d[k - 4] + delta_min(k - 4))
        d[k] = max(d[k], v)
    return d


def bound(p):
    q = p // 2
    kmax = (p - 1) // 2          # 2k <= p-1
    d = dlow(q, kmax)
    if p % 2:
        n = q + 1 + d[q] + d[q]
    else:
        # columns at l = q-1 (2l <= p-1), rows at k = q (no uniqueness needed for dh_q; Theorem 3 steps only up to kmax)
        n = q + d[q - 1] + d[q]
    return max(n, p - 1)


if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    first = None
    for p in range(3, pmax + 1):
        b = bound(p)
        if b > p - 1 and first is None:
            first = p
        if p in (10, 20, 40, 57, 58, 60, 80, 100, 150, 200, 300, 400, 1000, 2000, 5000) or p == pmax:
            print(p, b, ' p-1 =', p - 1, ' ratio to p^1.5 = %.4f' % (b / p ** 1.5))
    print('first order where Theorem 3 beats p-1:', first)
    for p in (10000, 100000):
        print(p, bound(p), '%.4f' % (bound(p) / p ** 1.5))
