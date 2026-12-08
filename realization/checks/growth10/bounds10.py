"""bounds10.py: own count of the lower bounds that follow from Theorem 1. Nothing is imported from the repository; the old table is read only for comparison.
N(g,h): largest number of new stages for growths g, h (statements of superlinear/step_two/NOTES.md, Lemmas 1 to 4, (a) to (c)), by a longest path over events.
Least dimension at degree K: shortest path over (degree, last growth) with g >= 2 from degree 5 on, N(g,h) >= min(k,p-k), k+1 <= (g+h)^2+3(g+h)+1,
d_9 >= 14 (p >= 18), and NEW: not (2,2) at (k,k+1) for k >= K22.
Use at order p: p = 2q: columns up to degree q, rows up to q-1, n >= q+1+d_q+dh_(q-1).  p = 2q+1: n >= q+1+d_q+dh_q (+1 with an end column); without an end
column the rows start at dh_5 >= 7 (p >= 18) [Q, growth9b].  Every pair (k,k+2) used has k+2 <= q, so 2(k+1) <= 2q-2 <= p-2 and Theorem 1 applies at both ends."""
import heapq
from functools import lru_cache
from pathlib import Path
G = 12
@lru_cache(None)
def N(g, h):
    @lru_cache(None)
    def go(zero, fr, bs, ka, r, v, blk, one):
        """zero: X != 0 already; fr, bs: free and b-stages left; ka = kappa; r = dim V_k(s), v = dim V_(k+1)(s) while X = 0 (capped at 4, 3);
        blk: new stages in the present exact block; one: new stage since kappa = 0"""
        best = 0; used_f, used_b = g - fr, h - bs
        if fr:
            if not zero: best = max(best, 1 + go(False, fr - 1, bs, ka + 1, min(r + 1, 4), v, 0, False))
            else: best = max(best, 1 + go(True, fr - 1, bs, ka + 1, 0, 0, 0, False))
            best = max(best, go(True, fr - 1, bs, ka, 0, 0, 0, False))
        for b in (True, False):                                           # b-stage, or a stage of order >= k+2
            if b and not bs: continue
            nb = bs - b
            if not b and used_b == 0: continue                            # (b), also if X != 0
            if not zero:
                if used_f == 0: continue                                  # (a)
                R, W = min(r + 1, 4), min(v + 1, 3)
                if (h - nb == 1 and W > 2) or (used_f == 1 and R > 3): pass    # Lemmas 3, 4: X(s) = 0 is impossible
                elif b: best = max(best, 1 + go(False, fr, nb, ka, R, W, 0, False))
                elif blk < 2*ka: best = max(best, 1 + go(False, fr, nb, ka, R, W, blk + 1, False))
                if ka: best = max(best, go(True, fr, nb, ka - 1, 0, 0, 0, False))
            else:
                if ka == 0:
                    if not one and (b or blk < 1): best = max(best, 1 + go(True, fr, nb, 0, 0, 0, 0 if b else blk + 1, True))
                elif b: best = max(best, 1 + go(True, fr, nb, ka, 0, 0, 0, False))
                elif blk < 2*ka + 1: best = max(best, 1 + go(True, fr, nb, ka, 0, 0, blk + 1, False))
                if ka: best = max(best, go(True, fr, nb, ka - 1, 0, 0, 0, False))
        return best
    return go(False, g, h, 0, 0, 0, 0, False)
def least(p, start, K, d9, K22):
    if K == 5: return start
    heap = [(start + g, 6, g) for g in range(2, G + 1)]; heapq.heapify(heap); done = set()
    while heap:
        d, k, g = heapq.heappop(heap)                                     # d = d_k, g = d_k - d_(k-1)
        if (k, g) in done: continue
        if k == 9 and d < d9:                                             # not admissible; a larger d with the same g may be
            continue
        done.add((k, g))
        if k == K: return d
        for h in range(2, G + 1):
            j = k - 1
            if g == h == 2 and j >= K22: continue
            if j + 1 > (g + h)**2 + 3*(g + h) + 1: continue
            if g + h <= G and N(g, h) < min(j, p - j): continue
            heapq.heappush(heap, (d + h, k + 1, h))
def bound(p, K22):
    d9, nocol = (14, 7) if p >= 18 else (0, 6); q = p//2; c = q + 1 + least(p, 5, q, d9, K22)
    return c + least(p, 5, q - 1, d9, K22) if p % 2 == 0 else c + min(1 + least(p, 5, q, d9, K22), least(p, nocol, q, d9, K22))
if __name__ == '__main__':
    print('N(2,2..5), N(3,2) =', [N(2, h) for h in (2, 3, 4, 5)], N(3, 2), '(expected 13 18 23 28, 25)')
    f = {int(l.split()[0]): int(l.split()[1]) for l in open(Path(__file__).resolve().parents[3]/'figures/lower_bounds_100.txt') if l[0] != '#'}
    T = {K: {p: bound(p, K) for p in range(17, 101)} for K in (10**9, 10, 9)}
    print('orders where the count without Theorem 1 differs from figures/lower_bounds_100.txt:', [(p, T[10**9][p], f[p]) for p in range(17, 101) if T[10**9][p] != f[p]])
    print('least d_k, k = 9..24, p = 48:', [least(48, 5, k, 14, 9) for k in range(9, 25)])
    print('order: without Theorem 1, only k >= 10, k >= 9')
    for p in range(17, 101): print(p, T[10**9][p], T[10][p], T[9][p])
