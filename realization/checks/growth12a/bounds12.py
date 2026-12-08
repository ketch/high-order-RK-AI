"""Own recomputation of the stage bounds, orders 18 to 100. Imports nothing from the repository; reads figures/lower_bounds.txt and a log only to compare.
Rules (statements quoted): d_5 >= 5 (7 for the rows without an end column); growth >= 2; d_9 >= 14; min(k,p-k) <= N(g,h) and k+1 <= D^2+3D+1, D = g+h, for
growths g, h at k, k+1; no (2,2) for k >= K22; no (2,3) for k >= 13; d_10 >= T10 (p >= 20).
Method: the set of ALL reachable pairs (d_k, last growth) is propagated (no pruning except d_k <= DMAX), so floors at k = 9, 10 are treated exactly.
N(g,h) by a longest path over the events of [S2] (memo on a tuple), written again from the list of rules in superlinear/step_two, Sections 1 to 4."""
import sys
from functools import lru_cache
sys.setrecursionlimit(10**6)
@lru_cache(None)
def N(g, h):
    if g + h > 10: return 10**9
    # state: alphas left, betas left, kappa, zero = some row acts as 0, first = (alphas seen, capped 2), bs = betas seen (capped 2), W = rows of R_(k+1) while not zero, run = new stages in the block
    @lru_cache(None)
    def go(al, be, ka, zero, seen, bs, W, run):
        best = 0
        if al:
            s2 = min(seen + 1, 2)
            best = max(best, 1 + go(al - 1, be, ka + 1, zero, s2, bs, W, 0), go(al - 1, be, ka, True, s2, bs, 0, 0))
        if not seen: return best
        for beta in (True, False):
            if beta and not be or not beta and not bs: continue
            b2 = be - beta; bs2 = min(bs + beta, 2); W2 = 0 if zero else min(W + 1, 4)
            cap = 1 if ka == 0 else (2*ka + (1 if zero else 0))
            if ka and beta: allowed, run2 = True, 0                     # a beta separates exact blocks
            else: allowed, run2 = run < cap, run + 1
            if not zero and ((bs2 == 1 and W2 > 2) or (seen == 1 and W2 > 2)): allowed = False
            if allowed: best = max(best, 1 + go(al, b2, ka, zero, seen, bs2, W2, run2))
            if ka: best = max(best, go(al, b2, ka - 1, True, seen, bs2, 0, 0))
            if beta and zero: best = max(best, go(al, b2, ka, True, seen, bs2, 0, run if ka == 0 else 0))
        return best
    return go(g, h, 0, False, 0, 0, 0, 0)
def ok(k, p, g, h, K22): 
    D = g + h
    return not (g == 2 and (h == 2 and k >= K22 or h == 3 and k >= 13)) and min(k, p - k) <= N(g, h) and k + 1 <= D*D + 3*D + 1
def least(p, start, K, K22, T10, slack=14):
    """least d_K; S[g] = set of reachable d_k with last growth g; keeps every d_k within `slack` of the least one"""
    S = {g: {start + g} for g in range(2, 15)}
    if K == 5: return start
    for k in range(7, K + 1):
        new = {}
        for h in range(2, 15):
            D = set().union(*[{d + h for d in S[g]} for g in S if ok(k - 2, p, g, h, K22)])
            if k == 9: D = {d for d in D if d >= 14}
            if k == 10: D = {d for d in D if d >= T10}
            if D: new[h] = D
        m = min(min(D) for D in new.values())
        S = {h: {d for d in D if d <= m + slack} for h, D in new.items()}; S = {h: D for h, D in S.items() if D}
    return min(min(D) for D in S.values())
def bound(p, K22, T10, starts=(5, 7)):
    q = p//2; T = T10 if p >= 20 else 0; L = lambda s, K: least(p, s, K, K22, T); c = q + 1 + L(5, q)
    return c + L(5, q - 1) if p % 2 == 0 else c + min(1 + L(starts[0], q), L(starts[1], q))
if __name__ == '__main__':
    R = range(18, 101)
    print('N(2,2..5), N(3,2) =', [N(2, h) for h in (2, 3, 4, 5)], N(3, 2))
    old = {p: bound(p, 9, 0) for p in R}; t2 = {p: bound(p, 8, 0) for p in R}; new = {p: bound(p, 8, 17) for p in R}; t1 = {p: bound(p, 9, 17) for p in R}
    print('orders where Theorem 2 alone changes the bound:', [p for p in R if old[p] != t2[p]])
    print('changes with both:', {p: (old[p], new[p]) for p in R if old[p] != new[p]})
    print('d_10 >= 17 used without the exclusion of growth 2,2 at k = 8:', {p: t1[p] for p in R if t1[p] != new[p]}, '(orders that differ from the line above)')
    print('least d_k, k = 5..16, p = 40: before', [least(40, 5, k, 9, 0) for k in range(5, 17)], ' Theorem 2 alone', [least(40, 5, k, 8, 0) for k in range(5, 17)], ' both', [least(40, 5, k, 8, 17) for k in range(5, 17)])
    if len(sys.argv) > 1:
        st = {int(l.split()[0]): int(l.split()[1]) for l in open(sys.argv[1]) if l.strip() and l[0] != '#'}; print('equal to the published table without the new facts:', all(st[p] == old[p] for p in R if p in st), sum(p in st for p in R), 'orders')
    if len(sys.argv) > 2:
        import re
        line = [l for l in open(sys.argv[2]) if l.startswith('order:')][0]; th = {int(a): (int(b), int(c)) for a, b, c in re.findall(r'(\d+): (\d+) (\d+)', line)}
        print('equal to count12.log:', all(th[p] == (old[p], new[p]) for p in R), len(th), 'orders')
    print('order: bound', ', '.join(f'{p}: {new[p]}' for p in R))
