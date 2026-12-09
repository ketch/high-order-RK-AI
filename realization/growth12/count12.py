"""count12.py: stage bounds from d_9 >= 14, d_10 >= 17 (NOTES.md, Theorem 1), no growth 2,2 for k >= 8 (Theorem 2), no growth 2,3 for k >= 13 (growth11).
Conditions and the table N(g,h) from ../growth10/count10.py; own minimizations (forward sets of reachable dimensions; backward recursion), compared for every order.
Control: without the two new facts the bounds of ../growth11/ (figures/lower_bounds.txt) must be reproduced (now in ../growth11/lower_bounds_161.txt).
python3 count12.py write: also writes ../../figures/lower_bounds.txt"""
import sys
from functools import lru_cache
from pathlib import Path
sys.dont_write_bytecode = True; sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'growth10'))
import count10 as c
def ok(k, p, g, h, N, K22): return not (g == 2 and h == 3 and k >= 13) and c.ok(k, p, g, h, N, K22, c.INF)
def fwd(p, s, K, fl, K22):
    if K == 5: return s
    S = {(s + g, g) for g in range(2, 13) if s + g >= fl.get(6, 0)}
    for k in range(5, K - 1):
        best = {}
        for d, g in S:
            for h in range(2, 13):
                if d + h >= fl.get(k + 2, 0) and ok(k, p, g, h, c.N1, K22): best.setdefault(h, set()).add(d + h)
        S = {(d, h) for h, D in best.items() for d in sorted(D)[:40]}
    return min(d for d, g in S)
def bwd(p, s, K, fl, K22):
    if K == 5: return s
    @lru_cache(None)
    def cost(k, d, g):          # least d_K when d_k = d was reached with growth g
        if d < fl.get(k, 0): return c.INF
        if k == K: return d
        return min(cost(k + 1, d + h, h) if ok(k - 1, p, g, h, c.N2, K22) else c.INF for h in range(2, 9))
    return min(cost(6, s + g, g) for g in range(2, 9))
def bound(p, least, fl, K22):
    q = p//2; L = lambda s, k: least(p, s, k, fl, K22); a = q + 1 + L(5, q)
    return a + L(5, q - 1) if p % 2 == 0 else a + min(1 + L(5, q), L(7, q))
R = range(18, 101); stored = {int(l.split()[0]): int(l.split()[1]) for l in open(c.ROOT/'realization/growth11/lower_bounds_161.txt') if l[0] != '#'}
old = {p: bound(p, fwd, {9: 14}, 9) for p in R}; print('control, stored bounds reproduced:', all(old[p] == stored[p] for p in R))
fl = lambda p: {9: 14, 10: 17} if p >= 20 else {9: 14}
new = {p: bound(p, fwd, fl(p), 8) for p in R}; assert all(new[p] == bound(p, bwd, fl(p), 8) for p in range(18, 61)); print('second minimization agrees for orders 18 to 60')
print('least d_k, k = 9..24 (p = 48):', [fwd(48, 5, k, fl(48), 8) for k in range(9, 25)], 'before', [fwd(48, 5, k, {9: 14}, 9) for k in range(9, 25)])
print('only Theorem 2 (no growth 2,2 at k = 8):', 'changes' if any(bound(p, fwd, {9: 14}, 8) != old[p] for p in R) else 'no change of the bounds')
print('order: before, now:', ', '.join('%d: %d %d' % (p, old[p], new[p]) for p in R))
if sys.argv[1:] == ['write']:
    f = lambda p: 6*(p//2) - (18 if p % 2 == 0 else 15 if p//2 % 2 else 14); new[18] = 36; stored[17] = 33    # separate proofs: realization/one_more/order18_35, order17_32, FINDINGS 164, 166
    assert all(new[p] >= max(f(p), stored[p]) for p in R) and all(new[p] == f(p) for p in range(18, 34))
    (c.ROOT/'figures/lower_bounds.txt').write_text('''# Lower bounds on the number of stages of explicit methods of order p (FINDINGS 49, 50, 51, 151, 153, 160, 161, 163, 164, 166).
# Written by realization/growth12/count12.py; orders 12 to 17 from realization/growth9b.
# Order 16: 30 instead of 29, order 17: 33 instead of 32, order 18: 36 instead of 35, by separate proofs (FINDINGS 151, 166, 164).
# p stages
''' + ''.join(f'{p} {s}\n' for p, s in sorted((stored | new).items())))
