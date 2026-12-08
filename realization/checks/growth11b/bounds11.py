"""Own count of the stage bounds, orders 18 to 100.  Imports nothing from the repository; stored tables are read only to compare.
pairs(g,h): an upper bound for min(k,p-k) if d_(k+1)-d_k = g, d_(k+2)-d_(k+1) = h, from the statements of superlinear/step_two
(Lemmas 1-4, (a)-(c)): longest path over the events  F new free, O old free, B/R new (b-stage / later order), DB/DR down.
literal=True: Lemma 4 of step_two exactly as stated (four rows with one free stage only if the three others are b-stages);
literal=False: at most three rows with one free stage (Lemma 1 of growth11).
Then all reachable (dimension, last growth) are kept as sets, degree by degree."""
import sys
from functools import lru_cache
from pathlib import Path
sys.setrecursionlimit(100000)
GMAX = 11
@lru_cache(None)
def pairs(g, h, literal):
    @lru_cache(None)
    def f(X, fl, bl, ka, rows, up, allb, blk, z):
        # X: some row acts as 0; fl, bl: free, b-stages left; rows, up: dim V_k(s), dim V_(k+1)(s) while X = 0 (capped at 6)
        # allb: all rows of V_(k+1) so far are b; blk: new stages in the present exact block; z: new stages since ka = 0 (no free, down)
        r = 0; nf = g - fl; nb = h - bl; cap = lambda n: min(n, 6)
        if fl:
            r = max(r, 1 + f(X, fl-1, bl, ka+1, cap(rows+1), up, allb, 0, 0), f(True, fl-1, bl, ka, 0, 0, False, 0, 0))
        for isb in (0, 1):
            if isb and not bl: continue
            if not isb and nb == 0: continue                         # the first stage of V_(k+1) is a b-stage
            if not X and nf == 0: continue                           # nothing before the first free stage
            b2 = bl - isb
            # down
            if ka: r = max(r, f(True, fl, b2, ka-1, 0, 0, False, 0, 0))
            # new
            nblk = 0 if isb else blk + 1
            if X:
                if ka == 0 and z >= 1: continue
                if nblk > 2*ka + 1: continue
                r = max(r, 1 + f(True, fl, b2, ka, 0, 0, False, nblk, z+1 if ka == 0 else 0))
            else:
                if nblk > 2*ka: continue
                R, U, ab = cap(rows+1), cap(up+1), allb and bool(isb)
                if h - b2 == 1 and U > 2: continue
                if nf == 1 and R > 3 and not (literal and (ab or rows > 3)): continue
                r = max(r, 1 + f(False, fl, b2, ka, R, U, ab, nblk, 0))
        return r
    return f(False, g, h, 0, 0, 0, True, 0, 0)
def least(p, start, K, rule, literal, d9=14):
    if K == 5: return start
    S = {(start + g, g) for g in range(2, GMAX+1)}                   # degree 6: (d_6, d_6-d_5)
    for k in range(5, K-1):                                          # k, k+1 -> k+2
        T = set()
        for d, g in S:
            for h in range(2, GMAX+1):
                if rule(k, g, h): continue
                if k + 1 > (g+h)**2 + 3*(g+h) + 1: continue          # superlinear, Theorem 1
                if g + h <= 10 and min(k, p-k) > pairs(g, h, literal): continue
                if k + 2 == 9 and d + h < d9: continue
                T.add((d+h, h))
        m = min(d for d, _ in T); S = {(d, g) for d, g in T if d <= m + 40}
    return min(d for d, _ in S)
def stages(p, rule, literal):
    q = p//2; L = lambda s, K: least(p, s, K, rule, literal)
    return q + 1 + L(5, q) + (L(5, q-1) if p % 2 == 0 else min(1 + L(5, q), L(7, q)))
none = lambda k, g, h: False
g10 = lambda k, g, h: g == h == 2 and k >= 9
g11 = lambda k, g, h: g10(k, g, h) or (g == 2 and h == 3 and k >= 13)
g11_14 = lambda k, g, h: g10(k, g, h) or (g == 2 and h == 3 and k >= 14)
if __name__ == '__main__':
    root = Path(__file__).resolve().parents[3]
    for lit in (True, False): print('literal' if lit else 'with Lemma 1', 'N(2,2..5), N(3,2):', [pairs(2, h, lit) for h in range(2, 6)], pairs(3, 2, lit))
    T = {n: {p: stages(p, r, True) for p in range(18, 101)} for n, r in (('none', none), ('g10', g10), ('g11', g11), ('g11 only k >= 14', g11_14))}
    print('same with Lemma 1 in N(g,h):', all(T['g11'][p] == stages(p, g11, False) for p in range(18, 101)))
    rd = lambda n: {int(l.split()[0]): int(l.split()[1]) for l in open(root/'figures'/n) if l.strip() and l[0] != '#'}
    print('growth10 or earlier: differences from lower_bounds_100.txt:', [p for p in T['none'] if T['none'][p] != rd('lower_bounds_100.txt')[p]])
    log = (root/'realization/growth11/logs/count11.log').read_text().split('now: ')[1]
    st = {int(a.split(':')[0]): tuple(map(int, a.split(':')[1].split())) for a in log.split(',')}
    print('differences from growth11/logs/count11.log:', [p for p in range(18, 101) if st[p] != (T['g10'][p], T['g11'][p])], len(st), 'orders compared')
    print('least d_k, k = 9..24, p = 48:', [least(48, 5, k, g11, True) for k in range(9, 25)])
    print('order: growth10, growth11, growth 2,3 excluded only for k >= 14')
    for p in range(18, 101): print(p, T['g10'][p], T['g11'][p], T['g11 only k >= 14'][p])
