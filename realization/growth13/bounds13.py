"""bounds13.py: lower stage bounds from the table N13(g,h) of count13.py (all checked rules, flags ALL; optional extra rules) together with
everything used by ../growth12/count12.py (d_9 >= 14, d_10 >= 17 for p >= 20, no growth 2,2 for k >= 8, no growth 2,3 for k >= 13,
N(g,h) of [S2] and its check, Theorem 1 of ../superlinear/PROOF.md).  Writes nothing; compares with ../../figures/lower_bounds.txt.
Two minimizations (forward sets as in count12.py, and an exact backward recursion) must agree.
python3 bounds13.py [extra]   extra: 'm24' adds the rule rows(2,4) <= 15 of NOTES.md (only if proved there)"""
import sys
from functools import lru_cache
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent/'growth10'))
import count10 as c
from count13 import make, ALL
INF = 10**9
def table(extra=()):
    kw = {}
    if 'm24' in extra: kw['rows'] = {(2, 4): 15}
    f = make(ALL, **kw)
    T = {(g, h): f(g, h) for g in range(2, 11) for h in range(2, 11) if g + h <= 12}
    return lambda g, h: min(T.get((g, h), INF), c.N1(g, h), c.N2(g, h))
def mk_ok(N):
    def ok(k, p, g, h):
        if g == 2 and h == 3 and k >= 13: return False
        return c.ok(k, p, g, h, N, 8, INF)
    return ok
def fwd(p, s, K, fl, ok):
    if K == 5: return s
    S = {(s + g, g) for g in range(2, 13) if s + g >= fl.get(6, 0)}
    for k in range(5, K - 1):
        best = {}
        for d, g in S:
            for h in range(2, 13):
                if d + h >= fl.get(k + 2, 0) and ok(k, p, g, h): best.setdefault(h, set()).add(d + h)
        S = {(d, h) for h, D in best.items() for d in sorted(D)[:40]}
    return min(d for d, g in S)
def bwd(p, s, K, fl, ok):
    if K == 5: return s
    @lru_cache(None)
    def cost(k, d, g):
        if d < fl.get(k, 0): return INF
        if k == K: return d
        return min(cost(k + 1, d + h, h) if ok(k - 1, p, g, h) else INF for h in range(2, 13))
    return min(cost(6, s + g, g) for g in range(2, 13))
def bound(p, least, fl, ok):
    q = p//2; L = lambda s, k: least(p, s, k, fl, ok); a = q + 1 + L(5, q)
    return a + L(5, q - 1) if p % 2 == 0 else a + min(1 + L(5, q), L(7, q))
if __name__ == '__main__':
    extra = sys.argv[1:]
    R = range(18, 101); fl = lambda p: {9: 14, 10: 17} if p >= 20 else {9: 14}
    stored = {int(l.split()[0]): int(l.split()[1]) for l in open(c.ROOT/'figures/lower_bounds.txt') if l[0] != '#'}
    old_ok = mk_ok(lambda g, h: min(c.N1(g, h), c.N2(g, h)))
    old = {p: max(bound(p, fwd, fl(p), old_ok), stored[p] if p <= 18 else 0) for p in R}
    print('control (count12 conditions, own code): stored table reproduced at all orders 18..100:', all(old[p] == stored[p] for p in R),
          [p for p in R if old[p] != stored[p]])
    N = table(extra); ok = mk_ok(N)
    print('N13 used:', {gh: N(*gh) for gh in [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]})
    new = {p: max(bound(p, fwd, fl(p), ok), stored[p]) for p in R}
    chk = {p: max(bound(p, bwd, fl(p), ok), stored[p]) for p in R}
    print('second minimization agrees:', new == chk, [p for p in R if new[p] != chk[p]])
    print('orders with a better bound (p: old -> new):', ', '.join('%d: %d -> %d' % (p, stored[p], new[p]) for p in R if new[p] != stored[p]) or 'none')
    print('least d_k, k = 9..30 (p = 64):', [fwd(64, 5, k, fl(64), ok) for k in range(9, 31)])
    print('                 before        :', [fwd(64, 5, k, fl(64), old_ok) for k in range(9, 31)])
