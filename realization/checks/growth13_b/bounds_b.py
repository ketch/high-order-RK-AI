"""bounds_b.py -- checker b's own stage bounds from N(g,h), orders 18 to 100.   Run: python3 -B bounds_b.py
Written from the rules listed in checks/growth12a/bounds12.py and growth12/count12.py (statements quoted there), without reading
growth13/bounds13.py:
  d_5 >= 5 (rows without an end column, odd p: 7); growth >= 2 in every step; d_9 >= 14; d_10 >= 17 if p >= 20;
  growths g at k and h at k+1 (k+2 <= K) need k <= N(g,h) and k+1 <= D^2+3D+1, D = g+h (superlinear/PROOF.md, Theorem 1);
  no (2,2) for k >= 8 (growth12, Theorem 2), no (2,3) for k >= 13 (growth11, Theorem 1).
  p = 2q: q+1 + d_q(columns) + d_(q-1)(rows); p = 2q+1: q+1 + d_q(columns) + min(1 + d_q(rows, start 5), d_q(rows, start 7)).
Exact minimization: all reachable (d_k, last growth) are kept up to degree 10 (the floors); after that the least d per last growth.
N(g,h) for g+h > GH is taken as infinite (allowed), which can only lower a bound."""
import sys
from count_b import make, ALL
INF = 10**9


def table(f, GH):
    T = {(g, h): f(g, h) for g in range(2, GH - 1) for h in range(2, GH - g + 1)}
    return lambda g, h: T.get((g, h), INF)


def least(p, start, K, N, GMAX=16):
    if K == 5: return start
    S = {(start + g, g) for g in range(2, GMAX + 1)}                      # degree 6
    for k in range(5, K - 1):                                             # pair (g at k, h at k+1), reaches degree k+2
        T = set()
        for d, g in S:
            for h in range(2, GMAX + 1):
                D = g + h
                if k > N(g, h) or k + 1 > D*D + 3*D + 1: continue
                if (g, h) == (2, 2) and k >= 8 or (g, h) == (2, 3) and k >= 13: continue
                e = d + h
                if k + 2 == 9 and e < 14: continue
                if k + 2 == 10 and p >= 20 and e < 17: continue
                T.add((e, h))
        if k + 2 >= 10:                                                   # no floors after degree 10: keep the least d per last growth
            m = {}
            for e, h in T: m[h] = min(m.get(h, INF), e)
            T = {(e, h) for h, e in m.items()}
        S = T
    return min(d for d, g in S)


def bound(p, N, GMAX=16):
    q = p // 2; L = lambda s, K: least(p, s, K, N, GMAX); a = q + 1 + L(5, q)
    return a + L(5, q - 1) if p % 2 == 0 else a + min(1 + L(5, q), L(7, q))


if __name__ == '__main__':
    R = range(18, 101)
    stored = {int(l.split()[0]): int(l.split()[1]) for l in open('../../../figures/lower_bounds.txt') if l.strip() and l[0] != '#'}
    Nold, Nnew = table(make(), 12), table(make(ALL), 12)
    old = {p: bound(p, Nold) for p in R}; old[18] = max(old[18], 36)   # order 18: 36 by a separate proof (stored table)
    print('control: stored table reproduced with the base N, orders 18..100:', all(old[p] == stored[p] for p in R),
          {p: (old[p], stored[p]) for p in R if old[p] != stored[p]})
    new = {p: bound(p, Nnew) for p in R}; new[18] = max(new[18], 36)
    print('orders where the six rules change the bound (old -> new):')
    print(' ', ', '.join('%d: %d->%d' % (p, old[p], new[p]) for p in R if new[p] != old[p]))
    print('first order that changes:', min(p for p in R if new[p] != old[p]))
    print('all orders, new:', ', '.join('%d: %d' % (p, new[p]) for p in R))
    # robustness: smaller table of N (g+h <= 11) and smaller/larger largest growth
    N11 = table(make(ALL), 11)
    print('same with N only for g+h <= 11:', all(bound(p, N11) == new[p] for p in range(19, 101)))
    print('same with growths <= 12 / <= 20:', all(bound(p, Nnew, 12) == new[p] for p in range(19, 101)), all(bound(p, Nnew, 20) == new[p] for p in range(19, 101)))
