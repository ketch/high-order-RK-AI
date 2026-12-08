"""bounds12.py: stage bounds for orders 18 to 100 from the statements only. Imports nothing from the repository;
stored tables are read only for comparison.
longest(g,h): largest number of stages at which Z grows (superlinear/step_two, Lemmas 1 to 4, (a), (b), (c)) if d_(k+1)-d_k = g and
d_(k+2)-d_(k+1) = h; a pair of steps with min(k,p-k) > longest(g,h) is impossible. Breadth-first over sets of states."""
import sys
from functools import lru_cache
from pathlib import Path

@lru_cache(None)
def longest(g, h):
    # state: (X != 0, free left, b left, kappa, rows of V_k, rows of V_(k+1), some row of V_(k+1) is no b, new stages in the block)
    # value: number of new stages. Row numbers are kept only while X = 0 (they are then <= the value) and capped at 4.
    best = 0; todo = {(False, g, h, 0, 0, 0, False, 0): 0}; seen = {}
    def put(d, s, v):
        if d.get(s, -1) < v: d[s] = v
    while todo:
        new = {}
        for s, v in todo.items():
            if seen.get(s, -1) >= v: continue
            seen[s] = v; best = max(best, v); X, f, b, ka, r, u, nob, blk = s
            if f:                                                   # free stage: new or old
                put(new, (X, f-1, b, ka+1, min(r+1, 4) if not X else 0, u, nob, 0), v+1)
                put(new, (True, f-1, b, ka, 0, 0, False, 0), v)
            if f == g and not X: continue                           # (a)
            for isb in (True, False):
                if isb and b == 0 or not isb and b == h: continue   # (b): the first one is a b-stage
                b1 = b - isb
                if ka > 0: put(new, (True, f, b1, ka-1, 0, 0, False, 0), v)             # down
                if ka == 0: n = blk + 1; good = n <= 1              # Lemma 2, b-stages do not end the block
                else: n = 0 if isb else blk + 1; good = n <= (2*ka + 1 if X else 2*ka)  # Lemma 1
                if not good: continue
                if X: put(new, (True, f, b1, ka, 0, 0, False, n), v+1); continue
                r1, u1, nob1 = min(r+1, 4), min(u+1, 4), nob or not isb
                if h - b1 == 1 and u1 > 2: continue                 # Lemma 3
                if g - f == 1 and r1 >= 4 and nob1 and u1 <= 3: continue   # Lemma 4: the first three rows after the free one are b
                put(new, (False, f, b1, ka, r1, u1, nob1, n), v+1)
        todo = new
    return best

def least(p, start, K, t22, d10, d9=14, G=12, g23=13):
    """least d_K with d_5 = start; t22: no growth 2, 2 for k >= t22; d10: lower bound for d_10"""
    if K == 5: return start
    S = {g: {start + g} for g in range(2, G)}                       # degree 6, by the last growth
    for k in range(5, K-1):
        T = {}
        for g, D in S.items():
            for h in range(2, G):
                if g == h == 2 and k >= t22 or (g, h) == (2, 3) and k >= g23: continue
                if k + 1 > (g+h)**2 + 3*(g+h) + 1: continue         # superlinear/PROOF.md, Theorem 1
                if g + h <= 10 and min(k, p-k) > longest(g, h): continue
                fl = {9: d9, 10: d10}.get(k+2, 0)
                T.setdefault(h, set()).update(d + h for d in D if d + h >= fl)
        m = min(min(D) for D in T.values() if D); S = {h: {d for d in D if d <= m + 30} for h, D in T.items()}
    return min(min(D) for D in S.values() if D)

def stages(p, t22, d10):
    q = p//2; L = lambda s, K: least(p, s, K, t22, d10 if p >= 20 else 0)
    return q + 1 + L(5, q) + (L(5, q-1) if p % 2 == 0 else min(1 + L(5, q), L(7, q)))

if __name__ == '__main__':
    root = Path(__file__).resolve().parents[3]
    print('longest(2,2..5), (3,2):', [longest(2, h) for h in range(2, 6)], longest(3, 2), ' step_two: 13, 18, 23, 28, 25')
    R = range(18, 101); T = {n: {p: stages(p, *a) for p in R} for n, a in {'before': (9, 0), 'Theorem 2 only': (8, 0), 'd_10 >= 17 only': (9, 17), 'both': (8, 17)}.items()}
    log = (root/'realization/growth12/logs/count12.log').read_text().split('now: ')[1].split('\n')[0]
    st = {int(a.split(':')[0]): tuple(map(int, a.split(':')[1].split())) for a in log.split(',')}
    print('orders where the table of the notes (before, now) differs:', [p for p in R if st[p] != (T['before'][p], T['both'][p])])
    for n in ('Theorem 2 only', 'd_10 >= 17 only', 'both'): print(n, '- changed orders:', {p: (T['before'][p], T[n][p]) for p in R if T[n][p] != T['before'][p]})
    print('least d_k, k = 9..24 (p = 48): before', [least(48, 5, k, 9, 0) for k in range(9, 25)], ' Theorem 2 only', [least(48, 5, k, 8, 0) for k in range(9, 25)], ' both', [least(48, 5, k, 8, 17) for k in range(9, 25)])
    print('order: before, Theorem 2 only, both'); print(', '.join('%d: %d %d %d' % (p, T['before'][p], T['Theorem 2 only'][p], T['both'][p]) for p in R))
