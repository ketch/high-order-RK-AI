"""Largest number N(g,h) of functionals allowed by Lemmas 1-4 of NOTES.md when d_{k+1}-d_k = g and d_{k+2}-d_{k+1} = h, and the stage bounds.
Run: python3 count.py      (exact integer recursion over all orders of events)"""
from functools import lru_cache
import sys
sys.setrecursionlimit(100000)
@lru_cache(None)
def best(X, kap, fl, bl, used, v, pre, blk):
    """maximal number of further new stages.  X: are there rows with all moments zero; kap = kappa; fl, bl: free and b-stages left;
    used: b-stages so far (capped at 2); v: dim V_{k+1} so far (matters only while X=0, used<=1); pre: the list of the first stages while X=0,kap=1; blk: new stages in the present exact block"""
    r = 0
    nx = lambda c: (pre + c if pre is not None and len(pre) < 4 else pre)
    if fl:
        r = max(r, 1 + best(X, kap + 1, fl - 1, bl, used, v, 'r' if (not X and kap == 0) else None, 0))      # free, new
        r = max(r, best(1, kap, fl - 1, bl, used, 0, None, 0))                                              # free, old: X != 0
    inI = not X and kap == 1 and pre is not None
    if bl and (X or kap > 0):                                                                               # b-stage, new
        if kap == 0:
            if blk < 1: r = max(r, 1 + best(X, 0, fl, bl - 1, min(used + 1, 2), 0, None, 1))
        elif not (inI and pre == 'rbn'): r = max(r, 1 + best(X, kap, fl, bl - 1, min(used + 1, 2), v + 1, nx('b'), 0))
    if used and (X or kap > 0):                                                                             # stage with rows in V_{k+2}, new
        ok = blk < (1 if kap == 0 else 2*kap + 1 if X else 2*kap)
        if not X and used == 1 and v >= 2: ok = False
        if inI and pre in ('rbn', 'rbb'): ok = False
        if ok: r = max(r, 1 + best(X, kap, fl, bl, used, v + 1 if not X and used == 1 else 0, nx('n'), blk + 1))
    if kap > 0:                                                                                             # down
        if used: r = max(r, best(1, kap - 1, fl, bl, used, 0, None, 0))
        if bl: r = max(r, best(1, kap - 1, fl, bl - 1, min(used + 1, 2), 0, None, 0))
    return r
N = lambda g, h: best(0, 0, g, h, 0, 0, None, 0)
if __name__ == '__main__':
    for g in range(1, 6): print('g =', g, ' N(g,h), h = 1..7:', [N(g, h) for h in range(1, 8)])
    for s in range(2, 11): print('delta =', s, ' max N =', max(N(g, s - g) for g in range(1, s)), '; superlinear/PROOF.md gives j <=', s*s + 3*s)
    def dims(p, start, q):
        """least possible d_5..d_q: growth >= 2, and the pair (g_k, g_{k+1}) must satisfy N >= min(k, p-k); also Theorem 1 of ../PROOF.md"""
        st = {g: start for g in range(2, 40)}; out = {5: start}; cur = {g: start + g for g in range(2, 40)}; out[6] = start + 2   # cur[g_k] = d_{k+1}
        for k in range(5, q - 1):
            M = min(k, p - k); new = {}
            for g, d in cur.items():
                for h in range(2, 40):
                    big = g + h > 12
                    if (big or N(g, h) >= M) and (2*(k + 2) > p - 1 or k + 1 <= (g + h)**2 + 3*(g + h) + 1): new[h] = min(new.get(h, 10**9), d + h)
            cur = new; out[k + 2] = min(cur.values())
        return out
    print('  p  old new')
    for p in list(range(12, 41)) + [50, 60, 62, 80, 100]:
        q = p//2; d = dims(p, 5, q)
        if p % 2 == 0: old, new = 5*q - 11, q + 1 + d[q] + d[q - 1]
        else: old, new = 5*q - 8, min(q + 1 + d[q] + 1 + d[q], q + 1 + d[q] + dims(p, 6, q)[q])
        print(f'{p:4d} {old:4d} {new:4d}', '  *' if new > old else '')
