"""count9.py: lower bounds on the number of stages of explicit methods of orders 12 to 100, with the new fact d_9 >= 14 (NOTES.md, Theorem 1).
The least dimensions d_k follow from the growth conditions of realization/superlinear/step_two/NOTES.md, with the numbers N(g,h) computed
(1) by realization/superlinear/step_two/count.py, (2) by the separate program realization/checks/step_two/count_own.py.
Without the new fact both must reproduce the old bounds; with it both must give the same table, which is written by `python3 count9.py write`
to figures/lower_bounds_100.txt (order 16: 30, FINDINGS 151)."""
import sys
from functools import lru_cache
from pathlib import Path
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
for d in ('realization/superlinear/step_two', 'realization/checks/step_two'): sys.path.insert(0, str(ROOT/d))
import count, count_own, bounds
N1 = lru_cache(None)(lambda g, h: 10**9 if g + h > 12 else count.N(g, h))
N2 = bounds.table(count_own.better)                                 # the sharpened lemma, which count.py also uses

def least1(p, start, K, d9):
    """least d_K: dynamic programming upwards; state: last growth -> least dimension"""
    if K == 5: return start
    cur = {g: start + g for g in range(2, 40)}                       # d_6
    for k in range(5, K - 1):                                        # pair (g_k, g_(k+1)), reaches d_(k+2)
        new = {}
        for g, d in cur.items():
            for h in range(2, 40):
                e = d + h
                if k + 2 == 9 and e < d9: continue
                if N1(g, h) >= min(k, p - k) and k + 1 <= (g + h)**2 + 3*(g + h) + 1: new[h] = min(new.get(h, 10**9), e)
        cur = new
    return min(cur.values())

def least2(p, start, K, d9):
    """the same by recursion downwards from K over (degree, dimension): is dimension D at degree K reachable?"""
    @lru_cache(None)
    def reach(k, D, h):                                              # can d_k = D with the growth h = d_k - d_(k-1)?
        if k == 9 and D < d9: return False
        if k == 6: return D == start + h
        j = k - 2                                                    # pair (g_j, g_(j+1)) = (g, h)
        return any(min(j, p - j) <= N2(g, h) and j + 1 <= (g + h)**2 + 3*(g + h) + 1 and reach(k - 1, D - h, g) for g in range(2, 13))
    if K == 5: return start
    D = start + 2*(K - 5)
    while not any(reach(K, D, h) for h in range(2, 13)): D += 1
    return D

def bound(p, least, d9, nocol):
    """nocol: least dim hat-F_5 for rows without an end column (6 in the old count; 7 by NOTES.md, Section 6)"""
    q = p//2; c = q + 1 + least(p, 5, q, d9)
    return c + least(p, 5, q - 1, d9) if p % 2 == 0 else c + min(1 + least(p, 5, q, d9), least(p, nocol, q, d9))

old = [bound(p, least1, 0, 6) for p in range(12, 101)]
assert old == [bound(p, least2, 0, 6) for p in range(12, 101)] == [bounds.bound(p, N2)[0] for p in range(12, 101)]
new = {p: bound(p, least1, 14 if p >= 18 else 0, 7 if p >= 18 else 6) for p in range(12, 101)}
assert new == {p: bound(p, least2, 14 if p >= 18 else 0, 7 if p >= 18 else 6) for p in range(12, 101)}
assert all(new[p] == 5*(p//2) - (9 if p % 2 == 0 else 6) for p in range(19, 32)) and new[18] == 35
for p, o in zip(range(12, 101), old): print(p, o, new[p])
if sys.argv[1:] == ['write']:
    new[16] = max(new[16], 30)
    (ROOT/'figures/lower_bounds_100.txt').write_text('''# Lower bounds on the number of stages of explicit methods of order p (FINDINGS 49, 50, 51, 151, 153).
# Written by realization/growth9b/count9.py, which compares two programs for every p.
# Order 16: 30 instead of 29 by a separate proof (FINDINGS 151).
# p stages
''' + ''.join(f'{p} {s}\n' for p, s in new.items()))
