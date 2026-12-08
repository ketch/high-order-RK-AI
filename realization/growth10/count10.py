"""count10.py: lower bounds on the number of stages that follow from d_9 >= 14, from the conditions of ../superlinear/step_two, and from
new conditions on the growth g_k = d_(k+1)-d_k:   (K22) not g_k = g_(k+1) = 2 for k >= K22;   (K2) not g_k = 2 for k >= K2 (only used if given).
Copy of the counting in ../growth9b/count9.py, with the two minimizations kept; without new conditions it must reproduce ../../figures/lower_bounds_100.txt.
python3 count10.py K22 [K2];  python3 count10.py write: writes ../../figures/lower_bounds.txt (K22 = 9; order 16: 30, FINDINGS 151)"""
import sys
from functools import lru_cache
from pathlib import Path
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
for d in ('realization/superlinear/step_two', 'realization/checks/step_two'): sys.path.insert(0, str(ROOT/d))
import count, count_own, bounds
N1 = lru_cache(None)(lambda g, h: 10**9 if g + h > 12 else count.N(g, h))
N2 = bounds.table(count_own.better)
INF = 10**9
def ok(k, p, g, h, N, K22, K2):
    if g == 2 and (k >= K2 or (h == 2 and k >= K22)): return False
    if h == 2 and k + 1 >= K2: return False
    return min(k, p - k) <= N(g, h) and k + 1 <= (g + h)**2 + 3*(g + h) + 1
def least1(p, start, K, d9, K22, K2):
    if K == 5: return start
    cur = {g: start + g for g in range(2, 40)}
    for k in range(5, K - 1):
        new = {}
        for g, d in cur.items():
            for h in range(2, 40):
                e = d + h
                if k + 2 == 9 and e < d9: continue
                if ok(k, p, g, h, N1, K22, K2): new[h] = min(new.get(h, INF), e)
        cur = new
    return min(cur.values())
def least2(p, start, K, d9, K22, K2):
    @lru_cache(None)
    def reach(k, D, h):
        if k == 9 and D < d9: return False
        if k == 6: return D == start + h
        return any(ok(k - 2, p, g, h, N2, K22, K2) and reach(k - 1, D - h, g) for g in range(2, 13))
    if K == 5: return start
    D = start + 2*(K - 5)
    while not any(reach(K, D, h) for h in range(2, 13)): D += 1
    return D
def bound(p, least, *cond):
    d9, nocol = (14, 7) if p >= 18 else (0, 6); q = p//2; L = lambda s, k: least(p, s, k, d9, *cond); c = q + 1 + L(5, q)
    return c + L(5, q - 1) if p % 2 == 0 else c + min(1 + L(5, q), L(nocol, q))
if __name__ == '__main__':
    write = sys.argv[1] == 'write'; K22 = 9 if write else int(sys.argv[1]); K2 = int(sys.argv[2]) if len(sys.argv) > 2 else INF
    stored = {int(l.split()[0]): int(l.split()[1]) for l in open(ROOT/'figures/lower_bounds_100.txt') if l[0] != '#'}
    old = {p: bound(p, least1, INF, INF) for p in range(17, 101)}
    assert old == {p: bound(p, least2, INF, INF) for p in range(17, 101)}; print('control, old bounds reproduced:', all(old[p] == stored[p] for p in old))
    new = {p: bound(p, least1, K22, K2) for p in range(17, 101)}; assert new == {p: bound(p, least2, K22, K2) for p in range(17, 101)}
    print('K22 =', K22, ' K2 =', K2 if K2 < INF else 'not used'); print('least d_k, k = 9..24 (p = 48):', [least1(48, 5, k, 14, K22, K2) for k in range(9, 25)], ' old:', [least1(48, 5, k, 14, INF, INF) for k in range(9, 25)])
    print('order old new:', ', '.join('%d: %d %d' % (p, old[p], new[p]) for p in list(range(18, 41)) + [50, 60, 80, 100]))
    if write:
        assert old == {p: stored[p] for p in old}
        table = stored | new; f = lambda p: 6*(p//2) - (19 if p % 2 == 0 else 15 if p//2 % 2 else 16)
        assert all(table[p] >= f(p) for p in range(18, 101)) and all(table[p] == f(p) for p in range(18, 41))
        (ROOT/'figures/lower_bounds.txt').write_text('''# Lower bounds on the number of stages of explicit methods of order p (FINDINGS 49, 50, 51, 151, 153, 160).
# Written by realization/growth10/count10.py, which compares two programs for every p >= 17.
# Order 16: 30 instead of 29 by a separate proof (FINDINGS 151).
# p stages
''' + ''.join(f'{p} {s}\n' for p, s in sorted(table.items())))
