"""count11.py K23: stage bounds from growth10 (no 2,2 from k = 9 on) and from Theorem 1 (no growth 2,3 for k >= K23). Uses ../growth10/count10.py, both minimizations.
python3 count11.py 13;  python3 count11.py 13 write: also writes lower_bounds_161.txt (the table of FINDINGS 161; the current one is written by ../growth12/count12.py; orders 12 to 17 from lower_bounds_100.txt)"""
import sys
from pathlib import Path
sys.dont_write_bytecode = True; sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'growth10'))
import count10 as c
K23 = int(sys.argv[1]); old = c.ok; INF = c.INF
before = {p: c.bound(p, c.least1, 9, INF) for p in range(18, 101)}
def ok(k, p, g, h, N, a, b): return not (g == 2 and h == 3 and k >= K23) and old(k, p, g, h, N, a, b)
c.ok = ok
new = {p: c.bound(p, c.least1, 9, INF) for p in range(18, 101)}; assert new == {p: c.bound(p, c.least2, 9, INF) for p in range(18, 101)}
print('K23 =', K23, ' least d_k, k = 9..24 (p = 48):', [c.least1(48, 5, k, 14, 9, INF) for k in range(9, 25)])
print('first order with a better bound:', next(p for p in new if new[p] > before[p]))
print('order: growth10, now:', ', '.join('%d: %d %d' % (p, before[p], new[p]) for p in new))
if sys.argv[2:] == ['write']:
    assert K23 == 13
    stored = {int(l.split()[0]): int(l.split()[1]) for l in open(c.ROOT/'figures/lower_bounds_100.txt') if l[0] != '#'}
    assert all(new[p] >= before[p] >= stored[p] for p in new)
    (c.ROOT/'realization/growth11/lower_bounds_161.txt').write_text('''# Lower bounds on the number of stages of explicit methods of order p (FINDINGS 49, 50, 51, 151, 153, 160, 161).
# Written by realization/growth11/count11.py, which compares two programs for every p >= 18.
# Order 16: 30 instead of 29 by a separate proof (FINDINGS 151).
# p stages
''' + ''.join(f'{p} {s}\n' for p, s in sorted((stored | new).items())))
