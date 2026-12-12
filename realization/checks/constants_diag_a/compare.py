"""compare.py (check A): own stage bounds (mybounds.py, logs/my_SCEN.json) against the author's res1/SCEN_S80_K2500.json at every
order 20..5000, and the claims of NOTES 1.3.   python3 -B compare.py"""
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent; RES = HERE.parents[1]/'constants_diag'/'res1'
L = lambda f: {int(k): v for k, v in json.load(open(f))['R'].items()}
st = {int(l.split()[0]): int(l.split()[1]) for l in open(HERE.parents[2]/'figures/lower_bounds.txt') if l[0] != '#'}
mine = {}
for s in ('stored', 'thm11', 'stored12', 'none'):
    f = HERE/'logs'/('my_%s.json' % s)
    if not f.exists(): print(s, 'missing'); continue
    a = L(f); b = L(RES/('%s_S80_K2500.json' % s)); mine[s] = a
    bad = [(p, a[p], b[p]) for p in range(20, 5001) if a[p] != b[p]]
    print('%-8s own DP (GMAX 100) = author (GMAX 220) at all orders 20..5000: %s %s' % (s, not bad, bad[:5]))
    print('         equal to figures/lower_bounds.txt at 20..100:', all(a[p] == st[p] for p in range(20, 101)))
a, b, t = mine['stored12'], mine['stored'], mine['thm11']
print('stored vs stored12: equal up to 265:', all(a[p] == b[p] for p in range(20, 266)), ' larger at', sum(b[p] > a[p] for p in range(266, 5001)),
      'of 266..5000; never smaller:', all(b[p] >= a[p] for p in a))
print('values (stored12, stored, thm11) at 300, 500, 1000:', [(a[p], b[p], t[p]) for p in (300, 500, 1000)])
d = [p for p in range(20, 5001) if t[p] != a[p]]
print('thm11 vs stored12: first orders with a larger bound:', d[:6], ' number of such orders <= 265:', sum(p <= 265 for p in d))
# table cut at g + h <= 40 (the range where C++ = Python was checked); pairs beyond are allowed, which is valid
for s in ('stored', 'thm11'):
    f = HERE/'logs'/('my_%s_S40.json' % s)
    if not f.exists(): continue
    c40 = L(f); full = mine[s]
    d = [p for p in range(20, 5001) if c40[p] != full[p]]
    print('%-7s table g+h <= 40 gives the same bound as g+h <= 80 at all orders 20..%d; first difference at %s; never larger: %s' %
          (s, (d[0] - 1) if d else 5000, d[:1], all(c40[p] <= full[p] for p in full)))
