"""gains_check.py: stage bounds from the caps of Theorem 11 / Corollary 12(a) of h1_lemmaIprime/NOTES.md, computed with the
functions of ../../growth14/gains.py (count of growth13 with caps={(kappa, no beta later): c}; bounds of bounds13.py, never below
figures/lower_bounds.txt).  usage: python3 -B gains_check.py NAME   (NAME: base | cap2 | cap23 | h1 | cap23_k1)"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1] / 'growth14'))
import gains as G
C = {'base': {}, 'cap2': dict(caps={(2, True): 6}), 'cap23': dict(caps={(2, True): 6, (3, True): 12}),
     'h1': dict(caps={(2, True): 4, (3, True): 6}),           # control: must give growth14/logs/h1_bounds.log
     'cap23_k1': dict(caps={(1, True): 2, (2, True): 6, (3, True): 12})}   # control: kappa = 1 cap is already in the count (l45)
nm = sys.argv[1]
N0 = G.table(); b0 = G.bounds(N0)
N = G.table(**C[nm]); b = G.bounds(N)
print(nm, C[nm])
print(' '.join('N(%d,%d)=%d [now %d]' % (g, h, N(g, h), N0(g, h)) for g, h in G.PAIRS))
diff = [(p, b0[p], b[p]) for p in G.R if b[p] != b0[p]]
print('orders improved %d, sum of gains %d, first %s' % (len(diff), sum(n - o for _, o, n in diff), diff[0] if diff else '-'))
print('selected orders (now -> new):', ', '.join('%d: %d -> %d' % (p, b0[p], b[p]) for p in (42, 46, 47, 48, 60, 64, 80, 100)))
print('all changes:', ', '.join('%d: %d -> %d' % d for d in diff))
