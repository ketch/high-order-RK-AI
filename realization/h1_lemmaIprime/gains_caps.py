"""gains_caps.py: stage bounds (orders 18..100) that follow from the caps of Theorem 11 of NOTES.md, computed with the count of
growth13 exactly as in ../growth14/gains.py (whose functions are imported).  Conditional on Theorem 11 (not yet checked).
usage: python3 -B gains_caps.py NAME    NAME: cap2_6 | cap2_6_cap3_12 | allkappa"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent / 'growth14'))
import gains as G
X = {1: 2}
for kk in range(2, 12): X[kk] = 2 * kk + X[kk - 1]          # X(b) = 2b - 2 + X(b - 1), kappa = b - 1: 6, 12, 20, 30, ...
CANDS = {'cap2_6': dict(caps={(2, True): 6}), 'cap2_6_cap3_12': dict(caps={(2, True): 6, (3, True): 12}),
         'allkappa': dict(caps={(kk, True): X[kk] for kk in range(2, 12)})}
nm = sys.argv[1]
N0 = G.table(); b0 = G.bounds(N0)
N = G.table(**CANDS[nm]); b = G.bounds(N)
diff = [(p, b0[p], b[p]) for p in G.R if b[p] != b0[p]]
print(nm, CANDS[nm])
print(' '.join('N%d%d=%d(was %d)' % (g, h, N(g, h), N0(g, h)) for g, h in G.PAIRS))
print('orders improved: %d, sum of gains %d' % (len(diff), sum(n - o for _, o, n in diff)))
print('order: old -> new:', ', '.join('%d: %d -> %d' % d for d in diff))
