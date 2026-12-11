"""gains_t1.py: stage bounds (orders 18..100) if T1(3) [H] held (cap x <= 5 for kappa = 2), and if T1(3) and T2 [H] held
(cap 4 = H1 for kappa = 2), each with the proved cap 12 for kappa = 3 (Theorem 11), compared with the proved caps 6 and 12.
Uses ../growth14/gains.py (count of growth13, bounds13; never below figures/lower_bounds.txt).
usage: python3 -B gains_t1.py"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent / 'growth14'))
import gains as G
base = dict(caps={(2, True): 6, (3, True): 12})
cands = {'T1(3): cap2 5, cap3 12': dict(caps={(2, True): 5, (3, True): 12}),
         'T1(3)+T2: cap2 4, cap3 12': dict(caps={(2, True): 4, (3, True): 12})}
N0 = G.table(**base); b0 = G.bounds(N0)
print('base (proved, Theorem 11):', base)
for nm, cd in cands.items():
    N = G.table(**cd); b = G.bounds(N)
    diff = [(p, b0[p], b[p]) for p in G.R if b[p] != b0[p]]
    print(nm, cd)
    print('  ' + ' '.join('N%d%d=%d(was %d)' % (g, h, N(g, h), N0(g, h)) for g, h in G.PAIRS))
    print('  orders improved over the proved caps: %d, sum of gains %d' % (len(diff), sum(n - o for _, o, n in diff)))
    print('  order: now -> new:', ', '.join('%d: %d -> %d' % d for d in diff), flush=True)
