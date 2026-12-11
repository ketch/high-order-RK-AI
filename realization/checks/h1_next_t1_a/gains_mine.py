"""gains_mine.py -- checker A: own driver for the conditional table of h1_next Section 5, using the functions of
../../growth14/gains.py (table, bounds).  usage: python3 -B gains_mine.py CAP2 CAP3   (caps for (kappa, no beta later))
Prints N(3,2), N(3,3), N(4,2), the bound at p = 100, and the differences against the proved caps (6, 12)."""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1] / 'growth14'))
import gains as G
c2, c3 = int(sys.argv[1]), int(sys.argv[2])
N0 = G.table(caps={(2, True): 6, (3, True): 12}); b0 = G.bounds(N0)
N = G.table(caps={(2, True): c2, (3, True): c3}); b = G.bounds(N)
diff = [(p, b0[p], b[p]) for p in G.R if b[p] != b0[p]]
print('caps', (c2, c3), 'N32 %d N33 %d N42 %d' % (N(3, 2), N(3, 3), N(4, 2)), 'p100 %d (proved caps: %d)' % (b[100], b0[100]),
      'orders improved %d sum %d first %s' % (len(diff), sum(n - o for _, o, n in diff), diff[0] if diff else '-'))
