"""gains_b.py CAP2 CAP3: stage bounds with caps (kappa = 2) <= CAP2, (kappa = 3) <= CAP3, via the earlier check B driver
../h1_lemmaIprime_b/bounds_caps.py (growth13 count13.make + bounds13 forward/backward minimization; not growth14/gains.py),
compared with the proved caps 6, 12.  usage: python3 -B gains_b.py 5 12"""
import sys, io, contextlib
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'h1_lemmaIprime_b'))
import bounds_caps as BC
c2, c3 = int(sys.argv[1]), int(sys.argv[2])
base = BC.run('proved caps 6, 12', {(2, True): 6, (3, True): 12})
new = BC.run('caps %d, %d' % (c2, c3), {(2, True): c2, (3, True): c3})
diff = [(p, base[p], new[p]) for p in BC.R if new[p] != base[p]]
print('relative to the proved caps 6, 12: orders improved %d, sum of gains %d, first %s, p=100: %d -> %d' % (
    len(diff), sum(n - o for _, o, n in diff), diff[0] if diff else '-', base[100], new[100]))
print('  ', ', '.join('%d: %d -> %d' % d for d in diff))
