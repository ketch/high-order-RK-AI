"""Further data claims of pair_bound NOTES.md Section 1, recomputed with own_blocks.py:
 (a) saturated blocks (delta = 0, q >= 1) with kappa = 1, per file; (b) the exact rank of sigma on G_c in the 30 pair
 blocks; (c) overlap of rho-new levels for pairs whose stages are both new somewhere; (d) number of levels at which a
 single stage is rho-new (stages with h <= K-3 in wm30-wm40, s29, mac29).
usage: python3 -B own_extra.py FILES"""
import sys
from collections import Counter, defaultdict
from itertools import combinations
from own_blocks import System

sat1 = Counter()
rkvals = Counter()
overlap = Counter()
rholen = Counter()
SUB = ('wm30', 'wm31', 'wm33', 'wm34', 'wm36', 'wm38', 'wm40', 's29_B20', 'mac29')
for f in sys.argv[1:]:
    name = f.split('/')[-1]
    try:
        S = System(f)
    except ValueError:
        print('# skipped', name)
        continue
    K, n, h = S.K, S.n, S.h
    rhonew = defaultdict(set)
    newany = set()
    for k in range(1, K - 1):
        ev, bl = S.level(k)
        for (s, typ, new, down) in ev:
            if new:
                newany.add(s)
                if typ == 'r':
                    rhonew[s].add(k)
        for B in bl:
            if B['q'] and B['delta'] == 0 and B['kappa'] == 1:
                sat1[name] += 1
            if B['q'] and B['pairs']:
                for cv, m in B['mult'].items():
                    if m >= 2:
                        rkvals[(m, B['rk'][cv])] += 1
    classes = defaultdict(list)
    for s in range(1, n):
        classes[S.c[s]].append(s)
    for st in classes.values():
        for s1, s2 in combinations(st, 2):
            if s1 in newany and s2 in newany:
                overlap[(name in [x + '.json' for x in ('qr10', 'qr11')], len(rhonew[s1] & rhonew[s2]))] += 1
    if name.replace('.json', '') in SUB:
        for s in range(1, n):
            if h[s] <= K - 3:
                rholen[len(rhonew[s])] += 1
print('saturated kappa=1 blocks per file:', dict(sat1), 'total', sum(sat1.values()))
print('(m_c, rank sigma|G_c) over node values with m_c >= 2 in blocks:', dict(rkvals))
print('overlap of rho-new levels, pairs with both stages new somewhere ((is qr10/qr11, overlap): count):', dict(overlap))
print('levels rho-new per stage (h <= K-3; wm30-wm40, s29, mac29):', sorted(rholen.items()))
