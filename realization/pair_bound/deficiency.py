"""Deficiency delta = kappa + e - dim ker sigma of exact blocks with q >= 1, by kappa, interior levels (K - k >= 4)
and top levels (K - k <= 3). A pair can produce excess only in a block with rank sigma > delta.
usage: python3 -B deficiency.py FILES"""
import sys
from collections import defaultdict
import pairs
st = defaultdict(list)
for f in sys.argv[1:]:
    try:
        K, n, c, h, levels = pairs.level_data(f)
    except ValueError:
        continue
    for L in levels:
        for B in L['blocks']:
            if B['q'] == 0:
                continue
            d = B['kappa'] + B['e'] - (B['q'] - B['rank'])
            st[('interior' if K - L['k'] >= 4 else 'top', min(B['kappa'], 8))].append(d)
for key in sorted(st):
    v = st[key]
    print(key, 'blocks', len(v), 'min delta', min(v), 'mean delta %.2f' % (sum(v) / len(v)),
          'delta = 0:', sum(1 for x in v if x == 0))
