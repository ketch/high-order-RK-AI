"""Per-order statistics of a lvl_trees.jl dump made with ABSW=1 (checker A).
usage: python3 ratio_dump.py DUMP [P]
For each order: max |d|, max W (absolute weight gamma |b|.Phi_|A|), max |d|/W, and the tree with the largest |d|/W.
|d|/W is the defect relative to the size of the terms of the condition (cf. the scaling of forest_random.py)."""
import sys
from collections import defaultdict
P = int(sys.argv[2]) if len(sys.argv) > 2 else None
st = defaultdict(lambda: [0.0, 0.0, 0.0, '', float('inf')])
for l in open(sys.argv[1]):
    n, d, L, W = l.split(); n = int(n); d = abs(float(d)); W = float(W)
    s = st[n]; s[0] = max(s[0], d); s[1] = max(s[1], W)
    r = d / W if W > 0 else float('inf')
    if r > s[2]: s[2] = r; s[3] = L
    s[4] = min(s[4], r)
print('order   max|d|      max W     max|d|/W   min|d|/W')
for n in sorted(st):
    s = st[n]; print('%5d  %9.2e  %9.2e  %9.2e  %9.2e' % (n, s[0], s[1], s[2], s[4]))
if P:
    print('max |d|/W through order %d: %.2e;  min |d|/W at order %d: %.2e' % (P, max(st[n][2] for n in st if n <= P), P + 1, st[P + 1][4]))
