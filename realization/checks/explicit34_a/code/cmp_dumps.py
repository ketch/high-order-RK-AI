"""Compare per-tree defects of two lvl_trees.jl dumps made with the same tree seed (checker A).
usage: python3 cmp_dumps.py BASE VARIANT [VARIANT ...]
Prints per order: max |d| of BASE, and for each variant max |d_variant - d_base| and the ratio
max_t |d_var - d_base| / max_t |d_base| (trees in the same order in both dumps; asserted identical)."""
import sys
from collections import defaultdict
def load(f):
    out = []
    for l in open(f):
        n, d, L = l.split(); out.append((int(n), float(d), L))
    return out
base = load(sys.argv[1]); vs = [load(f) for f in sys.argv[2:]]
for v in vs:
    k = min(len(v), len(base)); assert all(base[i][2] == v[i][2] for i in range(k)), 'trees differ'
mx = defaultdict(float); dv = [defaultdict(float) for _ in vs]; worst = {}
for i, (n, d, L) in enumerate(base):
    if abs(d) > mx[n]: mx[n] = abs(d); worst[n] = L
    for j, v in enumerate(vs):
        if i < len(v): dv[j][n] = max(dv[j][n], abs(v[i][1] - d))
print('order  max|d_base|  ' + '  '.join('max|diff| %s' % f.split('/')[-1] for f in sys.argv[2:]))
for n in sorted(mx):
    print('%5d  %10.2e  ' % (n, mx[n]) + '  '.join('%10.2e' % dv[j][n] for j in range(len(vs))))
print('base: overall max |d| through order %d: %.2e' % (max(mx) - 1, max(mx[n] for n in mx if n < max(mx))))
for n in sorted(mx)[-4:]: print('worst tree at order', n, ':', worst[n])
