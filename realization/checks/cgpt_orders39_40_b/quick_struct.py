"""Quick structure summary of a tableau file (checker B): s, b entries with 0.1 <= |b_i| <= 10, max |a|, max |b|.
usage: python3 quick_struct.py FILE"""
import sys
from decimal import Decimal
a = {}; b = {}
for l in open(sys.argv[1]):
    w = l.split()
    if not w or w[0][0] == '#': continue
    if w[0] == 'a': a[(int(w[1]), int(w[2]))] = Decimal(w[3])
    else: b[int(w[1])] = Decimal(w[2])
s = max(max(i for i, j in a), max(b))
print('s', s, 'max|a| %.3e' % max(abs(v) for v in a.values()), 'max|b| %.3e' % max(abs(v) for v in b.values()))
print('max sig digits', max(len(str(v).lstrip('-').replace('.', '').lstrip('0').split('E')[0]) for v in list(a.values()) + list(b.values())))
cand = [(i, float(v)) for i, v in b.items() if Decimal('0.01') <= abs(v) <= 10]
print('rows with 0.01 <= |b_i| <= 10:', [(i, '%.3g' % v) for i, v in sorted(cand)][:40])
for i, v in sorted(cand)[:12]:
    row = sorted([(j, float(x)) for (ii, j), x in a.items() if ii == i and Decimal('0.01') <= abs(x) <= 10])
    print(' row', i, 'b %.3g' % v, 'order-one entries (j, a):', [(j, '%.3g' % x) for j, x in row][-4:])
