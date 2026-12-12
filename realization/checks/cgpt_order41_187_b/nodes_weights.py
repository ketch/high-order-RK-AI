"""Nodes c = A1, scaled stages, large rows and order-one weights of a tableau file (checker B, order 41; Decimal
arithmetic at 300 digits, for orientation). usage: python3 nodes_weights.py FILE"""
import sys
from decimal import Decimal as D, getcontext
getcontext().prec = 300
a = {}; b = {}
for l in open(sys.argv[1]):
    w = l.split()
    if not w or w[0][0] == '#': continue
    if w[0] == 'a': a[(int(w[1]), int(w[2]))] = D(w[3])
    else: b[int(w[1])] = D(w[2])
s = max(b)
c = {i: sum((v for (k, j), v in a.items() if k == i), D(0)) for i in range(1, s + 1)}
imin, imax = min(c, key=c.get), max(c, key=c.get)
print('c min %.4f at stage %d; c max %.4f at stage %d' % (c[imin], imin, c[imax], imax))
print('nodes outside [-0.5, 1.5]:', [(i, '%.4f' % v) for i, v in c.items() if v < -0.5 or v > 1.5])
print('largest |a|:', [('%.2e' % x, k) for x, k in sorted(((abs(v), k) for k, v in a.items()), reverse=True)[:5]])
print('largest |b|:', [('%.2e' % x, k) for x, k in sorted(((abs(v), k) for k, v in b.items()), reverse=True)[:4]])
rm = {i: max([abs(v) for (k, j), v in a.items() if k == i] or [D(0)]) for i in range(2, s + 1)}
print('rows with max |a| > 1e20: %d (first %d, last %d)' % (sum(m > D('1e20') for m in rm.values()),
      min(i for i, m in rm.items() if m > D('1e20')), max(i for i, m in rm.items() if m > D('1e20'))))
print('weights with 1e-3 <= |b_i| <= 1e3:', [(i, '%.3g' % v) for i, v in b.items() if D('1e-3') <= abs(v) <= D('1e3')])
print('b_1 = %.4g; b_s = %.4g' % (b[1], b[s]))
print('rows with max |a| > 1e60 and their b:', [(i, '%.1e' % m, 'b %.2e' % b[i]) for i, m in rm.items() if m > D('1e60')])
