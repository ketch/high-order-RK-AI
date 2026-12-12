"""Bush defect (p+1) b.c^p - 1 (c = A1, componentwise power) of the stored decimals, in exact rational arithmetic,
compared with the open interval in the file header (checker B). usage: python3 bush_vs_header.py FILE P"""
import sys, re
from fractions import Fraction as Fr
from decimal import Decimal, getcontext
getcontext().prec = 40
D = lambda x: format(Decimal(x.numerator) / Decimal(x.denominator), '.32e')
f, p = sys.argv[1], int(sys.argv[2])
c = {}; b = {}; head = ''
for l in open(f):
    w = l.split()
    if not w: continue
    if w[0][0] == '#': head += l; continue
    if w[0] == 'a': i = int(w[1]); c[i] = c.get(i, Fr(0)) + Fr(w[3])
    else: b[int(w[1])] = Fr(w[2])
d = (p + 1) * sum(bi * c.get(i, Fr(0)) ** p for i, bi in b.items()) - 1
m = re.search(r'in \((-?\d+)/(\d+), *(-?\d+)/(\d+)\)', head)
lo, hi = Fr(int(m.group(1)), int(m.group(2))), Fr(int(m.group(3)), int(m.group(4)))
print(f.split('/')[-1], 'bush defect of the decimals =', D(d), '; header interval (%s, %s)' % (D(lo), D(hi)), '; inside:', lo < d < hi,
      '; relative width of interval %.1e' % float((hi - lo) / abs(lo)))
