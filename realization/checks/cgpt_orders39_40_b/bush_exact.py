"""Bush defect (p+1) b.c^p - 1 (c = A1, componentwise power) of the stored decimals in exact rational arithmetic,
and b.1 - 1, 2 b.c - 1 as sanity checks (checker B). usage: python3 bush_exact.py FILE P"""
import sys
from fractions import Fraction as Fr
from decimal import Decimal, getcontext
getcontext().prec = 40
D = lambda x: format(Decimal(x.numerator) / Decimal(x.denominator), '.25e') if x else '0'
f, p = sys.argv[1], int(sys.argv[2])
c = {}; b = {}
for l in open(f):
    w = l.split()
    if not w or w[0][0] == '#': continue
    if w[0] == 'a': i = int(w[1]); c[i] = c.get(i, Fr(0)) + Fr(w[3])
    elif w[0] == 'b': b[int(w[1])] = Fr(w[2])
    else: raise SystemExit('bad line ' + l)
bush = lambda k: (k + 1) * sum(bi * c.get(i, Fr(0)) ** k for i, bi in b.items()) - 1
print(f.split('/')[-1], 'p =', p)
print('  b.1 - 1        =', D(bush(0)))
print('  2 b.c - 1      =', D(bush(1)))
print('  %d b.c^%d - 1 =' % (p, p - 1), D(bush(p - 1)))
print('  %d b.c^%d - 1 =' % (p + 1, p), D(bush(p)), '(bush defect at order p+1)')
