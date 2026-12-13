"""Exact gcd over Q of the two determinants R_l(w) from fibre_finite.py."""
import sys
from flint import fmpz_poly
P = []
for fn in sys.argv[1:]:
    lines = open(fn).read().split('\n')
    print(lines[0])
    P.append(fmpz_poly([int(x) for x in lines[1].split()]))
for p in P:
    c, fac = p.factor()
    print('degree', p.degree(), 'factor degrees (deg, mult):', sorted((f.degree(), m) for f, m in fac),
          'linear factors:', [str(f) for f, m in fac if f.degree() == 1])
g = P[0].gcd(P[1])
c, fac = g.factor()
print('[X] gcd over Q:', ' * '.join(f'({f})^{m}' for f, m in fac))
