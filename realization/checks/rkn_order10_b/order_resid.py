"""Checker B: residuals of all SN-tree order conditions (own trees, rknlib.py) of stored RKN methods, mpmath 120 digits.
Prints, for each file, the largest residual among the conditions of each order q (conditions new at order q) up to
p+1, and the largest residual of all conditions of order <= p.  Usage: python3 order_resid.py p file1 [file2 ...]"""
import sys
import mpmath as mp
from rknlib import read, conditions, residuals, weight
mp.mp.dps = 120
p = int(sys.argv[1])
conds = conditions(p + 1)


def order_of(t, kind):
    # a 'd' condition of weight w is needed for order >= w - 1, a 'b' condition of weight w for order >= w
    return weight(t) - 1 if kind == 'd' else weight(t)


for fn in sys.argv[2:]:
    A, c, d, b = read(fn)
    cv = lambda x: mp.mpf(x.numerator) / x.denominator
    A = [[cv(x) for x in row] for row in A]
    c, d, b = [cv(x) for x in c], [cv(x) for x in d], [cv(x) for x in b]
    r = residuals(A, c, d, b, [(t, k, mp.mpf(ex.numerator) / ex.denominator) for (t, k, ex) in conds], mp.mpf(0))
    byq = {}
    for (t, kind, ex), ri in zip(conds, r):
        q = order_of(t, kind)
        byq[q] = max(byq.get(q, mp.mpf(0)), abs(ri))
    upto = max(byq[q] for q in byq if q <= p)
    print(f'{fn.split("/")[-1]}: max residual of order <= {p} conditions {mp.nstr(upto, 3)}; by order: ' +
          ' '.join(f'{q}:{mp.nstr(byq[q], 2)}' for q in sorted(byq)))
