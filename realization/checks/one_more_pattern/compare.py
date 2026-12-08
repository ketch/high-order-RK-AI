"""largest difference of two tableau files: python3 compare.py file1 file2"""
import sys
from fractions import Fraction as Fr
def rd(f): return {tuple(w[:-1]): Fr(w[-1]) for w in (l.split() for l in open(f) if l[0] != '#') if w}
x, y = map(rd, sys.argv[1:3]); assert x.keys() == y.keys(); k = max(x, key=lambda k: abs(x[k]-y[k])); print('entries', len(x), 'largest difference %.1e at' % abs(x[k]-y[k]), k, 'value %.6g' % x[k])
