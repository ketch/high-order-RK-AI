"""Listed zeros and nonzero entries below 1e-100 in a tableau file (checker B). usage: python3 tiny_entries.py FILE"""
import sys
from decimal import Decimal as D
a = {}; b = {}
for l in open(sys.argv[1]):
    w = l.split()
    if not w or w[0][0] == '#': continue
    (a if w[0] == 'a' else b)[tuple(map(int, w[1:-1]))] = D(w[-1])
for name, X in (('a', a), ('b', b)):
    z = [k for k, v in X.items() if v == 0]
    t = [(k, v) for k, v in X.items() if v != 0 and abs(v) < D('1e-100')]
    small = sorted((abs(v), k) for k, v in X.items() if v != 0 and abs(v) >= D('1e-100'))[:3]
    print(name, 'listed zeros', len(z), '; nonzero below 1e-100:', len(t),
          ('magnitudes ' + format(min(abs(v) for k, v in t), '.2e') + ' .. ' + format(max(abs(v) for k, v in t), '.2e')) if t else '',
          '; smallest three nonzero >= 1e-100:', [(k, '%.2e' % v) for v, k in small])
