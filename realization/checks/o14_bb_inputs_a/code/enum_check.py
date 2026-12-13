"""Re-create the fibre enumeration of bb/round5/exact.cpp (main loop) and check that indices 0..N-1 give distinct,
reduced fractions u/q with q > 0, and list the first few. usage: python3 enum_check.py N"""
import sys
from math import gcd
from fractions import Fraction
N = int(sys.argv[1]); out = []
m = 1
while len(out) < N:
    for v in range(1, m + 1):
        if len(out) >= N: break
        if gcd(m, v) != 1: continue
        for (x, y) in ((m, v), (v, m)):
            if len(out) >= N: break
            if m == v: continue
            for sign in (1, -1):
                if len(out) >= N: break
                out.append((sign * x, y))
    m += 1
assert all(q > 0 and gcd(abs(u), q) == 1 for u, q in out)
vals = [Fraction(u, q) for u, q in out]
print('indices', N, 'distinct values', len(set(vals)), 'all reduced with positive denominator; largest |u|, q:',
      max(abs(u) for u, q in out), max(q for u, q in out))
print('first 12:', ' '.join('%d/%d' % uq for uq in out[:12]))
for k in (1, 3, 4, 5, 6, 7, 3870, 3871, 3872, 3800, 3801, 3802):
    print('index', k, '->', '%d/%d' % out[k])
