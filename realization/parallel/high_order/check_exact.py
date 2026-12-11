"""Order tests for an exact rational tableau (used where checking every tree over Q is too slow):
 (1) power-series test of ../../nonlinear/build/series.py modulo a prime (random nonlinear systems, two seeds; the first
     wrong power of h must be p+1), with the exact rationals reduced modulo that prime. The prime is the environment
     variable NLP (default 2147483579); run with several primes.
 (2) --dec OUT: write the tableau with 120 significant digits (for the 100-digit testers of ../../checks/tools).
Usage: [NLP=prime] python3 check_exact.py FILE p [--dec OUT]"""
import sys, os
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'nonlinear', 'build'))
f, p = sys.argv[1], int(sys.argv[2])
A = {}
b = {}
for l in open(f):
    w = l.split()
    if not w or w[0].startswith('#'):
        continue
    if w[0] == 'a':
        A[(int(w[1]), int(w[2]))] = Fr(w[3])
    elif w[0] == 'b':
        b[int(w[1])] = Fr(w[2])
s = max([i for i, j in A] + list(b))
if '--dec' in sys.argv:
    from mpmath import mp, mpf
    mp.dps = 130
    out = sys.argv[sys.argv.index('--dec') + 1]
    with open(out, 'w') as g:
        g.write('# %d stages, classical order %d; 120-digit decimal rounding of %s\n' % (s, p, os.path.basename(f)))
        for (i, j), v in sorted(A.items()):
            g.write('a %d %d %s\n' % (i, j, mp.nstr(mpf(v.numerator) / v.denominator, 120)))
        for i, v in sorted(b.items()):
            g.write('b %d %s\n' % (i, mp.nstr(mpf(v.numerator) / v.denominator, 120)))
    print('wrote', out)
    sys.exit(0)
import numpy as np
from game import P
from series import series_order
def red(x):
    assert x.denominator % P, 'denominator divisible by P'
    return x.numerator % P * pow(x.denominator % P, -1, P) % P
Am = np.zeros((s, s), dtype=np.int64)
for (i, j), v in A.items():
    Am[i - 1, j - 1] = red(v)
bm = np.zeros(s, dtype=np.int64)
for i, v in b.items():
    bm[i - 1] = red(v)
o = [series_order(Am, bm, p, sd) for sd in (1, 2)]
print(os.path.basename(f), 'prime', P, 'series order', o, 'PASS' if o == [p, p] else 'FAIL')
