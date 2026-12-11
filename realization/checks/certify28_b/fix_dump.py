"""Corrected input for pred28.py: its loader loadx(t) = blow(R(mid), rad*1.0001 + 1e-1240 |mid|) keeps only the midpoint of R(mid),
the 2000-bit rounding of the decimal midpoint, and so drops the conversion error (up to about 2^-2000 |mid| = 8.7e-603 |mid|).
The balls of pred_dump.json have radii down to 1e-768, so the loaded balls need not contain the decimal value. This script adds
1e-600 |midpoint| to every radius of pred_dump.json (exact rational arithmetic; midpoints unchanged).
usage: python3 -B fix_dump.py IN.json OUT.json"""
import sys, json
from fractions import Fraction as F
D = json.load(open(sys.argv[1])); EPS = F(1, 10**600); cnt = [0, 0]
def up(r2):
    if r2 == 0: return '0'
    k = len(str(r2.numerator))-len(str(r2.denominator))
    while F(10)**k > r2: k -= 1
    while F(10)**(k+1) <= r2: k += 1
    q = -((-r2/F(10)**(k-2))//1); out = '%de%d' % (q, k-2); assert F(out) >= r2; return out
def fix(t):
    m, r = F(t[0]), F(t[1]); cnt[0] += 1
    if m != 0 and r < F(1, 10**602)*abs(m): cnt[1] += 1
    return [t[0], up(r+EPS*abs(m))]
out = dict(D); out['stages'] = [[h, fix(y), [fix(t) for t in f]] for h, y, f in D['stages']]; out['marks4'] = [fix(t) for t in D['marks4']]
json.dump(out, open(sys.argv[2], 'w')); print('balls: %d; radius below 1e-602 |midpoint| before the correction: %d' % tuple(cnt))
