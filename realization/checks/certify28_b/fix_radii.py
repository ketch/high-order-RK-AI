"""Corrected input for cert2.py: pred28.py writes every ball of pred28_exact.json as [midpoint rounded to 420 significant digits,
radius of the ball], so the rounding of the midpoint (up to about 1e-420 |value|) is not covered when the radius is smaller
(the five mark ratios, radius 1e-588 to 1e-1205, and 80 entries of A and B). This script adds 1e-418 |midpoint| to every radius
(10 times the largest possible rounding error of a 420-digit decimal). Exact rational arithmetic; nothing else changes.
usage: python3 -B fix_radii.py IN.json OUT.json"""
import sys, json
from fractions import Fraction as F
D = json.load(open(sys.argv[1])); EPS = F(1, 10**418); cnt = [0, 0]
def fix(t):
    m, r = F(t[0]), F(t[1]); cnt[0] += 1
    if m != 0 and r < EPS*abs(m): cnt[1] += 1
    r2 = r+EPS*abs(m)
    if r2 == 0: return [t[0], '0']
    k = len(str(r2.numerator))-len(str(r2.denominator))             # 10^k <= r2 < 10^(k+1) after the adjustment below
    while F(10)**k > r2: k -= 1
    while F(10)**(k+1) <= r2: k += 1
    q = -((-r2/F(10)**(k-2))//1)                                     # ceil(r2 / 10^(k-2)): three digits, rounded up
    out = '%de%d' % (q, k-2); assert F(out) >= r2; return [t[0], out]
out = dict(D); out['A'] = [[fix(t) for t in r] for r in D['A']]; out['B'] = [[fix(t) for t in r] for r in D['B']]; out['ratios'] = [fix(t) for t in D['ratios']]
json.dump(out, open(sys.argv[2], 'w')); print('balls: %d; radius smaller than 1e-418 |midpoint| before the correction: %d' % tuple(cnt))
