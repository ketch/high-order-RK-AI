"""Write a first-part file in the format that realization/certify28/cert2.py reads (fields ratios, A, B, mark_stages; every number
[midpoint string, radius string], read there by loadx = [mid +- 1.0001 rad + 1e-1240 |mid|] at the working precision of cert2.py).
FLOOR * max(1, |value|) is added to every radius, so that the ball stays an enclosure after cert2.py rounds the midpoint
to its working precision (2000 bits: relative rounding about 1e-602) and after the decimal midpoint is truncated.
usage: python3 -B mk_cert_input.py own OWN.json FLOOR OUT.json      (first part of own_pred.py, midpoints with 1250 digits)
       python3 -B mk_cert_input.py fix PRED28.json FLOOR OUT.json   (pred28_exact.json with radii raised to cover its 420-digit midpoints)"""
import sys, json
from flint import arb, ctx
ctx.prec = 4200
mode, src, floor, out = sys.argv[1:5]; D = json.load(open(src)); FL = arb(floor)
def fix(t):
    m = arb(t[0]); r = arb(t[1]); r2 = FL*max(arb(1), abs(arb(m.mid())))
    return [t[0], (r+r2).upper().str(5, radius=False)]
if mode == 'own': res = {'ratios': [fix(t) for t in D['marks'][2:]], 'A': [[fix(t) for t in r] for r in D['A']], 'B': [[fix(t) for t in r] for r in D['B']], 'mark_stages': D['mark_stages']}
else: res = {'ratios': [fix(t) for t in D['ratios']], 'A': [[fix(t) for t in r] for r in D['A']], 'B': [[fix(t) for t in r] for r in D['B']], 'mark_stages': D['mark_stages']}
json.dump(res, open(out, 'w')); print('written', out, '; radii of the marks:', [t[1] for t in res['ratios']])
