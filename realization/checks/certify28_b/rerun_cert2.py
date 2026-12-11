"""Runs realization/certify28/cert2.py UNCHANGED (through runpy, with the given arguments) and afterwards writes, from its global
variables, exact data for the independent checks:
  names, active coordinates, the starting point V0 (exact dyadic numbers: the fixed coordinates of the slice), the certified box Z
  (midpoints exact, radii), the mark ratios as used, the frozen choices (ids, KER, DROP), and the enclosure of the 89-stage tableau
  (midpoints to 700 digits, NOT exact: add 1e-698 |midpoint| to the radius).
Every other midpoint is written with up to 2400 significant digits and checked to be exact: R(Fraction(string)) - x is exactly 0.
usage: python3 -B rerun_cert2.py CERT2.py OUT.json  -- (the arguments of cert2.py)"""
import sys, runpy, json
from fractions import Fraction
cert2, out = sys.argv[1], sys.argv[2]; assert sys.argv[3] == '--'
sys.argv = [cert2]+sys.argv[4:]
G = runpy.run_path(cert2, run_name='__main__')
R, mid = G['R'], G['mid']
def exact(x):
    m = mid(x)
    for d in (800, 1600, 2400, 3200):
        s = m.str(d, False)
        if (R(Fraction(s))-m).is0(): return s
    raise ValueError('no exact decimal found')
def ball(x): return [exact(x), x.rad().str(6, False)]
def ballr(x):
    """[midpoint to 700 significant digits (NOT exact), radius of the ball]: a reader must add 1e-698 |midpoint| to the radius"""
    return [mid(x).str(700, False), x.rad().str(6, False)]
res = {'names': G['NM'], 'active': G['act'], 'V0': [exact(t) for t in G['V0']], 'Z': [ball(t) for t in G['Z']],
       'ratios': [ball(t) for t in G['ratios']], 'ids': G['ids'], 'KER': {repr(k): v for k, v in G['KER'].items()}, 'DROP': {str(k): v for k, v in G['DROP'].items()}}
if 'AA' in G: res['A'] = [[ballr(t) for t in r] for r in G['AA']]; res['b'] = [ballr(t) for t in G['bb']]; res['tableau_note'] = 'midpoints rounded to 700 digits: add 1e-698 |midpoint| to each radius'
json.dump(res, open(out, 'w')); print('rerun_cert2: written', out, flush=True)
