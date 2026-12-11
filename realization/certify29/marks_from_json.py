"""Mark ratios of a stored second part (marks[i]/marks[0], i >= 1) as exact rational numbers written as decimals with radius RAD.
For controls and trial runs only (the certificate at order 28 uses the enclosures of the certified first part, pred28.py).
usage: python3 -B marks_from_json.py SECOND.json RAD OUT.json"""
import sys, json
from fractions import Fraction as F
from mpmath import mp, mpf
mp.dps = 1300; D = json.load(open(sys.argv[1])); m = [F(t) for t in D['marks']]
json.dump({'ratios': [[mp.nstr(mpf(t.numerator)/t.denominator, 1250), sys.argv[2]] for t in [x/m[0] for x in m[1:]]], 'source': sys.argv[1]}, open(sys.argv[3], 'w'))
