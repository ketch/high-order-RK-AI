"""Compare two tableau pickles (midpoints as (mantissa, exponent)) written by ballrun.py / archmid.py.
Usage: python3 cmp_pkl.py REFERENCE OTHER PREC  (prints max |a diff|, max |a diff|/max(1,|a|), max |b diff|)"""
import pickle
import sys
from flint import arb, ctx

ctx.prec = int(sys.argv[3])
R, O = (pickle.load(open(p, "rb")) for p in sys.argv[1:3])
val = lambda me: arb(me[0]) * arb(2) ** me[1] if me[0] else arb(0)
wa = wr = wb = arb(0)
for ra, ro in zip(R["A"], O["A"]):
    for x, y in zip(ra, ro):
        u, v = val(x), val(y)
        e = abs(u - v)
        wa = max(wa, e.upper()); wr = max(wr, (e / max(arb(1), abs(u))).upper())
for x, y in zip(R["b"], O["b"]):
    wb = max(wb, abs(val(x) - val(y)).upper())
print("max |a diff| = %s; max |a diff|/max(1,|a|) = %s; max |b diff| = %s" % (wa.str(5), wr.str(5), wb.str(5)))
