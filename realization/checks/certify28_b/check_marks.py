"""The mark stages of the first part (pred28_fixed.json): the node (row sum) of stage 32 (index 31) is 1 and the nodes of stages
43..47 (indices 42..46) are the five mark ratios (all in the unit of the first part), as Theorem E needs (Y(x_i) = U_i at a stage
whose node is the mark). Ball arithmetic, python-flint. usage: python3 -B check_marks.py pred28_fixed.json"""
import sys, json
from fractions import Fraction as Fr
from flint import arb, fmpq, ctx
ctx.prec = 2000
def Q(x): x = Fr(x); return arb(fmpq(x.numerator, x.denominator))
def ball(t): return Q(t[0])+arb(0, Q(t[1]))
P = json.load(open(sys.argv[1])); A = [[ball(t) for t in r] for r in P['A']]; rat = [ball(t) for t in P['ratios']]; ms = P['mark_stages']
c = [sum(r, arb(0)) for r in A]
print('mark stages (0-based):', ms, '; stages:', len(A))
print('node of stage index 0: %s' % c[0].str(5))
print('node of stage index %d minus 1: %s (contains 0: %s)' % (ms[1], (c[ms[1]]-1).str(5), 0 in c[ms[1]]-1))
for s, r in zip(ms[2:], rat): print('node of stage index %d minus mark ratio: %s (contains 0: %s); ratio %s' % (s, (c[s]-r).str(5), 0 in c[s]-r, r.str(12)))
others = [i for i in range(len(A)) if i not in ms]
print('smallest distance of the other nodes to the marks 0, 1, ratios: %s' % min(abs(c[i]-m).abs_lower() for i in others for m in [arb(0), arb(1)]+rat).str(3, radius=False))
