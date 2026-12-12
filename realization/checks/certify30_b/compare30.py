"""Small checks on the data around the join (checker B, own code, python-flint).
 1. In the first-part enclosure (pred28_exact.json): the row sums (nodes) of the mark stages are 0, 1 and the five mark ratios
    (first-part unit), so the mark stages are the stages at the marks 0, a, a r_1..a r_5 that the join uses.
 2. The tableau enclosure of own30.py against the exported tableau ../../../search/solutions/s100_p30_certify30.txt of cert2.py (150 digits) and against the stored
    numerical method erk30_100_a.txt (removed 2026-12-12; kept copy `search/solutions/s100_p30_certify30.txt`; see realization/cleanup/METHODS.md): largest distance relative to max(1, |entry|), and whether the 150-digit decimals lie in the
    balls widened by their printing error.
usage: python3 -B compare30.py PRED.json OWN.json TABLEAU.txt STORED.txt
"""
import sys, json
from fractions import Fraction as Fr
from flint import arb, fmpq, ctx
ctx.prec = 2000
def Q(x): x = Fr(x); return arb(fmpq(x.numerator, x.denominator))
def ball(m, r): return Q(m)+arb(0, Q(r))
PR = json.load(open(sys.argv[1])); OW = json.load(open(sys.argv[2]))['tableau']
PA = [[ball(m, r) for m, r in row] for row in PR['A']]; RAT = [ball(m, r) for m, r in PR['ratios']]; MS = PR['mark_stages']
nodes = [sum(r, arb(0)) for r in PA]; want = [arb(0), arb(1)]+RAT
ok = all(0 in nodes[s]-w for s, w in zip(MS, want))
print('1. mark stages %s (0-based): nodes contain 0, 1, r_1..r_5: %s (largest |node - mark| %s)' % (MS, ok, max(abs(nodes[s]-w).abs_upper() for s, w in zip(MS, want)).str(3, radius=False)))
assert ok
A = [[ball(m, r) for m, r in row] for row in OW['A']]; b = [ball(m, r) for m, r in OW['b']]; n = len(b)
def read(fn):
    a, bb = {}, {}
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#'): continue
        if t[0] == 'a': a[(int(t[1]), int(t[2]))] = t[3]
        elif t[0] == 'b': bb[int(t[1])] = t[2]
    return a, bb
for fn, digits in ((sys.argv[3], 150), (sys.argv[4], None)):
    a, bb = read(fn); worst = arb(0); inside = True
    for i in range(n):
        for j in range(i):
            v = Q(Fr(a.get((i+1, j+1), '0'))); dlt = abs(A[i][j]-v)/max(arb(1), abs(A[i][j]))
            worst = max(worst, dlt.abs_upper())
            if digits and 0 not in A[i][j]-v+arb(0, abs(v)*Q(Fr(1, 10**(digits-1)))): inside = False
        v = Q(Fr(bb.get(i+1, '0'))); dlt = abs(b[i]-v)/max(arb(1), abs(b[i])); worst = max(worst, dlt.abs_upper())
        if digits and 0 not in b[i]-v+arb(0, abs(v)*Q(Fr(1, 10**(digits-1)))): inside = False
    extra = ('; every %d-digit entry lies in the enclosure widened by its printing error: %s' % (digits, inside)) if digits else ''
    print('2. %s: largest distance from the enclosure, relative to max(1,|entry|): %s%s' % (fn.split('/')[-1], worst.str(3, radius=False), extra))
