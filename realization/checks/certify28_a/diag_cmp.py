"""Which entries of pred28_exact.json (the first part as read by cert2.py) do not contain the values enclosed by own_pred.py, and why.
usage: python3 -B diag_cmp.py OWN.json PRED28.json DUMP.json"""
import sys, json
from flint import arb, ctx
ctx.prec = 4000
O, P, D = (json.load(open(f)) for f in sys.argv[1:4])
def ld(t): m = arb(t[0]); return arb(m.mid(), arb(t[1]).abs_upper()*arb('1.0001')+m.rad())
def loadx(t): m = arb(t[0]); return arb(m.mid(), (arb(t[1])*arb('1.0001')+arb('1e-1240')*abs(m)).abs_upper()+m.rad())
def s(x, d=3): return arb(x).abs_upper().str(d, radius=False)
print('number of significant digits of the midpoints written in pred28_exact.json: A %s, B %s, ratios %s' % (
    sorted({len(t[0].lstrip('-').replace('.', '').lstrip('0').split('e')[0]) for r in P['A'] for t in r})[-3:],
    sorted({len(t[0].lstrip('-').replace('.', '').lstrip('0').split('e')[0]) for r in P['B'] for t in r})[-3:],
    [len(t[0].lstrip('-').replace('.', '').lstrip('0').split('e')[0]) for t in P['ratios']]))
for name, mine, theirs in (('A', O['A'], P['A']), ('B', O['B'], P['B'])):
    bad = []
    for i, (rm, rt) in enumerate(zip(mine, theirs)):
        for j, (a, b) in enumerate(zip(rm, rt)):
            x, y = ld(a), loadx(b)
            if not y.contains(x): bad.append((i+1, j+1, s(abs(arb(x.mid())-arb(y.mid()))), s(y.rad()), s(abs(x)), b[0][:12], b[1]))
    print('%s: %d entries of mine not inside theirs; (row, column, |mid difference|, their radius, |value|, their mid, their rad):' % (name, len(bad)))
    for t in bad[:70]: print('   ', t)
print('marks: mine (= dump for x_1..x_4) vs pred28_exact.json ratios:')
for i, (a, b) in enumerate(zip(O['marks'][2:], P['ratios'])):
    x, y = ld(a), loadx(b); print('   x_%d: |mid difference| %s, their radius %s, my radius %s, inside: %s' % (i+1, s(abs(arb(x.mid())-arb(y.mid()))), s(y.rad()), s(x.rad()), y.contains(x)))
for i, t in enumerate(D['marks4']):
    x, y = loadx(t), loadx(P['ratios'][i]); print('   dump x_%d vs pred28_exact.json: |mid difference| %s, radius in both %s / %s' % (i+1, s(abs(arb(x.mid())-arb(y.mid()))), s(x.rad()), s(y.rad())))
