"""chk_gains.py (checker A of growth14): rerun the H1 gains with BOTH minimizations of bounds13 (fwd and the exact bwd),
and print the value of the event-model states quoted in growth14 NOTES Section 1.
Run from a copy of the repository tree: python3 -B chk_gains.py ROOT"""
import sys
from pathlib import Path
ROOT = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(ROOT/'realization/growth13')); sys.path.insert(0, str(ROOT/'realization/growth10'))
import count10 as c
from count13 import make, ALL, St
import bounds13 as B
INF = 10**9
R = range(18, 101); fl = lambda p: {9: 14, 10: 17} if p >= 20 else {9: 14}
stored = {int(l.split()[0]): int(l.split()[1]) for l in open(c.ROOT/'figures/lower_bounds.txt') if l[0] != '#'}
def table(**kw):
    f = make(ALL, **kw)
    T = {(g, h): f(g, h) for g in range(2, 11) for h in range(2, 11) if g + h <= 12}
    return T, (lambda g, h: min(T.get((g, h), INF), c.N1(g, h), c.N2(g, h)))
for name, kw in [('base', {}), ('H1_k23', dict(caps={(2, True): 4, (3, True): 6})), ('H1_all', dict(caps={(kk, True): 2*kk for kk in range(2, 12)})),
                 ('cap2T_4', dict(caps={(2, True): 4}))]:
    T, N = table(**kw); ok = B.mk_ok(N)
    fw = {p: max(B.bound(p, B.fwd, fl(p), ok), stored[p]) for p in R}
    bw = {p: max(B.bound(p, B.bwd, fl(p), ok), stored[p]) for p in R}
    raw_fw = {p: B.bound(p, B.fwd, fl(p), ok) for p in R}
    print(name, 'N:', {gh: N(*gh) for gh in [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]})
    print('  fwd == bwd:', fw == bw, [p for p in R if fw[p] != bw[p]])
    print('  orders where stored > own bound (max taken):', [p for p in R if stored[p] > raw_fw[p]][:20])
    d = [(p, stored[p], fw[p]) for p in R if fw[p] != stored[p]]
    print('  improved: %d orders, sum %d, first %s; p=42..48: %s; p=60,80,100: %s' % (len(d), sum(n - o for _, o, n in d), d[0] if d else '-',
          [fw[p] for p in range(42, 49)], [fw[60], fw[80], fw[100]]), flush=True)
    print('  max N over g+h<=6:', max(N(g, h) for g in range(2, 5) for h in range(2, 5) if g + h <= 6))
# value of single states: kappa = 2, no alpha and no beta later (free = bl = 0), X = 0 / 1, empty run
f = make(ALL, trace=True)
import count13
# reach best() through a fresh make: emulate by a pair whose start is irrelevant; use internal closure via make(trace) is not exposed,
# so rebuild the same recursion: count13.make returns only f(g,h). Instead read the worst sequences of (4,2) and (3,3).
for gh in [(2, 4), (3, 3), (3, 2), (4, 2)]: print('worst', gh, f(*gh))
fH = make(ALL, caps={(2, True): 4, (3, True): 6}, trace=True)
for gh in [(2, 4), (3, 3), (3, 2), (4, 2)]: print('worst with H1', gh, fH(*gh))
