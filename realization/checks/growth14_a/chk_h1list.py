"""chk_h1list.py (checker A): full list of orders improved under H1 (caps kappa=2: 4, kappa=3: 6), with the bwd minimization,
in the format of growth14/logs/h1_bounds.log; and the control 'cap (2, no beta later) <= 7 changes nothing' (effective cap 7).
python3 -B chk_h1list.py ROOT"""
import sys
from pathlib import Path
ROOT = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(ROOT/'realization/growth13')); sys.path.insert(0, str(ROOT/'realization/growth10'))
import count10 as c
from count13 import make, ALL
import bounds13 as B
INF = 10**9; R = range(18, 101); fl = lambda p: {9: 14, 10: 17} if p >= 20 else {9: 14}
stored = {int(l.split()[0]): int(l.split()[1]) for l in open(c.ROOT/'figures/lower_bounds.txt') if l[0] != '#'}
def Nfun(**kw):
    f = make(ALL, **kw); T = {(g, h): f(g, h) for g in range(2, 11) for h in range(2, 11) if g + h <= 12}
    return T, (lambda g, h: min(T.get((g, h), INF), c.N1(g, h), c.N2(g, h)))
T0, N0 = Nfun()
T7, N7 = Nfun(caps={(2, True): 7})
print('cap (2, no beta later) <= 7: table of N unchanged for all g+h <= 12:', T7 == T0)
T6, N6 = Nfun(caps={(2, True): 6})
print('cap 6: pairs that change:', {gh: (T0[gh], T6[gh]) for gh in T0 if T0[gh] != T6[gh]})
TH, NH = Nfun(caps={(2, True): 4, (3, True): 6}); ok = B.mk_ok(NH)
new = {p: max(B.bound(p, B.bwd, fl(p), ok), stored[p]) for p in R}
print('H1 (bwd): ' + ', '.join('%d: %d -> %d' % (p, stored[p], new[p]) for p in R if new[p] != stored[p]))
