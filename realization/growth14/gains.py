"""gains.py: N(g,h) and stage bounds (orders 18..100) for hypothetical new rules, using growth13/count13.make and growth13/bounds13.
python3 -B gains.py NAME      (NAME from CANDS below; 'all' runs every candidate)"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/'growth13')); sys.path.insert(0, str(HERE.parent/'growth10'))
import count10 as c
from count13 import make, ALL
import bounds13 as B
INF = 10**9
R = range(18, 101); fl = lambda p: {9: 14, 10: 17} if p >= 20 else {9: 14}
PAIRS = [(2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]
def table(rows=None, caps=None):
    f = make(ALL, rows=rows, caps=caps)
    T = {(g, h): f(g, h) for g in range(2, 11) for h in range(2, 11) if g + h <= 12}
    return lambda g, h: min(T.get((g, h), INF), c.N1(g, h), c.N2(g, h))
stored = {int(l.split()[0]): int(l.split()[1]) for l in open(c.ROOT/'figures/lower_bounds.txt') if l[0] != '#'}
def bounds(N):
    ok = B.mk_ok(N); return {p: max(B.bound(p, B.fwd, fl(p), ok), stored[p]) for p in R}
CANDS = {'base': {}}
for cc in (15, 14, 13, 12, 11): CANDS['r24_%d' % cc] = dict(rows={(2, 4): cc})
for cc in (11, 10, 9, 8, 7): CANDS['r33_%d' % cc] = dict(rows={(3, 3): cc, (3, 4): cc, (3, 5): cc})   # three alpha, >= 3 beta, X = 0
for cc in (11, 10, 9, 8, 7): CANDS['r3any_%d' % cc] = dict(rows={(3, h): cc for h in range(0, 10)})   # three alpha, any beta
for c1, c2 in ((6, 4), (6, 3), (5, 3), (4, 2)): CANDS['cap2_%d_%d' % (c1, c2)] = dict(caps={(2, False): c1, (2, True): c2})
for cc in (9, 8): 
    for c1, c2 in ((6, 4), (5, 3)): CANDS['r3any_%d+cap2_%d_%d' % (cc, c1, c2)] = dict(rows={(3, h): cc for h in range(0, 10)}, caps={(2, False): c1, (2, True): c2})
for cc in (6, 5, 4): CANDS['cap2T_%d' % cc] = dict(caps={(2, True): cc})
for cc in (9, 8, 7): CANDS['cap2F_%d' % cc] = dict(caps={(2, False): cc})
for cc in (6, 5): CANDS['r3any_9+cap2T_%d' % cc] = dict(rows={(3, h): 9 for h in range(0, 10)}, caps={(2, True): cc})
CANDS['H1_all'] = dict(caps={(kk, True): 2*kk for kk in range(2, 12)})
CANDS['H1_k23'] = dict(caps={(2, True): 4, (3, True): 6})
if __name__ == '__main__':
    names = list(CANDS) if sys.argv[1] == 'all' else sys.argv[1:]
    N0 = table(); b0 = bounds(N0)
    for nm in names:
        N = table(**CANDS[nm]); b = bounds(N)
        diff = [(p, b0[p], b[p]) for p in R if b[p] != b0[p]]
        print('%-22s' % nm, ' '.join('N%d%d=%d' % (g, h, N(g, h)) for g, h in PAIRS),
              '| orders improved: %d, sum of gains %d, first %s, p=60:%d p=80:%d p=100:%d' % (len(diff), sum(n - o for _, o, n in diff), diff[0] if diff else '-', b[60], b[80], b[100]), flush=True)
