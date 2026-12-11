"""vmodel.py: in the v0 model (vnodes.py), how often do two nodes y1 != y2 (both != 0) carry functionals that kill K9?
Random v0 in F_P^6 (coefficients of t..t^6).  python3 vmodel.py P N"""
import sys, random
import modtools as M
from vnodes import Q2, fspace, K9
from ustruct import span_dim
P, N = int(sys.argv[1]), int(sys.argv[2]); random.seed(1)
K = [x % P for x in K9]; stat = {}
for it in range(N):
    v0 = [random.randrange(P) for _ in range(6)]
    if v0[0] == 0: continue
    W = Q2(v0, P)
    if span_dim(W, P, 8) < 6: continue
    nod = [y for y in range(1, P) if fspace(W, y, P)]
    kk = [y for y in nod if fspace(W, y, P, K)]
    key = (len(nod), len(kk)); stat[key] = stat.get(key, 0) + 1
print('P=%d: (number of nonzero nodes in F_P, of them killing K9): count' % P, sorted(stat.items()))
