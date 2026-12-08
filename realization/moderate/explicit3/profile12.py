"""h^5 errors of the stages of order-12 methods: matrix (trees of order 5) x (stages with weight != 0), its rank, and the profile t.   python3 profile12.py FILE [out]"""
import sys; sys.dont_write_bytecode = True
from info import *
mp.mp.dps = 100; A, b = load(sys.argv[1], 19); n = 19; c = [mp.fsum(r) for r in A]; live = [i for i in range(n) if abs(b[i]) > mpf(10)**-40]; U = {}; g = {}
for k in range(1, 6):
    U[k] = []; g[k] = []
    for t in trees(k):
        X = [mpf(1)]*n; ga = mpf(k)
        for a, i in t: X = [x*y for x, y in zip(X, U[a][i])]; ga *= g[a][i]
        U[k].append([mp.fsum(r[j]*X[j] for j in range(len(r))) for r in A]); g[k].append(ga)
    E = [[u[s]-c[s]**k/ga for s in live] for u, ga in zip(U[k], g[k])]; print("order", k, "largest error at live stages", mp.nstr(max(abs(x) for r in E for x in r), 3), "rank", len(rref(E, tol=mpf(10)**-60)[1]))
E.sort(key=lambda r: -max(map(abs, r))); m = max(E[0], key=abs); t = {s: x/m for s, x in zip(live, E[0])}
print("profile", {s+1: mp.nstr(x, 6) for s, x in t.items()})
print("b C^i t:", [mp.nstr(mp.fsum(b[s]*c[s]**i*t[s] for s in live), 3) for i in range(8)], "b C^i t^2:", [mp.nstr(mp.fsum(b[s]*c[s]**i*t[s]**2 for s in live), 3) for i in range(4)])
if len(sys.argv) > 2:
    with open(sys.argv[2], 'x') as f:
        for s in live: f.write("%s %s %s\n" % (mp.nstr(c[s], 90), mp.nstr(b[s], 90), mp.nstr(t[s], 90)))
