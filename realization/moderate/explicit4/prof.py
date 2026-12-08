"""Stage errors of a method at its live stages (weight not 0): v = least order with an error; profiles at h^v and h^(v+1).
python3 prof.py FILE STAGES [out]     out: one line per live stage: c b t ta1 ta2 ...  (t: h^v profile; ta: h^(v+1) profiles modulo t, ct)"""
import sys; sys.dont_write_bytecode = True
from info import *
mp.mp.dps = 80; n = int(sys.argv[2]); A, b = load(sys.argv[1], n); c = [mp.fsum(r) for r in A]; live = [i for i in range(n) if abs(b[i]) > mpf(10)**-30]; U = {}; g = {}; v = None; eps = mpf(10)**-40
print("live", [i+1 for i in live], "nodes", [mp.nstr(c[i], 5) for i in live])
for k in range(1, 10):
    U[k] = []; g[k] = []; E = []
    for t in trees(k):
        X = [mpf(1)]*n; ga = mpf(k)
        for a, i in t: X = [x*y for x, y in zip(X, U[a][i])]; ga *= g[a][i]
        u = [mp.fsum(r[j]*X[j] for j in range(len(r))) for r in A]; U[k].append(u); g[k].append(ga); E.append([u[s]-c[s]**k/ga for s in live])
    m = max(abs(x) for r in E for x in r); R, pv = rref(E, tol=eps)
    print("order", k, "trees", len(E), "largest error %s rank %d" % (mp.nstr(m, 3), len(pv)), "zero at", [live[j]+1 for j in range(len(live)) if max(abs(r[j]) for r in E) < eps])
    if v is None and m > eps:
        v = k; T = [R[i] for i in range(len(pv))]
    elif v is not None:
        B = [list(t) for t in T]+[[c[s]*x for s, x in zip(live, t)] for t in T]; r0 = len(rref(B, tol=eps)[1]); new = []
        E.sort(key=lambda r: -max(map(abs, r)))
        for r in E:
            if len(rref(B+new+[r], tol=eps)[1]) > r0+len(new): m = max(map(abs, r)); new.append([x/m for x in r])
        print("profiles at h^%d: %d; at h^%d modulo t, ct: %d" % (v, len(T), k, len(new))); break
mx = [max(map(abs, t)) for t in T]; T = [[x/m for x in t] for t, m in zip(T, mx)]
for t in T: print("b C^i t", [mp.nstr(mp.fsum(b[s]*c[s]**i*x for s, x in zip(live, t)), 2) for i in range(8)], "b C^i t^2", [mp.nstr(mp.fsum(b[s]*c[s]**i*x*x for s, x in zip(live, t)), 2) for i in range(4)])
if len(sys.argv) > 3:
    with open(sys.argv[3], 'x') as f:
        for j, s in enumerate(live): f.write(" ".join(mp.nstr(x, 75) for x in [c[s], b[s]]+[t[j] for t in T+new])+"\n")
