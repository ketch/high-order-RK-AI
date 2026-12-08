"""Random walk in the families of 13-stage seeds of order 9 (live stages 1, 5..13). Stores every accepted seed.   python3 pool.py seedfile out.npy random_seed seconds [max|a|]"""
from seedq3 import *
A, b = load(sys.argv[2-1], n); v = np.array([float(A[i][j]) for i, j in IDX]+[float(x) for x in b]); rng = np.random.default_rng(int(sys.argv[3])); lim = float(sys.argv[4]); mx = float(sys.argv[5]) if len(sys.argv) > 5 else 40.
x = newt(v); assert x, "no projection"; v, N, k0 = x; print("rank", k0, "family", len(N), "max|a| %.1f" % abs(v).max(), "c", np.round(data(v)[1], 4), flush=True); t0 = time.time(); P = []; tr = 0; h = .5; nx = 60
while time.time()-t0 < lim:
    tr += 1; x = newt(v+h*(rng.normal(size=len(N)) @ N)/np.sqrt(len(N)), 15)
    if x and x[2] == k0 and abs(x[0]).max() < max(mx, abs(v).max()*.999): v, N = x[0], x[1]; P.append(v); h = min(2, h*1.15)
    else: h = max(.05, h*.85)
    if time.time()-t0 > nx: nx += 120; np.save(sys.argv[2], np.array(P)); c = np.array([data(u)[1] for u in P]); print("%d tries, %d seeds, step %.2f, range of c" % (tr, len(P), h), np.round(np.ptp(c, 0), 2), flush=True)
np.save(sys.argv[2], np.array(P)); print("END", tr, len(P))
