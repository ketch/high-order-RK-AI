"""seedq.py with every evaluation in multiple precision: the seed is projected onto the order conditions to 1e-38 before r t^2 is evaluated, so that the noise of double precision (relative residuals of about 1e-6) does not stop Newton's method.
python3 seedq2.py first.json seedfile out.txt random_seed [trials]      out.txt: a i j value, b i value (115 digits), y6 in the header"""
from seedq import *
import time
fl = lambda v: np.array([float(x) for x in v])
def basis(v):
    w = np.maximum(.1, abs(fl(v))); P, N, s, k = pinv(jac(fl(v))*w, 1e-11); return w[:, None]*P, N*w, k, s
def corr(v, P, tol, its=60):
    m0 = None
    for it in range(its):
        r = resid(v, True); m = max(map(abs, r))
        if m < tol: return v
        if m > 1e-1 or (m0 is not None and m > m0/2): return None
        m0 = m; s = mpf(10)**int(mp.floor(mp.log10(m))); d = P @ np.array([float(x/s) for x in r]); v = [x-s*mpf(float(y)) for x, y in zip(v, d)]
    return None
def ev(v, y6, ST):
    try: return Q(v, y6, ST)
    except (AssertionError, ValueError, ZeroDivisionError): return None
def deriv(v, y6, N, q, ST, h):
    G = np.zeros((3, len(N)+1))
    for i in range(len(N)+1):
        q2 = ev([x+h*mpf(float(y)) for x, y in zip(v, N[i])], y6, ST) if i < len(N) else ev(v, y6+h, ST)
        if q2 is None: return None
        G[:, i] = [float((x-y)/h) for x, y in zip(q2, q)]
    return G
if __name__ == '__main__':
    mp.mp.dps = 45; D = json.load(open(sys.argv[1])); rng = np.random.default_rng(int(sys.argv[4])); gen = lambda: stages8([mpf(x) for x in D['q']], mpf(D['s']), [mpf(t) for t in D['x']]); nt = int(sys.argv[5]) if len(sys.argv) > 5 else 30
    A, b = load(sys.argv[2], n); v0 = np.array([float(A[i][j]) for i, j in IDX]+[float(x) for x in b]); mp.mp.dps = 60; ST, df = gen(); mp.mp.dps = 45; print("defects of the first part", [mp.nstr(t, 2) for t in df]); base, N0, k0 = newt(v0); print("rank", k0, "family", len(N0)); sol = None; tol = mpf(10)**-38
    for trial in range(nt):
        v = base.copy(); N = N0; t0 = time.time()
        for w in range(int(rng.integers(0, 8))):
            x = newt(v+.25*(rng.normal(size=len(N)) @ N)/np.sqrt(len(N)))
            if x and x[2] == k0 and abs(x[0]).max() < 80: v, N = x[0], x[1]
        y6 = mpf(float(rng.uniform(-.4, 1.4))); v = [mpf(float(x)) for x in v]; P, N, k, _ = basis(v); v = corr(v, P, tol)
        if v is None: print("trial", trial, "no projection"); continue
        q = ev(v, y6, ST)
        if q is None: print("trial", trial, "no first part"); continue
        print("trial", trial, "max|a| %.1f y6 %.3f quad" % (abs(fl(v)).max(), y6), fl(q), flush=True); why = "iterations"; mu = 1e-2
        for it in range(60):
            P, N, k, s = basis(v)
            if k != k0: why = "rank %d" % k; break
            G = deriv(v, y6, N, q, ST, mpf(10)**-14)
            if G is None: why = "derivative"; break
            qs = float(max(map(abs, q))); sg = np.linalg.svd(G)[1]; gq = np.array([float(x/qs) for x in q]); ok = False
            for tr in range(14):
                st = -G.T @ np.linalg.solve(G @ G.T+mu*np.eye(3), gq)*qs; nm = abs(st).max()          # Levenberg-Marquardt in the tangent space
                if nm > 1: st = st/nm
                if nm*1. > 1e-6: x = newt(fl(v)+st[:-1] @ N); x = x[0] if x and x[2] == k0 else None; Px = basis([mpf(float(t)) for t in x])[0] if x is not None else None; x = corr([mpf(float(t)) for t in x], Px, tol) if x is not None else None
                else: x = corr([a+mpf(float(b)) for a, b in zip(v, st[:-1] @ N)], P, tol)
                y = y6+mpf(float(st[-1])); q2 = ev(x, y, ST) if x else None
                if q2 is not None and sum(t*t for t in q2) < sum(t*t for t in q)*mpf('.9999'): ok = True; mu = mu/8 if mu > 1e-14 else 0.; break
                mu = max(mu, 1e-8)*6
            if not ok: why = "no descent"; break
            v, y6, q = x, y, q2
            if max(map(abs, q)) < 1e-20: sol = (v, y6); why = "ZERO"; break
            if abs(fl(v)).max() > 1000: why = "large"; break
        print("   %s it %d y6 %.4f quad" % (why, it, y6), fl(q), "max|a| %.1f sv" % abs(fl(v)).max(), sg, "gap %.1e %.1e %.0f s" % (s[k0-1]/s[0], s[k0]/s[0] if len(s) > k0 else 0, time.time()-t0), flush=True)
        if sol: break
    if sol is None: print("NO ZERO"); sys.exit(1)
    v, y6 = sol; mp.mp.dps = 125; ST, df = gen(); print("defects", [mp.nstr(t, 2) for t in df]); tol = mpf(10)**-114
    for it in range(30):
        P, N, k, s = basis(v); v = corr(v, P, tol); q = Q(v, y6, ST); m = max(map(abs, q)); print("  refine", mp.nstr(m, 3), flush=True)
        if m < mpf(10)**-110: break
        if it == 0: GP = np.linalg.pinv(deriv(v, y6, N, q, ST, mpf(10)**-14)); N1 = N
        s = mpf(10)**int(mp.floor(mp.log10(m))); st = -GP @ np.array([float(x/s) for x in q]); v = [x+s*mpf(float(y)) for x, y in zip(v, st[:-1] @ N1)]; y6 += s*mpf(float(st[-1]))
    assert m < mpf(10)**-105
    with open(sys.argv[3], 'x') as f:
        f.write("# 13-stage method of order 9, live stages 1, 5..13, moved within its family (seedq2.py); start: %s\n# y6 %s\n" % (sys.argv[2].split('/')[-1], mp.nstr(y6, 118)))
        for (i, j), x in zip(IDX, v): f.write("a %d %d %s\n" % (i+1, j+1, mp.nstr(x, 118)))
        for i in range(n): f.write("b %d %s\n" % (i+1, mp.nstr(v[NA+i], 118)))
    print("WRITTEN")
