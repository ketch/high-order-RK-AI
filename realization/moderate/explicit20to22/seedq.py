"""Moves a 13-stage seed of order 9 (Moenius type, live stages 1, 5..13) within its family, and the node y6, until the three quadratic conditions r t^2 = 0 of first8s.py hold; then refines to high precision.
python3 seedq.py first.json seedfile out.txt random_seed      out.txt: a i j value, b i value (115 digits), y6 in the header"""
from first8s import *
import json, numpy as np
from real import trees
n = 13; IDX = [(i, j) for i in range(1, n) for j in range(i)]; NA = len(IDX)
TR = [(k, t) for k in range(1, 10) for t in trees(k)]
def resid(v, hp=False):
    """order conditions 1..9 (relative), b_2..b_4, stage conditions of orders 2, 3 at the live stages; v: array (float or complex) or list of mpf"""
    if hp: A = mp.matrix(n, n); rows = [[mpf(0)]*i for i in range(n)]
    else: A = np.zeros((n, n), dtype=v.dtype)
    if hp:
        for (i, j), x in zip(IDX, v): rows[i][j] = x
        b = list(v[NA:]); c = [mp.fsum(r) for r in rows]; app_ = lambda X: [mp.fsum(r[j]*X[j] for j in range(len(r))) for r in rows]; one = [mpf(1)]*n; mul = lambda X, Y: [x*y for x, y in zip(X, Y)]; dt = lambda X: mp.fdot(b, X)
    else:
        for (i, j), x in zip(IDX, v): A[i, j] = x
        b = v[NA:]; c = A.sum(1); app_ = lambda X: A @ X; one = np.ones(n, dtype=v.dtype); mul = lambda X, Y: X*Y; dt = lambda X: b @ X
    U = {}; g = {}; R = []
    for k in range(1, 10):
        U[k] = []; g[k] = []
        for t in trees(k):
            X = one; ga = k
            for a, i in t: X = mul(X, U[a][i]); ga *= g[a][i]
            R.append(dt(X)*ga-1); g[k].append(ga); u = app_(X) if k < 9 else None; U[k].append(u)
            if k in (2, 3): R += [u[s]-c[s]**k/ga for s in range(4, n)]
    R += [b[1], b[2], b[3]]; return R if hp else np.array(R)
def jac(v):
    J = np.zeros((len(resid(v)), len(v)))
    for j in range(len(v)): w = v.astype(complex); w[j] += 1e-30j; J[:, j] = resid(w).imag/1e-30
    return J
def unp(v): rows = [[mpf(0)]*i for i in range(n)]; [rows[i].__setitem__(j, x) for (i, j), x in zip(IDX, v)]; return rows, list(v[NA:])
def Q(v, y6, ST): S, _ = build_first8(unp(v), ST, y6); return quad(S)
def pinv(J, cut=1e-11): U, s, V = np.linalg.svd(J, full_matrices=True); k = int((s > cut*s[0]).sum()); return V[:k].T @ np.diag(1/s[:k]) @ U[:, :k].T, V[k:], s, k
import real
def newt(v, its=25):
    """Newton's method in double precision, relative changes of least norm; returns v, N (rows: basis of the tangent space), rank, or None"""
    for it in range(its):
        r = resid(v); m = abs(r).max()
        if not np.isfinite(m) or m > 10 or abs(v).max() > 300: return None
        w = np.maximum(.1, abs(v)); P, N, s, k = pinv(jac(v)*w, 1e-11)
        if m < 3e-13*max(1, abs(v).max()): return v, N*w, k
        d = w*(P @ r); v = v-d*min(1, .5/np.abs(d/w).max())
    return None
def qd(v, y6, ST):
    """quadratic conditions for a seed in double precision (scaled by arsinh), with loose tolerances"""
    T = real.TOL; real.TOL = globals()['TOL'] = lambda: mpf(10)**-9
    try: return np.array([float(x) for x in Q([mpf(float(x)) for x in v], mpf(float(y6)), ST)])
    except (AssertionError, ValueError, ZeroDivisionError): return None
    finally: real.TOL = globals()['TOL'] = T
if __name__ == '__main__':
    mp.mp.dps = 40; D = json.load(open(sys.argv[1])); rng = np.random.default_rng(int(sys.argv[4])); A, b = load(sys.argv[2], n); v = np.array([float(A[i][j]) for i, j in IDX]+[float(x) for x in b]); gen = lambda: stages8([mpf(x) for x in D['q']], mpf(D['s']), [mpf(t) for t in D['x']])
    mp.mp.dps = 60; ST, df = gen(); mp.mp.dps = 40; print("defects of the first part", [mp.nstr(t, 2) for t in df]); v, N0, k0 = newt(v); print("rank", k0, "family", len(N0)); sol = None; base = v
    for trial in range(40):
        v = base.copy(); N = N0
        for w in range(int(rng.integers(0, 8))):
            x = newt(v+.25*(rng.normal(size=len(N)) @ N)/np.sqrt(len(N)))
            if x and x[2] == k0 and abs(x[0]).max() < 80: v, N = x[0], x[1]
        y6 = float(rng.uniform(-.4, 1.4)); q = qd(v, y6, ST)
        if q is None: continue
        sc = np.ones(3); print("trial", trial, "max|a| %.1f y6 %.3f quad" % (abs(v).max(), y6), q, flush=True)
        for it in range(60):
            G = np.zeros((3, len(N)+1)); h = 1e-6
            for i in range(len(N)+1):
                q2 = qd(v+h*N[i], y6, ST) if i < len(N) else qd(v, y6+h, ST); G[:, i] = np.nan if q2 is None else (q2-q)/h
            if not np.isfinite(G).all(): break
            f = 1/sc; st = -np.linalg.pinv(G*f[:, None], 1e-9) @ (q*f); nm = abs(st).max(); la = min(1., .4/nm); done = False
            for tr in range(8):
                x = newt(v+la*(st[:-1] @ N)); q2 = qd(x[0], y6+la*st[-1], ST) if x and x[2] == k0 else None
                if q2 is not None and ((q2*f)**2).sum() < ((q*f)**2).sum()*(1-la/10): done = True; break
                la /= 3
            if not done: break
            v, N, y6, q = x[0], x[1], y6+la*st[-1], q2
            if abs(q*f).max() < 1e-8: sol = (v, N, y6, G); break
        print("   end it %d y6 %.4f relative" % (it, y6), q/sc, "max|a| %.1f" % abs(v).max(), flush=True)
        if sol and abs(v).max() < 200: break
        sol = None
    if sol is None: print("NO ZERO"); sys.exit(1)
    v, N, y6, G = sol; mp.mp.dps = 125; ST, df = gen(); print("defects", [mp.nstr(t, 2) for t in df]); v = [mpf(float(x)) for x in v]; y6 = mpf(float(y6)); vv = v; w = np.maximum(.1, abs(np.array([float(x) for x in v]))); P = w[:, None]*pinv(jac(np.array([float(x) for x in v]))*w, 1e-11)[0]
    def corr(v):
        for it in range(400):
            r = resid(v, True); m = max(map(abs, r))
            if m < mpf(10)**-114: return v
            assert m < 1e-3, "correction"; s = mpf(10)**int(mp.log10(m)); d = P @ np.array([float(x/s) for x in r]); v = [x-s*mpf(float(y)) for x, y in zip(v, d)]
        raise ValueError("no convergence %s" % mp.nstr(m, 3))
    v = corr(v); q = Q(v, y6, ST); h = mpf(10)**-40; G = np.zeros((3, len(N)+1))          # derivative for the final tangent basis N, in high precision (N itself is accurate to double precision only)
    for i in range(len(N)+1): q2 = Q(corr([x+h*mpf(float(y)) for x, y in zip(v, N[i])]), y6, ST) if i < len(N) else Q(v, y6+h, ST); G[:, i] = [float((x-y)/h) for x, y in zip(q2, q)]
    GP = np.linalg.pinv(G); print("singular values of the quadratic conditions", np.linalg.svd(G)[1], flush=True)
    for it in range(40):
        v = corr(v); q = Q(v, y6, ST); m = max(map(abs, q)); print("  refine", mp.nstr(m, 3), flush=True)
        if m < mpf(10)**-112: break
        s = mpf(10)**int(mp.log10(m)); st = -GP @ np.array([float(x/s) for x in q]); v = [x+s*mpf(float(y)) for x, y in zip(v, st[:-1] @ N)]; y6 += s*mpf(float(st[-1]))
    assert m < mpf(10)**-105
    with open(sys.argv[3], 'x') as f:
        f.write("# 13-stage method of order 9, live stages 1, 5..13, moved within its family (seedq.py); start: %s\n# y6 %s\n" % (sys.argv[2].split('/')[-1], mp.nstr(y6, 118)))
        for (i, j), x in zip(IDX, v): f.write("a %d %d %s\n" % (i+1, j+1, mp.nstr(x, 118)))
        for i in range(n): f.write("b %d %s\n" % (i+1, mp.nstr(v[NA+i], 118)))
    print("WRITTEN")
