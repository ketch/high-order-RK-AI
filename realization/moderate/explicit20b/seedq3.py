"""Quadratic conditions r t^2 = 0 of the first part first8s.py as explicit functions of the seed data (b_i, c_i, t_i) and y6, in double precision (the coefficients of the rows depend only on the functionals, not on the seed).
Newton's method with Levenberg-Marquardt damping in the tangent space of the family of seeds; derivatives by complex steps.   python3 seedq3.py first.json seedfile out.jsonl random_seed seconds"""
from seedq import *
import time
import seedq
LVL = []
for k in range(1, 10): LVL.append([(t, k) for t in trees(k)])
GA = {}
for k in range(1, 10): GA[k] = [k*int(np.prod([GA[a][i] for a, i in t] or [1])) for t in trees(k)]
def jac_fast(v):
    """Jacobian of seedq.resid (same order of the rows), level by level for all trees and all complex steps at once"""
    m = len(v); V = np.repeat(v[None].astype(complex), m, 0); V[np.arange(m), np.arange(m)] += 1e-30j; A = np.zeros((m, n, n), complex); ii = np.array(IDX); A[:, ii[:, 0], ii[:, 1]] = V[:, :NA]; b = V[:, NA:]; c = A.sum(2); U = {}; R = []; At = A.transpose(0, 2, 1)
    for k in range(1, 10):
        X = np.ones((m, len(trees(k)), n), complex)
        for j, t in enumerate(trees(k)):
            for a, i in t: X[:, j] *= U[a][:, i]
        g = np.array(GA[k], float); r = np.einsum('mjs,ms->mj', X, b).imag/1e-30*g
        if k < 9: U[k] = X @ At
        for j in range(len(g)):
            R.append(r[:, j])
            if k in (2, 3): R += [((U[k][:, j, s]-c[:, s]**k/g[j]).imag/1e-30) for s in range(4, n)]
    E = np.zeros((m, 3)); E[[NA+1, NA+2, NA+3], [0, 1, 2]] = 1; return np.vstack([np.array(R), E.T])
seedq.jac = jac_fast
class Fast:
    def __init__(s, ST): s.ST = [(o, None if y is None else float(y), np.array([float(x) for x in f])) for o, y, f in ST]; s.fn0 = [(99, np.array([1.]+[0.]*9)), (9, np.ones(10))]+[(8-i, np.array([1./(d+i+1) for d in range(9-i)])) for i in range(9)]
    def __call__(s, b, c, t, y6, detail=False):
        """b, c, t: the 13 stages of the seed; returns the three relative values"""
        ty = np.result_type(b, c, t, np.asarray(y6)); C = np.zeros(19, ty); C[:13] = c; C[13] = 1; tt = np.zeros(19, ty); tt[:13] = t; fn = list(s.fn0); rows = [np.eye(19, dtype=ty)[0], np.eye(19, dtype=ty)[13]]+[np.concatenate([b*c**i, np.zeros(6, ty)]) for i in range(9)]; out = []; rel = []; det = []; n = 14; ts = (t[4:]**2).sum()/9
        for o, x, nu in s.ST:
            x = y6 if x is None else x; av = [k for k in range(len(fn)) if fn[k][0] >= o-1]; M = np.array([fn[k][1][:o] for k in av]).T; f = -(nu[1:o+1]-x*nu[:o]); w = 1/(np.abs(M).max(0)); y = w*np.linalg.lstsq(M*w, f, rcond=1e-12)[0]; mr = sum(y[i]*rows[k] for i, k in enumerate(av))
            m = np.zeros(19, ty); idx = [k for k in range(n) if abs(C[k]-x) > 1e-9]; m[idx] = mr[idx]/(C[idx]-x); z = nu[0]+m.sum(); T = (m @ tt)/z; C[n] = x; tt[n] = T; r = -m; r[n] = z; rows.append(r); fn.append((o, nu[:o+1])); n += 1
            if o == 8: g = r*tt**2; nn = np.sqrt((nu**2).sum()); S = (nu[0]*T**2+(m @ (tt-T)**2))/nn/ts; zz = z/nn; out.append(S*zz/np.sqrt(zz**2+1)); rel.append(g.sum()/np.abs(g).sum())          # bounded if a node of the seed tends to x (z tends to infinity)
            det.append((z, T, np.abs(mr[[k for k in range(n-1) if k not in idx]]).max() if len(idx) < n-1 else 0.))
        return (np.array(rel), det, C, tt, rows) if detail else np.array(out)
def data(v): A = np.zeros((n, n), v.dtype); A[tuple(np.array(IDX).T)] = v[:NA]; b = v[NA:].copy(); c = A.sum(1); t = A @ c**3-c**4/4; b[1:4] = 0; t[0] = 0; return b, c, t
def fq(F, v, y6, detail=False): return F(*data(v), y6, detail)
def load_first(f): D = json.load(open(f)); mp.mp.dps = 60; return stages8([mpf(x) for x in D['q']], mpf(D['s']), [mpf(t) for t in D['x']])
if __name__ == '__main__':
    ST, df = load_first(sys.argv[1]); F = Fast(ST); rng = np.random.default_rng(int(sys.argv[4])); A, b = load(sys.argv[2], n); v0 = np.array([float(A[i][j]) for i, j in IDX]+[float(x) for x in b]); base, N0, k0 = newt(v0); lim = float(sys.argv[5]); t0 = time.time()
    mp.mp.dps = 45; y = 0.37; print("rank", k0, "family", len(N0), "check: fast", fq(F, base, y, True)[0], "slow", qd(base, y, ST)); trial = -1; found = 0
    while time.time()-t0 < lim and found < 40:
        trial += 1; v = base.copy(); N = N0; t1 = time.time()
        for w in range(int(rng.integers(0, 8))):
            x = newt(v+.25*(rng.normal(size=len(N)) @ N)/np.sqrt(len(N)))
            if x and x[2] == k0 and abs(x[0]).max() < 80: v, N = x[0], x[1]
        y6 = float(rng.uniform(-.4, 1.4)); q = fq(F, v, y6); q0 = q; mu = 1e-2; why = "iterations"
        for it in range(150):
            G = np.array([fq(F, v+1e-30j*N[i], y6).imag/1e-30 for i in range(len(N))]+[fq(F, v+0j, y6+1e-30j).imag/1e-30]).T; ok = False
            if not np.isfinite(G).all(): why = "derivative"; break
            for tr in range(12):
                st = -G.T @ np.linalg.solve(G @ G.T+mu*np.eye(3), q); nm = abs(st).max(); st = st/max(1, nm); x = newt(v+st[:-1] @ N); q2 = fq(F, x[0], y6+st[-1]) if x and x[2] == k0 else None
                if q2 is not None and np.isfinite(q2).all() and (q2**2).sum() < (q**2).sum()*.9999: ok = True; mu = mu/8 if mu > 1e-13 else 0.; break
                mu = max(mu, 1e-8)*6
            if not ok: why = "no descent"; break
            v, N, y6, q = x[0], x[1], y6+st[-1], q2
            if abs(q).max() < 1e-10: why = "ZERO"; break
        q, det, C, tt, rows = fq(F, v, y6, True); C = C.real; nd = np.r_[C[0], C[4:]]; sep = min(abs(nd[i]-nd[j]) for i in range(len(nd)) for j in range(i) if not (i == 12 and j == 11)); sg = np.linalg.svd(G)[1]
        print("trial %d %s it %d y6 %.4f quad" % (trial, why, it, y6), q, "from", q0, "sep %.1e max|a| %.1f sv" % (sep, abs(v).max()), sg, "z", ["%.2g" % d[0] for d in det], "same node %.0e" % det[2][2], "t", np.round(tt[4:]/abs(tt[4:13]).max(), 3), "c", np.round(C[4:], 3), "b", np.round(v[NA:], 3), "%.0f s" % (time.time()-t1), flush=True)
        if why == "ZERO": found += 1; open(sys.argv[3], 'a').write(json.dumps(dict(first=sys.argv[1], y6=y6, v=list(v), sv=float(sg[2]), sep=float(sep), maxa=float(abs(v).max())))+"\n")
    print("END found", found)
