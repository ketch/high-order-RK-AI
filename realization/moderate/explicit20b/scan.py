"""Zeros of the quadratic conditions from the best members of a pool of seeds (pool.py).   python3 scan.py first.json out.jsonl seconds random_seed pool1.npy pool2.npy ..."""
from seedq3 import *
def batch(F, b, c, t, y6):
    """Fast.__call__ for arrays b, c, t of shape (S, 13) and one y6; returns the scaled values, shape (S, 3), and the smallest |z|/norm"""
    S = len(b); C = np.zeros((S, 19)); C[:, :13] = c; C[:, 13] = 1; tt = np.zeros((S, 19)); tt[:, :13] = t; e = lambda k: np.broadcast_to(np.eye(19)[k], (S, 19)); fn = list(F.fn0); rows = [e(0), e(13)]+[np.hstack([b*c**i, np.zeros((S, 6))]) for i in range(9)]; out = []; n = 14; ts = (t[:, 4:]**2).sum(1)/9; mz = np.full(S, np.inf)
    for o, x, nu in F.ST:
        x = y6 if x is None else x; av = [k for k in range(len(fn)) if fn[k][0] >= o-1]; M = np.array([fn[k][1][:o] for k in av]).T; f = -(nu[1:o+1]-x*nu[:o]); w = 1/np.abs(M).max(0); y = w*np.linalg.lstsq(M*w, f, rcond=1e-12)[0]; mr = sum(y[i]*rows[k] for i, k in enumerate(av))
        dx = C-x; dx[:, n:] = np.inf; dx[np.abs(dx) < 1e-9] = np.inf; m = mr/dx; z = nu[0]+m.sum(1); T = (m*tt).sum(1)/z; C[:, n] = x; nn = np.sqrt((nu**2).sum()); mz = np.minimum(mz, abs(z)/nn)
        if o == 8: zz = z/nn; out.append((nu[0]*T**2+(m*(tt-T[:, None])**2).sum(1))/nn/ts*zz/np.sqrt(zz**2+1))
        tt[:, n] = T; r = -m; r[:, n] = z; rows.append(r); fn.append((o, nu[:o+1])); n += 1
    return np.array(out).T, mz
def solve_q(F, v, y6, k0=83, its=80, mx=80.):
    x = newt(v); v, N, _ = x; q = fq(F, v, y6); mu = 1e-3; why = "iterations"; h = []
    for it in range(its):
        G = np.array([fq(F, v+1e-30j*N[i], y6).imag/1e-30 for i in range(len(N))]+[fq(F, v+0j, y6+1e-30j).imag/1e-30]).T; ok = False
        if not np.isfinite(G).all(): why = "derivative"; break
        D = 1/np.maximum(np.linalg.norm(G, axis=1), 1e-12)          # equilibrated equations
        for tr in range(12):
            GG = D[:, None]*G; st = -GG.T @ np.linalg.solve(GG @ GG.T+mu*np.eye(3), D*q); nm = abs(st).max(); st = st/max(1, nm); x = newt(v+st[:-1] @ N, 12); q2 = fq(F, x[0], y6+st[-1]) if x and x[2] == k0 and abs(x[0]).max() < mx and abs(y6+st[-1]-.5) < 1.5 else None
            if q2 is not None and np.isfinite(q2).all() and ((D*q2)**2).sum() < ((D*q)**2).sum()*.999: ok = True; mu = mu/8 if mu > 1e-13 else 0.; break
            mu = max(mu, 1e-8)*6
        if not ok: why = "no descent"; break
        v, N, y6, q = x[0], x[1], y6+st[-1], q2; h.append(abs(q).max())
        if abs(q).max() < 1e-11: why = "ZERO"; break
        if it > 25 and h[-1] > .5*h[-20]: why = "slow"; break
    return why, it, v, y6, q, G
if __name__ == '__main__':
    ST, df = load_first(sys.argv[1]); F = Fast(ST); lim = float(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4])); V = np.vstack([np.load(f) for f in sys.argv[5:]]); V = V[abs(V).max(1) < 60]; X = [data(v) for v in V]; b, c, t = [np.array([x[i] for x in X]) for i in range(3)]; t0 = time.time(); L = []; nd = [float(s[1]) for s in ST[1:]]; print("nodes of S7, T, H1, H2", nd, "pool", len(V))
    v = V[0]; print("check", batch(F, b[:1], c[:1], t[:1], .37)[0], fq(F, v, .37))
    for y6 in np.r_[-.5:1.5:81j]+.0123:
        if min(abs(y6-x) for x in nd+[0, 1]) < .01: continue
        q, mz = batch(F, b, c, t, y6); L.append(np.c_[np.sqrt((q**2).sum(1)), np.full(len(q), y6), np.arange(len(q)), q])
    L = np.vstack(L); L = L[np.isfinite(L[:, 0])]; print("signs of the three values (fractions positive)", (L[:, 3:] > 0).mean(0), "median size", np.median(abs(L[:, 3:]), 0)); L = L[np.argsort(L[:, 0])]; used = {}; found = 0; k = 0; print("best", L[:5, :3], flush=True)
    for nrm, y6, i, *q0 in L:
        i = int(i)
        if time.time()-t0 > lim or found >= 12: break
        if used.get(i//5, 0) >= 2: continue
        used[i//5] = used.get(i//5, 0)+1; k += 1; t1 = time.time(); why, it, v, y, q, G = solve_q(F, V[i], y6); rel, det, C, tt, rows = fq(F, v, y, True); C = C.real; sg = np.linalg.svd(G)[1]; sep = min(abs(C[j]-x) for j in [0]+list(range(4, 14)) for x in [y]+nd); ns = min(abs(y-x) for x in nd)
        print("start %d (seed %d, y6 %.3f, norm %.2e): %s it %d y6 %.4f max %.1e rel %s max|a| %.1f sv %s sep %.1e %.1e z %s c %s b %s t %s %.0f s" % (k, i, y6, nrm, why, it, y, abs(q).max(), np.array2string(abs(rel), precision=1), abs(v).max(), np.array2string(sg, precision=1), sep, ns, ["%.2g" % d[0] for d in det], np.round(C[4:13], 3).tolist(), np.round(v[NA:], 3).tolist(), np.round(tt[4:]/abs(tt[4:13]).max(), 3).tolist(), time.time()-t1), flush=True)
        if why == "ZERO": found += 1; h = open(sys.argv[2], 'a'); h.write(json.dumps(dict(first=sys.argv[1], y6=y, v=list(v), sv=float(sg[2]), sep=float(sep), maxa=float(abs(v).max())))+"\n"); h.close()
    print("END starts", k, "found", found)
