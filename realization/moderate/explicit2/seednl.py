"""Explicit methods of classical order Q with s stages in which every stage with nonzero weight has an error O(h^v).
Conditions: all trees through order Q; b_i = 0 for the stages 2..z0; for the stages i > z0 all trees through order v-1 at c_i^k/gamma.
Search in double precision (complex-step derivatives), then high precision on independent equations, all equations checked.
python3 seednl.py Q s v z0 nstarts seed out.jsonl"""
import sys; sys.dont_write_bytecode = True
import numpy as np, json, time
from real import trees
from seedlin import unpack

def residual_nl(v, s, Q, vv, z0):
    A, b = unpack(v, s); c = A.sum(-1); U = {}; g = {}; r = [b[..., i] for i in range(1, z0)]
    for k in range(1, Q + 1):
        U[k] = []; g[k] = []
        for t in trees(k):
            X = np.ones(c.shape, v.dtype); ga = k
            for a, i in t: X = X * U[a][i]; ga = ga * g[a][i]
            r.append((b * X).sum(-1) - 1 / ga); g[k].append(ga)
            if k < Q:
                u = (A @ X[..., None])[..., 0]; U[k].append(u)
                if 1 < k < vv: r += [u[..., i] - c[..., i] ** k / ga for i in range(z0, s)]
    return np.stack(r, -1)

def jac_nl(v, *a):
    n = len(v); V = np.tile(v.astype(complex), (n, 1)); V[np.arange(n), np.arange(n)] += 1e-30j; return residual_nl(V, *a).imag.T / 1e-30

def hp_nl(v, s, Q, vv, z0, tol=1e-9, verbose=True):
    from real import mp, mpf
    from scipy.linalg import qr
    ar = (s, Q, vv, z0); Jd = jac_nl(v, *ar); R = qr(Jd.T, pivoting=True, mode='r'); d = abs(np.diag(R[0])); rk = int((d > tol * d[0]).sum()); rows = sorted(R[1][:rk].tolist())
    if verbose: print("  rank", rk, "unknowns", len(v), "equations", len(Jd), "gap %.1e %.1e" % (d[rk - 1], d[rk] if rk < len(d) else 0))
    def unp(w):
        A = []; k = 0
        for i in range(s): A.append(w[k:k + i]); k += i
        return A, w[k:]
    def F(w):
        A, b = unp(w); c = [mp.fsum(r) for r in A]; U = {}; g = {}; r = [b[i] for i in range(1, z0)]
        for k in range(1, Q + 1):
            U[k] = []; g[k] = []
            for t in trees(k):
                X = [mpf(1)] * s; ga = k
                for a, i in t: X = [x * y for x, y in zip(X, U[a][i])]; ga *= g[a][i]
                r.append(mp.fdot(b, X) - mpf(1) / ga); g[k].append(ga)
                if k < Q:
                    u = [mp.fdot(a_, X[:len(a_)]) for a_ in A]; U[k].append(u)
                    if 1 < k < vv: r += [u[i] - c[i] ** k / ga for i in range(z0, s)]
        return r
    w = [mpf(float(x)) for x in v]; scale = np.linalg.norm(Jd[rows], axis=1)
    for it in range(400):
        r = F(w); big = max(abs(r[i]) for i in rows); allr = max(map(abs, r))
        if big < mpf(10) ** (-mp.mp.dps + 25): break
        if it % 5 == 0: Pi = np.linalg.pinv(jac_nl(np.array([float(x) for x in w]), *ar)[rows] / scale[:, None])
        rr = [r[i] / float(k) for i, k in zip(rows, scale)]; m = max(map(abs, rr)); st = Pi @ np.array([float(x / m) for x in rr]); w = [x - m * mpf(float(y)) for x, y in zip(w, st)]
    if verbose: print("  refinement: %d steps, all equations %s" % (it, mp.nstr(allr, 3)))
    assert allr < mpf(10) ** (-mp.mp.dps + 35), "dependent equations fail"
    return unp(w)

if __name__ == '__main__':
    from scipy.optimize import least_squares
    Q, s, vv, z0, ns, sd = map(int, sys.argv[1:7]); out = sys.argv[7]; rng = np.random.default_rng(sd); n = s * (s + 1) // 2; found = 0; best = []; t0 = time.time()
    for t in range(ns):
        c = np.sort(rng.uniform(0, 1, s)) if t % 2 else rng.uniform(0, 1, s); v = []
        for i in range(1, s): v += list(rng.normal(size=i) * .4 + c[i] / i)
        v = np.array(v + list(rng.normal(size=s) * .2 + 1 / s)); R = least_squares(residual_nl, v, jac_nl, args=(s, Q, vv, z0), method='lm', max_nfev=500, xtol=1e-15, ftol=1e-15, gtol=1e-15); f = np.abs(R.fun).max(); best.append(f)
        if f < 1e-12 and np.abs(R.x).max() < 100:
            found += 1; A, b = unpack(R.x, s); print("start", t, "sol %.1e" % f, "c", A.sum(1).round(4).tolist(), "b", b.round(4).tolist(), "max %.1f" % abs(R.x).max(), flush=True)
            open(out, 'a').write(json.dumps(dict(Q=Q, s=s, vv=vv, z0=z0, v=R.x.tolist())) + '\n')
            if found >= 20: break
        if t % 100 == 99: print(t + 1, "starts", found, "found, best", ' '.join('%.0e' % x for x in sorted(best)[:5]), "%.0fs" % (time.time() - t0), flush=True)
    print("done", t + 1, found)
