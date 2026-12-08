"""Seeds for linear problems: s stages, order Q for y' = M(t) y, i.e. b w(A,C) 1 = integral of w(J,t)1 for all words |w| <= Q-1.
Some nodes can be prescribed. Search in double precision (scipy, complex-step derivatives), then Newton's method in high
precision on a maximal set of independent equations; afterwards ALL equations are checked.
python3 seedlin.py Q s nstarts seed out.jsonl [stage=node ...]"""
import sys; sys.dont_write_bytecode = True
import numpy as np, json

def unpack(v, s):
    """v: (..., n) -> A (..., s, s), b (..., s)"""
    A = np.zeros(v.shape[:-1] + (s, s), v.dtype); k = 0
    for i in range(1, s): A[..., i, :i] = v[..., k:k + i]; k += i
    return A, v[..., k:]

def words_res(v, s, Q, nodes):
    A, b = unpack(v, s); c = A.sum(-1); L = [(np.ones(c.shape, v.dtype), 1.0)]; r = [b.sum(-1) - 1]
    for k in range(1, Q):
        M = []
        for x, g in L:
            if k > 1: M.append(((A @ x[..., None])[..., 0], g / k))
            M.append((c * x, g))
        L = M; r += [(b * x).sum(-1) - g / (k + 1) for x, g in L]
    r += [c[..., i - 1] - x for i, x in nodes]
    return np.stack(r, -1)

def jac(v, s, Q, nodes):
    n = len(v); V = np.tile(v.astype(complex), (n, 1)); V[np.arange(n), np.arange(n)] += 1e-30j
    return words_res(V, s, Q, nodes).imag.T / 1e-30

def hp_refine(v, s, Q, nodes, tol=1e-9, verbose=False):
    """nodes: (stage, mpf). Returns A, b as lists of mpf"""
    from real import mp, mpf, dot
    from scipy.linalg import qr
    dn = [(i, float(x)) for i, x in nodes]; Jd = jac(v, s, Q, dn); R = qr(Jd.T, pivoting=True, mode='r'); d = abs(np.diag(R[0])); rk = int((d > tol * d[0]).sum()); rows = sorted(R[1][:rk].tolist())
    if verbose: print("  rank", rk, "unknowns", len(v), "equations", len(Jd), "gap %.1e %.1e" % (d[rk - 1], d[rk] if rk < len(d) else 0))
    def unp(w):
        A = []; k = 0
        for i in range(s): A.append(w[k:k + i]); k += i
        return A, w[k:]
    def F(w):
        A, b = unp(w); c = [mp.fsum(r) for r in A]; L = [([mpf(1)] * s, mpf(1))]; r = [mp.fsum(b) - 1]
        for k in range(1, Q):
            M = []
            for x, g in L:
                if k > 1: M.append(([mp.fdot(r_, x[:len(r_)]) for r_ in A], g / k))
                M.append(([p * q for p, q in zip(c, x)], g))
            L = M; r += [mp.fdot(b, x) - g / (k + 1) for x, g in L]
        return r + [c[i - 1] - x for i, x in nodes]
    w = [mpf(float(x)) for x in v]; Jr = Jd[rows]; scale = np.linalg.norm(Jr, axis=1)
    for it in range(400):                                   # chord iteration with the double-precision pseudoinverse, refreshed every 5 steps
        r = F(w); big = max(abs(r[i]) for i in rows); allr = max(map(abs, r))
        if verbose and it % 10 == 0: print("   it", it, mp.nstr(big, 3), mp.nstr(allr, 3), flush=True)
        if big < mpf(10) ** (-mp.mp.dps + 25): break
        if it % 5 == 0: Pi = np.linalg.pinv(jac(np.array([float(x) for x in w]), s, Q, dn)[rows] / scale[:, None])
        rr = [r[i] / float(k) for i, k in zip(rows, scale)]; m = max(map(abs, rr)); rd = np.array([float(x / m) for x in rr]); st = Pi @ rd
        w = [x - m * mpf(float(y)) for x, y in zip(w, st)]
    assert allr < mpf(10) ** (-mp.mp.dps + 35), ("dependent equations fail", mp.nstr(allr, 5))
    return unp(w)

if __name__ == '__main__':
    from scipy.optimize import least_squares
    Q, s, ns, seed = map(int, sys.argv[1:5]); out = sys.argv[5]; nodes = [(int(a.split('=')[0]), float(a.split('=')[1])) for a in sys.argv[6:]]
    rng = np.random.default_rng(seed); n = s * (s - 1) // 2 + s; found = 0; best = []
    for t in range(ns):
        c = rng.uniform(0, 1, s); v = []
        for i in range(1, s): v += list(rng.normal(size=i) * .5 + c[i] / i)
        v = np.array(v + list(rng.normal(size=s) * .3 + 1 / s))
        R = least_squares(words_res, v, jac, args=(s, Q, nodes), method='trf', max_nfev=400, xtol=1e-15, ftol=1e-15, gtol=1e-15); f = np.abs(R.fun).max(); best.append(f)
        if f < 1e-12 and np.abs(R.x).max() < 60:
            found += 1; A, b = unpack(R.x, s); print("sol %.1e" % f, "c", A.sum(1).round(4).tolist(), "b", b.round(5).tolist(), "max %.1f" % abs(R.x).max(), flush=True)
            open(out, 'a').write(json.dumps(dict(Q=Q, s=s, nodes=nodes, v=R.x.tolist())) + '\n')
            if found >= 12: break
    print("starts", t + 1, "found", found, "best", ' '.join('%.1e' % x for x in sorted(best)[:8]))
