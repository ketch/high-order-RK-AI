"""Order 20 with 49 stages: continuation from the admissible solutions with 50 stages (NOTES.md, Section 7).
With 50 stages (I = 6) the unknowns are v = a, d, x1..x6, s1..s5, h, zeta, c0, c1, and three marks divided by a: 20 unknowns, 13 equations.
If 1 - d x6 = a W, then psi p_5 for the five marks is psi for the five marks and aW, and the 13 equations are those with I = 5.
The four nonzero marks move linearly to interior nodes of the 11-point Lobatto rule and 1 - d x6 to a possible extra mark aW (search49.py).
python3 contin49.py npaths seed out.jsonl"""
from search49 import *
N50 = 20; LOB = lobatto(11)

@numba.njit(cache=False)
def full(v, g, q, U0, mk0):
    """13 equations and the five constraints: the marks a, a*mk and 1 - d x6 equal g"""
    r = np.empty(18); r[:13] = res(v, 8, q, U0, mk0, 0, 6, 3); r[13] = v[0] - g[0]
    for k in range(3): r[14 + k] = v[0] * v[17 + k] - g[1 + k]
    r[17] = 1 - v[1] * v[7] - g[4]; return r

@numba.njit(cache=False)
def corr(v, g, q, U0, mk0, itmax):
    """Newton's method with steps of least norm; rows scaled. Returns v, residual, size of the total step, smallest pivot measure"""
    tot = 0.0; f = 1e9
    for it in range(itmax):
        r = full(v, g, q, U0, mk0); Jm = np.empty((18, N50))
        for k in range(N50): dv = 1e-7 * max(1.0, abs(v[k])); w = v.copy(); w[k] += dv; Jm[:, k] = (full(w, g, q, U0, mk0) - r) / dv
        if not np.isfinite(Jm).all(): return v, 1e9, 1e9
        for i in range(18): s = np.sqrt((Jm[i] ** 2).sum()) + 1e-300; Jm[i] /= s; r[i] /= s
        f = np.abs(r).max()
        Q, R_ = np.linalg.qr(Jm.T.copy()); y = np.empty(18)                           # J = R^T Q^T, step = -Q R^-T r
        for i in range(18):
            if abs(R_[i, i]) < 1e-13: return v, 1e9, 1e9
            y[i] = (r[i] - (R_[:i, i] * y[:i]).sum()) / R_[i, i]
        st = -(Q.copy() @ y); a = np.max(np.abs(st)); tot += a
        if a > 0.3: return v, 1e9, 1e9
        v = v + st
        if a < 1e-6: return v, a, tot                              # converged: the next step would be of the order of the rounding errors
    return v, 1e9, tot

def path(v, g1, q, U0, mk0, hmin=1e-5):
    g0 = np.array([v[0], *(v[0] * v[17:20]), 1 - v[1] * v[7]]); lam = 0.0; h = 0.02; prev = None; n = 0
    while lam < 1:
        l1 = min(1.0, lam + h); guess = v if prev is None else v + (v - prev[0]) * (l1 - lam) / (lam - prev[1]); w, f, t = corr(guess, g0 + l1 * (g1 - g0), q, U0, mk0, 7); n += 1
        if f < 1e-6 and t < 0.1 and np.abs(w).max() < 60:
            prev = (v, lam); v = w; lam = l1
            if t < 0.01: h = min(h * 1.6, .1)
        else:
            h *= 0.4
            if h < hmin: return None, lam, n
    return v, 1.0, n

if __name__ == '__main__':
    npth, seed = int(sys.argv[1]), int(sys.argv[2]); out = sys.argv[3]; rng = np.random.default_rng(seed); q, U0 = setup(8); mk0 = np.zeros(3); st = []
    for l in open('data/cand20.jsonl'):
        c = json.loads(l); v = np.array(c['v'] + c['mk']); assert len(v) == N50; nd = np.concatenate([[0, 1], v[2:13]])
        if min(abs(nd[i] - nd[j]) for i in range(13) for j in range(i)) > 1e-5: st.append(v)
    print(len(st), "admissible starting points; Lobatto nodes", LOB.round(4).tolist(), flush=True); ok = k = 0; far = []
    for v in st:
        g = np.array([v[0], *(v[0] * v[17:20]), 1 - v[1] * v[7]]); Jm = np.array([(full(v + 1e-6 * np.eye(N50)[i], g, q, U0, mk0) - full(v - 1e-6 * np.eye(N50)[i], g, q, U0, mk0)) / 2e-6 for i in range(N50)]).T; Jm /= np.linalg.norm(Jm, axis=1)[:, None]; print('  singular values of the scaled Jacobian', ' '.join('%.0e' % x for x in np.linalg.svd(Jm)[1]), 'corrector', corr(v, g, q, U0, mk0, 7)[1:])
    ok = k = 0; far = []; why = {}; t0 = time.time()
    for t in range(npth):
        v = st[rng.integers(len(st))].copy(); m = v[0] * np.concatenate([[1], v[17:20]]); order = np.argsort(np.argsort(m)); L = np.sort(rng.permutation(9)[:4]); tg = LOB[L][order]
        role = rng.permutation(4); a, vv, b, c = tg[role]; _, W = w_candidates(vv / a, b / a, c / a); W = [a * x for x in W if -1 < a * x < 2]                          # roles of the marks in the first part
        if not W: continue
        W.sort(key=lambda x: abs(x - (1 - v[1] * v[7]))); w = W[0] if rng.random() < .6 else W[rng.integers(len(W))]; v1, lam, n = path(v, np.array([*tg, w]), q, U0, mk0); far.append(lam)
        if v1 is not None:
            ok += 1; nd = np.concatenate([[0, 1], v1[2:7], v1[8:13]]); M = np.array([0, *tg, w]); D = min(abs(nd[i] - nd[j]) for i in range(len(nd)) for j in range(i)); Z = min(abs(1 - v1[1] * x - y) for x in nd[1:] for y in M); DW = min(abs(w - y) for y in M[:5]); f = np.abs(res(v1, 8, q, U0, mk0, 0, 6, 3)).max()
            key = 'equal nodes' if D < 1e-6 else 'node on a mark' if Z < 1e-6 else 'W on a mark' if DW < 1e-5 else ''
            if key: why[key] = why.get(key, 0) + 1; continue
            k += 1; print("sol %.0e dist %.5f nodes-marks %.5f W-marks %.4f" % (f, D, Z, DW), "a,av,ab,ac,aW", [round(float(x), 5) for x in (a, vv, b, c, w)], "d %.5f" % v1[1], "chain", v1[2:7].round(4).tolist(), "s", v1[8:13].round(4).tolist(), "max %.1f" % np.abs(v1).max(), flush=True)
            vv49 = np.concatenate([[a], v1[1:7], v1[8:17]]); open(out, 'a').write(json.dumps(dict(e=8, K=9, I=5, br=0, mk=[vv / a, b / a, c / a, w / a], v=vv49.tolist(), f=f, dist=D, dm=Z)) + '\n')
        if (t + 1) % 100 == 0: print(t + 1, "paths, finished", ok, "admissible", k, why, "median progress %.2f" % np.median(far), "%.0fs" % (time.time() - t0), flush=True)
    print("done; finished", ok, "admissible", k, why)
