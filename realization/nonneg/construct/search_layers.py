"""Search over layer vectors for the reduced system of NOTES Section 4 (unknowns = squares, so nonnegative).

usage: python3 search_layers.py s p seconds seed out.jsonl [c1fixed]
Levenberg-Marquardt from random starts; layer vectors are drawn at random and by mutation of the best ones so far.
"""
import sys, time, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import nnls
from reduced import Reduced
from layers import lmin
MAXIT = int(os.environ.get("NN_MAXIT", 4000)); STALL = int(os.environ.get("NN_STALL", 60))
def lm(F, z, maxit, tol=1e-13):
    r, J = F(z); f = r @ r; mu = None; nu = 2.; stall = 0; under = J.shape[0] < J.shape[1]; f0 = f
    for it in range(maxit):
        G = J @ J.T if under else J.T @ J; g = J.T @ r; dg = G.diagonal().max()
        if mu is None: mu = 1e-3 * dg
        while True:
            H = G.copy(); H[np.diag_indices(len(H))] += mu
            dz = -J.T @ np.linalg.solve(H, r) if under else -np.linalg.solve(H, g)
            rn, Jn = F(z + dz); fn = rn @ rn
            if fn < f:
                Jd = J @ dz; pred = -2 * (dz @ g) - Jd @ Jd
                rho = min(2., (f - fn) / max(pred, 1e-300)); mu *= max(0.2, 1 - (2 * rho - 1) ** 3); nu = 2.; break
            mu *= nu; nu *= 2
            if mu > 1e15 * (1 + dg) or not np.isfinite(mu): return z, r
        stall = stall + 1 if fn > f * (1 - 3e-4) else 0
        z, r, J, f = z + dz, rn, Jn, fn
        if np.abs(r).max() < tol or stall > STALL or np.abs(z).max() > 4: return z, r
        if it == 60 and f > 1e-2: return z, r
    return z, r
class Solver:
    def __init__(S, s, p, L, extra={}):
        S.R = Reduced(s, p, L, extra); S.fr = S.R.free; S.s = s; S.nn = False
        S.groups = [(i, [k for k, q in enumerate(S.fr) if i*(i-1)//2 <= q < i*(i+1)//2]) for i in range(1, s)]
        S.gb = [k for k, q in enumerate(S.fr) if q >= S.R.m]
    def start(S, rng):
        c = np.zeros(S.s); c[1:] = rng.uniform(0, 1, S.s - 1) ** rng.uniform(.7, 1.6)
        if rng.random() < .7: c = np.sort(c)
        y = np.zeros(len(S.fr))
        for i, g in S.groups: w = rng.exponential(size=len(g)); y[g] = w * c[i] / w.sum()
        w = rng.exponential(size=len(S.gb)); y[S.gb] = w / w.sum()
        return np.sqrt(y)
    def start_nnls(S, rng):
        """nodes at random; every row a nonnegative least-squares fit of the moments; b a fit of the conditions (T)"""
        s, p, R = S.s, S.R.p, S.R; D = max(R.L.values()); c = np.zeros(s); nz = sum(v == D for v in R.L.values())
        c[1:] = rng.uniform(0.02, 1, s - 1) ** rng.uniform(.8, 1.6)
        c[1 + nz:] = np.where(rng.random(s - 1 - nz) < .8, np.sort(c[1 + nz:]), c[1 + nz:])
        A = np.zeros((s, s)); reg = 10 ** rng.uniform(-3, -1); x = np.zeros(R.n)
        for i, g in S.groups:
            cols = np.array([S.fr[k] - i * (i - 1) // 2 for k in g]); q = R.q[i + 1] + 1 + int(rng.integers(0, 2)); t = c[cols] / c[i]
            M = np.vstack([np.array([t ** k * (k + 1) for k in range(q)]), reg * np.eye(len(cols))]); w = rng.exponential(size=len(cols)); w /= w.sum()
            a = nnls(M, np.r_[np.ones(q), reg * w])[0] + 1e-4 * w; a *= c[i] / a.sum(); A[i, cols] = a; x[S.fr[g]] = a
        bc = S.fr[S.gb] - R.m; x[R.m:] = 1.0 / s; J = R(x)[1][:R.nT][:, R.m + bc]
        x[R.m:] = 0; x[R.m + bc] = nnls(np.vstack([J, reg * np.eye(len(bc))]), np.r_[np.ones(R.nT), np.zeros(len(bc))])[0] + 1e-4 * rng.random(len(bc))
        return np.sqrt(x[S.fr])
    def F(S, z):
        x = np.zeros(S.R.n); x[S.fr] = z * z; r, J = S.R(x); return r.copy(), J[:, S.fr] * (2 * z)
    def run(S, rng, maxit=MAXIT):
        z, r = lm(S.F, S.start_nnls(rng) if S.nn else S.start(rng), maxit); x = np.zeros(S.R.n); x[S.fr] = z * z; return np.abs(r).max(), x
def randL(rng, s, p, lm_):
    D = p - 4; cuts = np.sort(rng.uniform(1, s + .5, D)); L = []
    for i in range(2, s + 1):
        b = int((cuts >= i).sum()) + (int(rng.integers(-1, 2)) if rng.random() < .2 else 0)
        L.append(min(D, max(lm_[i], b)))
    L[-1] = 0; return tuple(L)
def mutate(rng, L, p, lm_):
    L = list(L); D = p - 4
    for _ in range(rng.integers(1, 3)):
        k = rng.integers(0, len(L) - 1)
        if rng.random() < .6: L[k] = min(D, max(lm_[k + 2], L[k] + int(rng.choice([-1, 1]))))
        else:
            j = rng.integers(0, len(L) - 1); L[k], L[j] = L[j], L[k]
    return tuple(max(lm_[i + 2], v) for i, v in enumerate(L))
if __name__ == "__main__":
    s, p = int(sys.argv[1]), int(sys.argv[2]); T = float(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4])); out = open(sys.argv[5], 'a')
    lm_ = {i: min(p - 4, lmin(i, p)) for i in range(2, s + 1)}; assert lm_[s] == 0
    pool = {}; n = ok = 0; t0 = time.time(); cache = {}
    while time.time() - t0 < T:
        if len(pool) < 40 or rng.random() < .25: L = randL(rng, s, p, lm_)
        else:
            top = sorted(pool, key=lambda k: pool[k][0])[:25]; L = top[min(int(rng.exponential(6)), len(top) - 1)]
            if rng.random() < .6: L = mutate(rng, L, p, lm_)
        if sum(v == 0 for v in L) < (p - 1) // 2: continue
        if L not in cache:
            if len(cache) > 300: cache.clear()
            cache[L] = Solver(s, p, L)
        S = cache[L]
        for _ in range(4):
            r, x = S.run(rng); n += 1
            q = pool.get(L, (9., 0, 0)); pool[L] = (min(q[0], max(r, 1e-13)), q[1] + 1, q[2] + (r < 1e-11))
            if r < 1e-11:
                ok += 1; out.write(json.dumps(dict(s=s, p=p, L=[int(v) for v in L], r=r, x=list(x))) + '\n'); out.flush()
    print('s', s, 'p', p, 'starts', n, 'successes', ok)
    for k in sorted(pool, key=lambda k: pool[k][0])[:10]: print(tuple(int(v) for v in k), pool[k])
