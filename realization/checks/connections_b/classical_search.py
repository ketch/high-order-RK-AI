"""Checker b (extra): least-squares search for CLASSICAL order p (all rooted trees of order <= p) with a
given depth profile (n_0 = 1, widths of levels 1..p-1), explicit, s stages.
Usage: python3 classical_search.py p widths starts seed timelimit"""
import sys, time, numpy as np
from scipy.optimize import least_squares
from counts import trees
import dsearch as d
p = int(sys.argv[1]); widths = [int(t) for t in sys.argv[2].split(',')]
starts, seed, tlim = int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
s, lev, pos = d.setup(p, widths); npos = len(pos); nx = npos + s
T = [t for n in range(1, p + 1) for t in trees(n)]
def size(t): return 1 + sum(size(ch) for ch in t)
def gamma(t):
    g = size(t)
    for ch in t: g *= gamma(ch)
    return g
G = np.array([1.0 / gamma(t) for t in T])
pi = np.array([i for i, j in pos]); pj = np.array([j for i, j in pos])
def res(x):
    A = np.zeros((s, s)); A[pi, pj] = x[:npos]; b = x[npos:]
    memo = {}
    def phi(t):
        if t in memo: return memo[t]
        v = np.ones(s)
        for ch in t: v = v * (A @ phi(ch))
        memo[t] = v; return v
    r = np.array([b @ phi(t) for t in T]) - G
    if len(r) < nx: r = np.concatenate([r, np.zeros(nx - len(r))])
    return r
rng = np.random.default_rng(seed); t0 = time.time(); best = []; nsol = 0; k = 0
while k < starts and time.time() - t0 < tlim:
    k += 1
    sol = least_squares(res, rng.normal(scale=0.5, size=nx), method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200 * nx)
    r = np.max(abs(res(sol.x))); big = np.max(abs(sol.x))
    nsol += (r < 1e-11 and big < 1e6); best.append((r, big))
    if r < 1e-11 and big < 1e6: np.save(f"classical_sol_p{p}_{'_'.join(map(str,widths))}_seed{seed}_{k}.npy", sol.x)
best.sort()
print(f"classical p={p} widths={widths} s={s} unknowns={nx} conditions={len(T)} starts={k} solved={nsol} best "
      + " ".join(f"[{r:.1e},max|x|={g:.1e}]" for r, g in best[:3]), flush=True)
