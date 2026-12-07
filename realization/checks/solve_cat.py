"""Find points of Cat_m(p,s) by Levenberg-Marquardt (scipy) and refine them by chord Gauss-Newton with mpmath residuals.
usage: python3 solve_cat.py p s nwant seed out_prefix   -> files out_prefix_{i}.txt (one number per line, 80 digits)
Also provides refine(A,b,p) used by check_methods.py for the stored float64 methods."""
import sys
import numpy as np, mpmath as mp
from scipy.optimize import least_squares
from fractions import Fraction
from lib import *


def resjac(x, p, s, jac=True):
    n = s * (s - 1) // 2; N = n + s
    A = np.zeros((s, s)); I, J = np.tril_indices(s, -1); A[I, J] = x[:n]; b = x[n:]
    c = A.sum(1); dc = np.zeros((s, N)); dc[I, np.arange(n)] = 1
    lev = [(np.ones(s), np.zeros((s, N)), 1.0)]; R = []; G = []
    for k in range(p):
        for v, d, l in lev:
            # relative residual: (k+1)/l * b.v - 1
            R.append((k + 1) / l * (b @ v) - 1)
            if jac:
                g = b @ d; g[n:] += v; G.append(g * (k + 1) / l)
        if k == p - 1: break
        if k == 0: lev = [(c, dc, 1.0)]; continue
        new = []
        for v, d, l in lev:
            dA = A @ d; dA[I, np.arange(n)] += v[J]
            new.append((A @ v, dA, l / (k + 1))); new.append((c * v, c[:, None] * d + v[:, None] * dc, l))
        lev = new
    return np.array(R), (np.array(G) if jac else None)


def resmp(x, p, s):
    A, b = tri(x, s); T = Tab(MP(0), A, b); out = []
    for k, lv in enumerate(T.words(p - 1)):
        for v, l in lv: out.append((k + 1) / l * T.dot(b, v) - 1)
    return out


def refine(A, b, p, target, rtol=1e-9, itmax=200, verbose=False):
    """chord Gauss-Newton on the caterpillar conditions: float64 pseudo-inverse, mpmath residual. Fails if it does not converge."""
    s = len(A); x = [mp.mpf(A[i][j]) for i in range(s) for j in range(i)] + [mp.mpf(t) for t in b]
    _, G = resjac(np.array([float(t) for t in x]), p, s)
    U, S, Vt = np.linalg.svd(G, full_matrices=False); r = int((S > rtol * S[0]).sum())
    gap = (S[r - 1] / S[0], (S[r] / S[0] if r < len(S) else 0.0))
    Pi = (Vt[:r].T / S[:r]) @ U[:, :r].T
    x0 = list(x)
    for it in range(itmax):
        R = resmp(x, p, s); m = max(abs(t) for t in R)
        if verbose: print(it, mp.nstr(m, 3))
        if m < target:
            return tri(x, s), m, r, gap, max(abs(a - b) for a, b in zip(x, x0))
        sc = mp.mpf(2) ** int(mp.floor(mp.log(m, 2)))
        d = Pi @ np.array([float(t / sc) for t in R]); x = [t - sc * mp.mpf(float(e)) for t, e in zip(x, d)]
    raise RuntimeError(f'refine did not converge: residual {mp.nstr(m,3)}')


if __name__ == '__main__':
    p, s, nw, seed = map(int, sys.argv[1:5]); pre = sys.argv[5]
    rng = np.random.default_rng(seed); n = s * (s - 1) // 2; found = tries = 0; mp.mp.dps = 100
    while found < nw:
        tries += 1; c = np.concatenate([[0], rng.uniform(0, 1, s - 1)]); A = np.tril(rng.normal(0, .5, (s, s)), -1)
        A[:, 0] += c - A.sum(1); A[0, 0] = 0; x0 = np.concatenate([A[np.tril_indices(s, -1)], rng.dirichlet(np.ones(s))])
        pad = max(0, n + s - 2 ** (p - 1))  # MINPACK needs at least as many residuals as unknowns: append zeros
        r = least_squares(lambda x: np.concatenate([resjac(x, p, s, False)[0], np.zeros(pad)]), x0,
                          jac=lambda x: np.vstack([resjac(x, p, s)[1], np.zeros((pad, n + s))]), method='lm', max_nfev=600, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        m = np.abs(r.fun).max()
        if m > 1e-10 or np.abs(r.x).max() > 100: continue
        A, b = tri(list(map(float, r.x)), s)
        try: (A, b), res, rk, gap, dx = refine(A, b, p, mp.mpf('1e-85'))
        except RuntimeError as e: print('start', tries, e); continue
        with open(f'{pre}_{found}.txt', 'w') as f:
            f.write(f'# Cat({p},{s}) point, seed {seed}, start {tries}; relative residual {mp.nstr(res,3)}; Jacobian rank {rk}, relative singular values around the cut {gap[0]:.2e} {gap[1]:.2e}\n')
            for t in [A[i][j] for i in range(s) for j in range(i)] + list(b): f.write(mp.nstr(t, 90) + '\n')
        print('found', found, 'start', tries, 'res', mp.nstr(res, 3), 'rank', rk, gap, 'c_s', mp.nstr(sum(A[-1]), 12), flush=True); found += 1
