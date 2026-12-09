"""Numerical search: explicit tableaux of depth <= p satisfying the caterpillar conditions
(order conditions for y' = M(t)y) of order p, for a given level profile.

A level profile (1, w_1, ..., w_{p-1}) puts w_l stages on level l; a stage on level l may use
all stages on lower levels.  Then the longest chain in A has at most p stages (depth <= p),
the number of "effective stages" on unlimited processors.  Unknowns: the allowed a_ij and b.
Residuals: b w(A,C) 1 - integral_0^1 w(J,t)1 for all words w in A, C of length <= p-1.
Evidence only [N]: failure to find a solution is not a proof of nonexistence.

Usage: python3 depth_search.py p w1,w2,...,w_{p-1} starts seed
"""
import sys
import time
import numpy as np
from scipy.optimize import least_squares


def words_values(p):
    # list of (word as string over 'AC', exact value), words applied right to left to 1
    out = [('', 1.0, 0)]  # (word, kappa, r) with Q_w = kappa t^r
    frontier = [('', 1.0, 0)]
    for _ in range(p - 1):
        new = []
        for w, k, r in frontier:
            new.append(('A' + w, k / (r + 1), r + 1))
            new.append(('C' + w, k, r + 1))
        out += new
        frontier = new
    return [(w, k / (r + 1)) for w, k, r in out]


def setup(profile):
    lev = []
    for l, wl in enumerate(profile):
        lev += [l] * wl
    s = len(lev)
    idx = [(i, j) for i in range(s) for j in range(i) if lev[j] < lev[i]]
    return s, idx


def residual_fn(p, profile):
    s, idx = setup(profile)
    wv = words_values(p)
    vals = np.array([v for _, v in wv])
    # order words so each word's suffix is computed first (already BFS order)
    pos = {w: n for n, (w, _) in enumerate(wv)}

    def res(x):
        A = np.zeros((s, s))
        for k, (i, j) in enumerate(idx):
            A[i, j] = x[k]
        b = x[len(idx):]
        c = A.sum(axis=1)
        V = np.zeros((len(wv), s))
        V[0] = 1.0
        for n, (w, _) in enumerate(wv[1:], start=1):
            prev = V[pos[w[1:]]]
            V[n] = A @ prev if w[0] == 'A' else c * prev
        return V @ b - vals

    return res, len(idx) + s


def main():
    p = int(sys.argv[1])
    widths = [int(t) for t in sys.argv[2].split(',')]
    assert len(widths) == p - 1
    profile = [1] + widths
    starts = int(sys.argv[3])
    rng = np.random.default_rng(int(sys.argv[4]))
    res, nvar = residual_fn(p, profile)
    best = np.inf
    ok = 0
    t0 = time.time()
    for st in range(starts):
        x0 = rng.normal(scale=0.5, size=nvar)
        sol = least_squares(res, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        r = np.max(np.abs(sol.fun))
        best = min(best, r)
        if r < 1e-11:
            ok += 1
        if time.time() - t0 > 50:
            st += 1
            break
    else:
        st = starts
    print(f"p={p} profile={profile} stages={sum(profile)} unknowns={nvar} "
          f"conditions={2**p - 1} starts={st} solved={ok} best_max_residual={best:.2e}")


if __name__ == '__main__':
    main()
