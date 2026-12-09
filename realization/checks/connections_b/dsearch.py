"""Checker b: own least-squares search for explicit tableaux of given depth satisfying the
linear (caterpillar) order conditions b^T w 1 = int_0^1 w(J,t)1 dt for words w in {A, C},
|w| <= p-1, C = diag(A 1).  Level structure: n_0 = 1 stage on level 0, then widths n_1..n_{p-1};
a_ij may be nonzero only if level(j) < level(i).  (Any reduced depth-p tableau fits one profile.)
Usage: python3 dsearch.py p widths(comma, levels 1..p-1) starts seed [timelimit_s]"""
import sys, itertools, time
import numpy as np
from fractions import Fraction
from scipy.optimize import least_squares

def words(p):
    W = [()]
    for n in range(1, p):
        for w in itertools.product('AC', repeat=n):
            if w[-1] == 'C':          # canonical: A1 = C1, so use words ending in C (applied first)
                W.append(w)
    return W  # letters listed left to right; rightmost acts first on 1

def exact(w):
    # polynomial coefficients (Fractions); start from 1
    P = [Fraction(1)]
    for L in reversed(w):
        if L == 'C':
            P = [Fraction(0)] + P
        else:
            P = [Fraction(0)] + [P[k] / (k + 1) for k in range(len(P))]
    return sum(P[k] / (k + 1) for k in range(len(P)))

def setup(p, widths):
    lev = [0] + [l for l, n in enumerate(widths, start=1) for _ in range(n)]
    s = len(lev)
    pos = [(i, j) for i in range(s) for j in range(i) if lev[j] < lev[i]]
    return s, lev, pos

def make_res(p, s, pos, W, ex):
    pi = np.array([i for i, j in pos]); pj = np.array([j for i, j in pos]); npos = len(pos)
    def unpack(x):
        A = np.zeros((s, s)); A[pi, pj] = x[:npos]
        return A, x[npos:], A.sum(1)
    def res(x):
        A, b, c = unpack(x)
        r = np.empty(max(len(W), len(x)))
        r[len(W):] = 0.0      # pad so that MINPACK LM accepts underdetermined systems
        for n, w in enumerate(W):
            v = np.ones(s)
            for L in reversed(w):
                v = c * v if L == 'C' else A @ v
            r[n] = b @ v - ex[n]
        return r
    def jac(x):
        A, b, c = unpack(x)
        Jm = np.zeros((max(len(W), len(x)), len(x)))
        for n, w in enumerate(W):
            m = len(w)
            vs = [np.ones(s)]                      # vs[k] = (letters w[m-k:]) 1
            for L in reversed(w):
                vs.append(c * vs[-1] if L == 'C' else A @ vs[-1])
            Jm[n, npos:] = vs[m]
            u = b.copy()                            # row: b * w[0..k-1]
            g = np.zeros((s, s))
            for k, L in enumerate(w):
                v = vs[m - k - 1]                   # vector the letter w[k] acts on
                if L == 'A':
                    g += np.outer(u, v)
                    u = u @ A
                else:
                    g += np.outer(u * v, np.ones(s))   # d c_i / d a_ij = 1
                    u = u * c
            Jm[n, :npos] = g[pi, pj]
        return Jm
    return res, jac

def main():
    p = int(sys.argv[1]); widths = [int(t) for t in sys.argv[2].split(',')]
    starts = int(sys.argv[3]); seed = int(sys.argv[4])
    tlim = float(sys.argv[5]) if len(sys.argv) > 5 else 50.0
    assert len(widths) == p - 1
    W = words(p); ex = np.array([float(exact(w)) for w in W])
    s, lev, pos = setup(p, widths)
    nx = len(pos) + s
    res, jac = make_res(p, s, pos, W, ex)
    rng = np.random.default_rng(seed)
    t0 = time.time(); nsol = 0; best = np.inf; done = 0; info = []
    for k in range(starts):
        if time.time() - t0 > tlim: break
        x0 = rng.normal(scale=0.5, size=nx)
        sol = least_squares(res, x0, jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
        r = np.max(np.abs(res(sol.x)))
        # polish
        if r < 1e-6:
            sol = least_squares(res, sol.x, jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
            r = np.max(np.abs(res(sol.x)))
        done += 1
        best = min(best, r)
        big = np.max(np.abs(sol.x))
        ok = r < 1e-11 and big < 1e6
        nsol += ok
        info.append((r, big))
    info.sort()
    print(f"p={p} widths={widths} s={s} unknowns={nx} conditions={len(W)} starts={done} solved={nsol} "
          f"best_maxres={best:.2e} " + " ".join(f"[{r:.1e},max|x|={g:.1e}]" for r, g in info[:3]), flush=True)

if __name__ == '__main__':
    main()
