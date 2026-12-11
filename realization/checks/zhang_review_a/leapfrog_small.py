"""Check A: positive/negative control of Zhang's uniform-leapfrog stage bound 1+floor(p^2/4)
(erk-uniform-leapfrog/UNIFORM-LEAPFROG-WIDTH.md) at p = 4 (bound 5) and p = 5 (bound 7), numerically.
Architecture: paths from a common origin Y_0 = y, Y_1 = y + d k_0, Y_{j+2} = Y_j + 2 d k_{j+1}, free mesh d per
path, free weights b on every evaluation. For each configuration (list of path lengths J = number of
evaluations after the origin) we minimize the sum of squared order defects over d and b from random starts.
Usage: python3 leapfrog_small.py p s [starts]"""
import itertools, numpy as np
from scipy.optimize import least_squares
def trees(pmax):
    T = [()]  # tree = sorted tuple of children
    out = {1: [()]}
    for n in range(2, pmax+1):
        res = set()
        def parts(rem, minkey, acc):
            if rem == 0: res.add(tuple(sorted(acc))); return
            for m in range(1, rem+1):
                for t in out[m]:
                    parts(rem-m, None, acc+[t])
        parts(n-1, None, [])
        out[n] = sorted(res)
    return out
TR = trees(6)
def size(t): return 1 + sum(size(c) for c in t)
def gamma(t):
    g = size(t)
    for c in t: g *= gamma(c)
    return g
def build(Js, ds):
    s = 1 + sum(Js); A = np.zeros((s, s)); k = 1
    for J, d in zip(Js, ds):
        idx = [0] + list(range(k, k+J)); rows = {0: np.zeros(s)}
        r1 = np.zeros(s); r1[0] = d; rows[1] = r1
        for j in range(2, J+1):
            r = rows[j-2].copy(); r[idx[j-1]] += 2*d; rows[j] = r
        for j in range(1, J+1): A[idx[j]] = rows[j]
        k += J
    return A
def phi(A, t):
    v = np.ones(A.shape[0])
    for c in t: v = v * (A @ phi(A, c))
    return v
def resid(x, Js, p):
    n = len(Js); ds = x[:n]; b = x[n:]; A = build(Js, ds)
    return np.array([b @ phi(A, t) - 1.0/gamma(t) for m in range(1, p+1) for t in TR[m]])
def best(Js, p, starts=int(__import__("sys").argv[3]) if len(__import__("sys").argv) > 3 else 20, rng=np.random.default_rng(1)):
    s = 1 + sum(Js); bestv = np.inf
    for _ in range(starts):
        x0 = np.concatenate([rng.uniform(0.05, 1.0, len(Js)), rng.normal(0, 1, s)])
        r = least_squares(resid, x0, args=(Js, p), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
        bestv = min(bestv, np.linalg.norm(r.fun))
    return bestv
def configs(nstages, p):
    m = nstages - 1
    for k in range(1, m+1):
        for Js in itertools.combinations_with_replacement(range(1, m+1), k):
            if sum(Js) == m and max(Js) >= p-1: yield Js   # the tall tree needs a path with at least p-1 evaluations after the origin
import sys
for p, s in [(int(sys.argv[1]), int(sys.argv[2]))]:
    print(f'p={p}, s={s}:')
    for Js in configs(s, p):
        print('   paths', Js, ' best residual %.2e' % best(Js, p), flush=True)
