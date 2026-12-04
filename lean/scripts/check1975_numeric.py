"""Numerical sanity check (float64, not a proof) of the degeneracy statements the blueprint proves:
every generalized scheme with N effective stages and (m,n)-order p satisfying GOrd is degenerate
(c_0 = 0 and c_{N-1} = 1, 0-based effective stages) for Butcher (s,p) = (5,5), (6,6), (7,7);
and none exists for (s,p) = (4,5) (Lemma 4.1).  Random starts, scipy least_squares (trf)."""
import itertools, sys
import numpy as np
from math import factorial
from scipy.optimize import least_squares

rng = np.random.default_rng(1975)
TRIALS = 25


def lamG(m, w):
    v = 1.0 / factorial(m)
    L = 0
    for Lt in reversed(w):
        if Lt == 'A':
            v /= (L + m + 1)
        L += 1
    return v


def catMom(n, k):
    return factorial(k) / factorial(n + k + 1)


def make(N, p, m, n):
    words = [w for L in range(0, p - 1) for w in itertools.product('AC', repeat=L)]
    rhs = np.array([lamG(m, w) * catMom(n, len(w) + m) for w in words])
    tri = [(i, j) for i in range(N) for j in range(i)]

    def unpack(x):
        c = x[:N]; d = x[N:2 * N]; b = x[2 * N:3 * N]
        a = np.zeros((N, N))
        for k, (i, j) in enumerate(tri):
            a[i, j] = x[3 * N + k]
        return c, d, b, a

    def F(x):
        c, d, b, a = unpack(x)
        out = []
        for w in words:
            v = d.copy()
            for Lt in reversed(w):
                v = a @ v if Lt == 'A' else c * v
            out.append(b @ v)
        return np.array(out) - rhs
    return F, unpack, 3 * N + len(tri), len(words)


report = []
allok = True
for (s, p) in [(5, 5), (6, 6), (7, 7), (4, 5)]:
    N = s - 1
    for (m, n) in [(1, 0), (2, 1)]:
        F, unpack, nv, ne = make(N, p, m, n)
        sols = 0; nondeg = 0; worst = 0.0
        for trial in range(TRIALS):
            x0 = rng.normal(size=nv)
            r = least_squares(F, x0, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
            if np.max(np.abs(r.fun)) < 1e-11:
                sols += 1
                c, d, b, a = unpack(r.x)
                dev = max(abs(c[0]), abs(c[N - 1] - 1))
                worst = max(worst, dev)
                if dev > 1e-5:
                    nondeg += 1
        line = (f"(s,p)=({s},{p}) N={N} (m,n)=({m},{n}) unknowns={nv} eqs={ne}: "
                f"converged {sols}/{TRIALS}, nondegenerate {nondeg}, max |c0|,|c_(N-1)-1| = {worst:.2e}")
        print(line, flush=True)
        if nondeg or ((s, p) == (4, 5) and sols):
            allok = False
print("consistent with the blueprint's claims:", allok)
sys.exit(0 if allok else 1)
