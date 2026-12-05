"""Second, numerical whole-lemma test of lem:T4 / lem:T5 at the TailData level (same model as
check_p2b_tails_gb.jl): sample points of the hypothesis variety (hb/hC/hd with J = m-1, b_{m-1} = d_{m-1} = 1,
n a random integer 0..6), on strata given by extra equations (e.g. H_3 = 1, or H_3 = 0, a_{s,s-1} = 0, H_2 = 1; the values 1
 normalize the free scale of v and a_{s,s-1} by a diagonal similarity and keep the points away from v = 0),
by float64 least squares from random starts followed by 80-digit Newton (SVD, minimum-norm steps).
Each converged point (residual < 1e-45, c_{m-1} != 1) is assigned to the branch of the lemma it falls in
(decided by |H_j|, |a_{s,s-1}| > 1e-20) and every conclusion of that branch is evaluated (must be < 1e-35).
The points also witness that each branch is non-vacuous.

Usage: python3 check_p2b_tails_newton.py {4|5} nstarts seed
"""
import sys
import itertools
import numpy as np
from scipy.optimize import least_squares
import mpmath as mp

mp.mp.dps = 80
m = int(sys.argv[1]); NST = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
J = m - 1
idx = [(i, j) for i in range(m) for j in range(i)]
nA = len(idx)
NV = m + nA + m + (m - 1) + (m - 1)          # c, a, v, b_0..b_{m-2}, d_0..d_{m-2}
words = [()]
for L in range(1, J):
    words += list(itertools.product('AC', repeat=L))


def unpack(x):
    c = list(x[:m]); k = m
    A = [[0] * m for _ in range(m)]
    for (i, j) in idx:
        A[i][j] = x[k]; k += 1
    v = list(x[k:k + m]); k += m
    b = list(x[k:k + m - 1]) + [1]; k += m - 1
    d = list(x[k:k + m - 1]) + [1]
    return c, A, v, b, d


def model(x, n, fsum):
    c, A, v, b, d = unpack(x)
    mulA = lambda y: [fsum([A[i][j] * y[j] for j in range(i)]) if i > 0 else 0 * y[0] for i in range(m)]
    mulC = lambda y: [c[i] * y[i] for i in range(m)]
    dot = lambda p, q: fsum([p[i] * q[i] for i in range(m)])
    def Ap(y, k):
        for _ in range(k):
            y = mulA(y)
        return y
    def act(w, y):
        for Z in reversed(w):
            y = mulA(y) if Z == 'A' else mulC(y)
        return y
    H = [dot(b, Ap(v, j)) for j in range(J + 1)]
    eqs = []
    for i in range(J + 1):
        for j in range(J + 1):
            if i + j + 1 <= J:
                eqs.append(dot(b, Ap(mulC(Ap(v, i)), j)) - (H[i + j] - (n + j + 1) * H[i + j + 1]))
    for w in words:
        eqs.append(dot(d, act(w, v)))
    return eqs, H, (c, A, v, b, d, mulA, mulC)


def stratum_eqs(x, n, strat, fsum):
    eqs, H, (c, A, v, b, d, _, _) = model(x, n, fsum)
    extra = []
    for s in strat:          # 'H3=0', 'H3=1', 'alast=0', 'alast=1'
        lhs, rhs = s.split('=')
        val = H[int(lhs[1])] if lhs[0] == 'H' else A[m - 1][m - 2]
        extra.append(val - int(rhs))
    return eqs + extra


npfsum = lambda L: sum(L)


def mp_newton(x, n, strat, iters=14):
    x = [mp.mpf(float(t)) for t in x]
    F = lambda y: stratum_eqs(y, n, strat, mp.fsum)
    h = mp.mpf('1e-35')
    for _ in range(iters):
        f0 = F(x)
        if mp.sqrt(mp.fsum(t**2 for t in f0)) < mp.mpf('1e-55'):
            break
        Jm = mp.matrix(len(f0), len(x))
        for k in range(len(x)):
            xp = list(x); xp[k] += h; xm = list(x); xm[k] -= h
            fp, fm = F(xp), F(xm)
            for i in range(len(f0)):
                Jm[i, k] = (fp[i] - fm[i]) / (2 * h)
        U, S, V = mp.svd_r(Jm)
        smax = max(S[i] for i in range(len(S)))
        step = [mp.mpf(0)] * len(x)
        for k in range(len(S)):
            if S[k] > smax * mp.mpf('1e-25'):
                co = mp.fsum(U[i, k] * f0[i] for i in range(len(f0))) / S[k]
                for l in range(len(x)):
                    step[l] += co * V[k, l]
        x = [x[l] - step[l] for l in range(len(x))]
    f0 = F(x)
    return x, mp.sqrt(mp.fsum(t**2 for t in f0))


if m == 4:   # targets: T4a/b, T4c, T4d, T4e, and the no-claim corner
    strata = [('H3=1',), ('H3=1', 'H2=1'), ('H3=1', 'H2=0'), ('H3=0', 'alast=1', 'H0=1'), ('H3=0', 'alast=1', 'H1=1'),
              ('H3=0', 'alast=0', 'H2=1'), ('H3=0', 'alast=0', 'H2=0', 'H0=1')]
else:        # targets: T5a, T5b, T5c
    strata = [('H4=1',), ('H4=1', 'H0=1'), ('H4=0', 'alast=1', 'H0=1'), ('H4=0', 'alast=1', 'H2=1'),
              ('H4=0', 'alast=0', 'H3=1'), ('H4=0', 'alast=0', 'H3=0', 'H0=1')]
TOL = mp.mpf('1e-35'); NZ = mp.mpf('1e-20')
count = {}
fails = []
for strat in strata:
    for st in range(NST):
        n = int(rng.integers(0, 7))
        x0 = rng.normal(size=NV)
        fun = lambda y: np.array(stratum_eqs(list(y), n, strat, npfsum), dtype=float)
        sol = least_squares(fun, x0, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
        if np.linalg.norm(sol.fun) > 1e-9 or np.max(np.abs(sol.x)) > 1e3:
            continue
        x, nr = mp_newton(sol.x, n, strat)
        if nr > mp.mpf('1e-45'):
            continue
        eqs, H, (c, A, v, b, d, mulA, mulC) = model(x, n, mp.fsum)
        if abs(c[m - 1] - 1) < NZ:
            continue
        alast = A[m - 1][m - 2]
        concl = []
        if m == 4:
            if abs(H[3]) > NZ:
                br = 'T4a'
                Av = mulA(v); Cv = mulC(v)
                th = (Cv[1] - c[0] * v[1]) / Av[1]
                concl += [abs(Cv[i] - c[0] * v[i] - th * Av[i]) for i in range(m)]
                concl += [abs((1 - c[0]) * H[j] - (th + n + j + 1) * H[j + 1]) for j in range(3)]
                if not abs(A[3][2] * A[2][1] * A[1][0] * v[0]) > NZ:
                    fails.append((strat, 'T4a nonzero product'))
                if abs(H[2]) > NZ:
                    br = 'T4b'
                    concl += [abs(c[0] - c[1])] + [abs(c[i] * v[i] - c[0] * v[i]) for i in range(m)]
                    concl += [abs((1 - c[0]) * H[j] - (n + j + 1) * H[j + 1]) for j in range(3)]
                else:
                    br = 'T4c'
                    concl += [abs(H[1])]
            elif abs(alast) > NZ:
                br = 'T4d'; concl += [abs(H[2])]
            elif abs(H[2]) > NZ:
                br = 'T4e'; concl += [abs(c[0] - 1), abs(c[1] - 1)]
            else:
                br = 'T4: H3 = H2 = 0, a_last = 0 (no claim)'
        else:
            if abs(H[4]) > NZ:
                br = 'T5a'; concl += [abs(H[1]), abs(H[2]), abs(H[3])]
            elif abs(alast) > NZ:
                br = 'T5b'; concl += [abs(H[3])]
            elif abs(H[3]) > NZ:
                br = 'T5c'; concl += [abs(c[0] - 1), abs(c[1] - 1), abs(c[2] - 1)]
            else:
                br = 'T5: H4 = H3 = 0, a_last = 0 (no claim)'
        key = (strat, br)
        count[key] = count.get(key, 0) + 1
        if concl and max(concl) > TOL:
            fails.append((strat, br, mp.nstr(max(concl), 5), n))

print('m = %d, %d starts per stratum' % (m, NST))
print('(forced stratum, branch reached): number of converged points, all conclusions checked')
for k in sorted(count):
    print(k, count[k])
for f in fails[:20]:
    print('FAIL', f)
print('PASS' if not fails else 'FAIL')
