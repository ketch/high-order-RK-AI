"""Checker B: search for counterexamples to Corollaries 2-5 among small
methods of order p (all rooted trees).  Random starts, b_i = sigma_i beta_i^2
with a random sign vector sigma (biased towards few positive weights, to
stress Corollary 4), float least squares, then Newton refinement in mpmath
(dps 110) to residual < 1e-90; each refined tableau is written to
cex/<case>_<n>.txt and later tested with test_full.py.
Usage: python3 cex_search.py CASE NSTARTS   (CASE e.g. explicit_5_6)"""
import sys, random
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares
from rklib import forests_upto, gamma_tree, size

shape, p, s = sys.argv[1].split('_')
p, s = int(p), int(s)
nst = int(sys.argv[2])
F = forests_upto(p - 1)
trees = [t for n in range(p) for t in F[n]]          # tree = forest of its children
gam = [gamma_tree(t) for t in trees]
if shape == 'explicit':
    pos = [(i, j) for i in range(s) for j in range(i)]
elif shape == 'dirk':
    pos = [(i, j) for i in range(s) for j in range(i + 1)]
else:
    pos = [(i, j) for i in range(s) for j in range(s)]
nA = len(pos)


def residual(x, sigma, one, zero):
    A = [[zero] * s for _ in range(s)]
    for (i, j), v in zip(pos, x[:nA]):
        A[i][j] = v
    b = [sg * be * be for sg, be in zip(sigma, x[nA:])]
    u, v = {}, {(): [one] * s}
    def V(phi):
        if phi not in v:
            r = [one] * s
            for t in phi:
                ut = U(t)
                r = [a * c for a, c in zip(r, ut)]
            v[phi] = r
        return v[phi]
    def U(t):
        if t not in u:
            vt = V(t)
            u[t] = [sum((A[i][j] * vt[j] for j in range(s)), zero) for i in range(s)]
        return u[t]
    return [sum((bi * vi for bi, vi in zip(b, V(t))), zero) - one / g for t, g in zip(trees, gam)], A, b


def fres(x, sigma):
    return np.array(residual(list(x), sigma, 1.0, 0.0)[0])


def refine(x, sigma):
    mp.mp.dps = 110
    xm = [mp.mpf(float(t)) for t in x]
    h = mp.mpf('1e-50')
    for it in range(40):
        r, _, _ = residual(xm, sigma, mp.mpf(1), mp.mpf(0))
        nr = mp.sqrt(mp.fsum(t * t for t in r))
        if nr < mp.mpf('1e-95'):
            return xm, nr
        J = mp.zeros(len(r), len(xm))
        for a in range(len(xm)):
            xp = list(xm); xp[a] += h
            rp, _, _ = residual(xp, sigma, mp.mpf(1), mp.mpf(0))
            for i in range(len(r)):
                J[i, a] = (rp[i] - r[i]) / h
        U, S, V = mp.svd_r(J)
        smax = max(S[i] for i in range(len(S)))
        step = [mp.mpf(0)] * len(xm)
        for kk in range(len(S)):
            if S[kk] > smax * mp.mpf('1e-30'):
                cf = mp.fsum(U[i, kk] * r[i] for i in range(len(r))) / S[kk]
                for a in range(len(xm)):
                    step[a] -= cf * V[kk, a]
        xm = [a + d for a, d in zip(xm, step)]
    return None, nr


rng = random.Random(777 + s * 100 + p)
found = 0
for st in range(nst):
    npos = rng.choice(range(1, s + 1))
    sigma = [1] * npos + [-1] * (s - npos)
    rng.shuffle(sigma)
    x0 = np.array([rng.uniform(-0.3, 0.6) for _ in range(nA)] + [rng.uniform(0.2, 0.8) for _ in range(s)])
    try:
        sol = least_squares(fres, x0, args=(sigma,), method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    except Exception as e:
        continue
    if np.linalg.norm(sol.fun) > 1e-11:
        continue
    xm, nr = refine(sol.x, sigma)
    if xm is None:
        print('start %d: float converged, mp refinement failed (residual %s)' % (st, mp.nstr(nr, 3)))
        continue
    _, A, b = residual(xm, sigma, mp.mpf(1), mp.mpf(0))
    fn = 'cex/%s_%d.txt' % (sys.argv[1], st)
    with open(fn, 'w') as f:
        f.write('# %s order %d stages %d, start %d, sign vector %s, residual %s\n' % (shape, p, s, st, sigma, mp.nstr(nr, 3)))
        for i in range(s):
            for j in range(s):
                if A[i][j] != 0:
                    f.write('a %d %d %s\n' % (i + 1, j + 1, mp.nstr(A[i][j], 100)))
        for i in range(s):
            f.write('b %d %s\n' % (i + 1, mp.nstr(b[i], 100)))
    found += 1
    print('start %d: solution, sign vector %s, residual %s -> %s' % (st, sigma, mp.nstr(nr, 3), fn))
    sys.stdout.flush()
print('# %d solutions from %d starts' % (found, nst))
