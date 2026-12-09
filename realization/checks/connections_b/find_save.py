"""Checker b: rerun one depth profile, save solved tableaux (max residual < 1e-11), then
polish one in 60-digit arithmetic (mpmath Newton / least squares on all 63 words of length <= 5,
not only the canonical 32) and report residuals, levels and node values."""
import sys, time, itertools, numpy as np, mpmath as mp
from scipy.optimize import least_squares
import dsearch as d
p = 6; widths = [int(t) for t in sys.argv[1].split(',')]; seed = int(sys.argv[2]); nmax = int(sys.argv[3])
W = d.words(p); ex = np.array([float(d.exact(w)) for w in W]); s, lev, pos = d.setup(p, widths)
res, jac = d.make_res(p, s, pos, W, ex); nx = len(pos) + s
rng = np.random.default_rng(seed); sols = []; t0 = time.time(); k = 0
while time.time() - t0 < 40 and len(sols) < nmax:
    k += 1
    sol = least_squares(res, rng.normal(scale=0.5, size=nx), jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    r = np.max(abs(res(sol.x)))
    if r < 1e-11 and np.max(abs(sol.x)) < 1e6: sols.append(sol.x)
print(f"profile {widths}: {len(sols)} solutions in {k} starts")
np.save(f"sols_{'_'.join(map(str,widths))}_seed{seed}.npy", np.array(sols))
mp.mp.dps = 60
allW = [w for n in range(p) for w in itertools.product('AC', repeat=n)]   # all 63 words, length <= 5
def exact_mp(w):
    P = [mp.mpf(1)]
    for L in reversed(w):
        P = [mp.mpf(0)] + (P if L == 'C' else [P[i] / (i + 1) for i in range(len(P))])
    return mp.fsum(P[i] / (i + 1) for i in range(len(P)))
EXm = [exact_mp(w) for w in allW]
def resid_mp(x):
    A = mp.zeros(s, s)
    for kk, (i, j) in enumerate(pos): A[i, j] = x[kk]
    b = [x[len(pos) + i] for i in range(s)]
    c = [mp.fsum(A[i, j] for j in range(s)) for i in range(s)]
    out = []
    for w, e in zip(allW, EXm):
        v = [mp.mpf(1)] * s
        for L in reversed(w):
            v = [c[i] * v[i] for i in range(s)] if L == 'C' else [mp.fsum(A[i, j] * v[j] for j in range(s)) for i in range(s)]
        out.append(mp.fsum(b[i] * v[i] for i in range(s)) - e)
    return out, A, b, c
for n, x0 in enumerate(sols[:2]):
    x = [mp.mpf(float(v)) for v in x0]
    for it in range(12):   # Gauss-Newton with minimum-norm steps (underdetermined in general)
        r, A, b, c = resid_mp(x)
        Jn = jac(np.array([float(v) for v in x]))[:len(W)]
        # numerical Jacobian in mp for the 63 equations
        h = mp.mpf('1e-25'); Jm = mp.zeros(len(allW), nx)
        for q in range(nx):
            xp = list(x); xp[q] += h; rp, _, _, _ = resid_mp(xp)
            for i in range(len(allW)): Jm[i, q] = (rp[i] - r[i]) / h
        U = Jm.T * Jm + mp.eye(nx) * mp.mpf('1e-40')
        dx = mp.lu_solve(U, Jm.T * mp.matrix(r))
        x = [x[q] - dx[q] for q in range(nx)]
    r, A, b, c = resid_mp(x)
    print(f" solution {n}: max residual over all 63 words at 60 digits: {mp.nstr(max(abs(v) for v in r), 3)}")
    print("   c =", [mp.nstr(v, 8) for v in c]); print("   b =", [mp.nstr(v, 8) for v in b])
    # levels from the actual entries
    levs = []
    for i in range(s):
        pr = [j for j in range(i) if abs(A[i, j]) > mp.mpf('1e-30')]
        levs.append(0 if not pr else 1 + max(levs[j] for j in pr))
    print("   levels from entries:", levs, " depth", 1 + max(levs), " max|a|", mp.nstr(max(abs(A[i,j]) for i in range(s) for j in range(s)), 4))
    print("   A rows:"); [print("    ", [mp.nstr(A[i, j], 6) for j in range(i)]) for i in range(s)]
