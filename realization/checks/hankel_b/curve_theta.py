"""Point on the beta([.]) != 0 branch with beta([.]) = theta fixed (instead of |beta| = eps): Newton refinement
in mpmath from a float least-squares solution, then try to recognize the values as rationals.
usage: python3 curve_theta.py p theta_num theta_den seed"""
import sys
import numpy as np
import mpmath as mp
from fractions import Fraction
from scipy.optimize import least_squares
import cat
from curve import coords_of, gamma_from, schur_eqs, inv_float, inv_mp

p, tn, td, seed = map(int, sys.argv[1:5])
coords = coords_of(p)
n = len(coords)
theta = tn / td


def Ff(x):
    g = gamma_from(list(x), p, coords, 1.0)
    return np.array(schur_eqs(g, p, inv_float) + [x[0] - theta])


rng = np.random.default_rng(seed)
best = None
for st in range(20):
    x0 = 0.05 * rng.standard_normal(n); x0[0] = theta
    sol = least_squares(Ff, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    r = np.linalg.norm(sol.fun)
    if r < 1e-12:
        best = sol.x
        break
print("float solution found at start", st, "residual", r)
mp.mp.dps = 200
th = mp.mpf(tn) / td


def Fm(x):
    g = gamma_from(list(x), p, coords, mp.mpf(1))
    return mp.matrix(schur_eqs(g, p, inv_mp) + [x[0] - th])


x = [mp.mpf(float(v)) for v in best]
x[0] = th
h = mp.mpf(10) ** -70
for it in range(10):
    Fv = Fm(x)
    J = mp.matrix(len(Fv), n)
    for i in range(n):
        xp = list(x); xm = list(x); xp[i] += h; xm[i] -= h
        d = (Fm(xp) - Fm(xm)) / (2 * h)
        for r_ in range(len(Fv)):
            J[r_, i] = d[r_]
    dx = mp.lu_solve(J.T * J, -(J.T * Fv))
    x = [x[i] + dx[i] for i in range(n)]
    res = mp.norm(Fm(x))
    if res < mp.mpf(10) ** -180:
        break
print("refined residual", mp.nstr(res, 3))
for t, v in zip(coords, x):
    fr = Fraction(str(mp.nstr(v, 60))).limit_denominator(10 ** 12)
    ok = abs(mp.mpf(fr.numerator) / fr.denominator - v) < mp.mpf(10) ** -150
    print("  %-28s %s   rational guess %s (%s)" % (t, mp.nstr(v, 25), fr, "matches to 1e-150" if ok else "no"))
