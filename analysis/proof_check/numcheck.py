"""Numerical sanity check (proof checker): least squares on claimed-empty systems should fail,
on positive controls it should succeed.  Uses the independent generator gencheck.py and sympy
lambdify (these systems are tiny, so the fast evaluator rkjit.py is not needed here).

usage: python3 numcheck.py NAME NSTARTS SEED
"""
import sys
import time

import numpy as np
import sympy as sp
from scipy.optimize import least_squares

import gencheck as g

t = sp.Symbol('t')
q0, q1, q2, q3, al = sp.symbols('q0 q1 q2 q3 al')
SYS = {
    'ga_5_5': (5, 5, [al, -1]),
    'ga1_5_5': (5, 5, sp.Poly(sp.expand((al - t) * (1 - t)), t).all_coeffs()[::-1]),
    'gw1_5_5_c1': (5, 5, [q0, 1]),
    'ctl_1mt_w2_5_5': (5, 5, sp.Poly(sp.expand((1 - t) * (q0 + q1 * t + t ** 2)), t).all_coeffs()[::-1]),
    'ctl_sp0_5_6': (5, 6, [1]),
    'ga_6_6': (6, 6, [al, -1]),
    'gw3_6_6_c3': (6, 6, [q0, q1, q2, 1]),
}


def main(name, nstarts, seed):
    p, s, rc = SYS[name]
    varlist, eqs, ws = g.build(p, s, rc)
    F = sp.Matrix(eqs)
    J = F.jacobian(varlist)
    f = sp.lambdify([varlist], list(F), 'numpy')
    jf = sp.lambdify([varlist], J, 'numpy')
    pad = max(0, len(varlist) - len(eqs))   # MINPACK needs m >= n: pad with zero residuals
    fz = lambda x: np.concatenate([np.array(f(x), float), np.zeros(pad)])
    jz = lambda x: np.vstack([np.array(jf(x), float), np.zeros((pad, len(varlist)))])
    rng = np.random.default_rng(seed)
    best, nsucc = np.inf, 0
    t0 = time.time()
    for k in range(nstarts):
        x0 = rng.uniform(-1, 1, len(varlist))
        r = least_squares(fz, x0, jac=jz, method='lm',
                          xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        res = np.linalg.norm(r.fun)
        best = min(best, res)
        if res < 1e-12 and np.max(np.abs(r.x)) < 1e3:
            nsucc += 1
    print(f'{name}: {len(eqs)} eqs, {len(varlist)} unknowns, {nstarts} starts: '
          f'{nsucc} converged (res<1e-12, |x|<1e3), best residual {best:.2e}, {time.time()-t0:.1f}s')


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
