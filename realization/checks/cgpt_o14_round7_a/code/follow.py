"""Numerical (mpmath) continuation of the source curve near the claimed boundary points, with the ORIGINAL
first-pivot equations E, P, Q of lift.py and the original trace tau (origeq.Model), and estimation of the order of
tau in a local parameter.  Evidence [N] only.

For a center (k*, X*, D*) at scale c = 0 or c = infinity, the curve is followed at fixed c: solve E = P = Q = 0 in
(k, X, D) by Newton's method (finite-difference Jacobian at high precision).  The order of tau is the slope of
log|tau| against log|c| (or log|1/c|) between two small parameter values; it is reported together with the
slopes of k - k*, X - X*, D - D* (to see the ramification and to check that the branch reaches the center).
"""
import mpmath as mp
from origeq import Model, Cplx

import os
mp.mp.dps = int(os.environ.get('FOLLOW_DPS', '120'))
MODEL = None


def model(path):
    global MODEL
    if MODEL is None:
        MODEL = Model(path, Cplx(mp))
    return MODEL


def residual(M, x, c):
    k, X, D = x
    return M.state(k, X, D, c)['res']


def newton(M, x0, c, scale=None, tol=None, maxit=80, verbose=False):
    """Newton in (k, X, D) at fixed c. scale: per-unknown scaling of the finite-difference step."""
    x = [mp.mpc(v) for v in x0]
    tol = tol or mp.mpf(10) ** (-int(0.7 * mp.mp.dps))
    h = mp.mpf(10) ** (-(mp.mp.dps // 2))
    scale = scale or [1, 1, 1]
    for it in range(maxit):
        r = residual(M, x, c)
        Jm = mp.matrix(3, 3)
        for j in range(3):
            y = list(x)
            y[j] += h * scale[j]
            r2 = residual(M, y, c)
            for i in range(3):
                Jm[i, j] = (r2[i] - r[i]) / (h * scale[j])
        dx = mp.lu_solve(Jm, -mp.matrix(r))
        x = [x[j] + dx[j] for j in range(3)]
        step = max(abs(dx[j]) / max(abs(scale[j]), mp.mpf(10) ** -300) for j in range(3))
        if verbose:
            print(it, mp.nstr(step, 5), [mp.nstr(abs(v), 5) for v in r])
        if step < tol:
            r = residual(M, x, c)
            return x, max(abs(v) for v in r)
    raise RuntimeError('Newton did not converge')


def slope(v1, v2, p1, p2):
    return mp.log(abs(v1) / abs(v2)) / mp.log(abs(p1) / abs(p2))


def branch(M, start, cfun, center, zs, label='', verbose=False, checkguards=True):
    """Follow a branch at the parameter values zs (decreasing |z|).  start(z) -> initial (k, X, D); cfun(z) -> c.
    center = (k*, X*) or None.  Returns the list of (z, x, tau, state) and prints the slopes of |tau|, |k-k*|,
    |X-X*|, |D| (or |D-D*|) against |z|."""
    out = []
    x = None
    for z in zs:
        x0 = start(z) if x is None or start is not None else x
        x, r = newton(M, x0, cfun(z), verbose=verbose)
        st = M.state(*x, cfun(z))
        t, info = M.tau(st['f'], st['z'], details=True)
        out.append((z, x, t, st, info))
    res = dict(label=label)
    sl = lambda f: [float(slope(f(out[i]), f(out[i + 1]), out[i][0], out[i + 1][0])) for i in range(len(out) - 1)]
    res['tau'] = sl(lambda o: o[2])
    if center is not None:
        res['k-k*'] = sl(lambda o: o[1][0] - center[0])
        res['X-X*'] = sl(lambda o: o[1][1] - center[1])
    res['detH'] = sl(lambda o: o[4]['detH'])
    res['membership'] = float(max(max(o[4]['membership']) for o in out))
    res['last'] = dict(k=complex(out[-1][1][0]), X=complex(out[-1][1][1]), D=complex(out[-1][1][2]),
                       T=complex(out[-1][3]['T']), s=complex(out[-1][3]['s']), beta=complex(out[-1][3]['beta']),
                       c=complex(cfun(out[-1][0])), tau=complex(out[-1][2]))
    return res, out
