"""Newton iteration in multiple precision for the unknowns of prefix.Prefix; `free` unknowns are fixed at short decimals."""
import numpy as np, mpmath as mp
from mpla import solve, null, zeros
from prefix import Prefix
M = mp.mpf
class Sys:
    def __init__(self, P, steers, k, targets, a):
        self.pf = Prefix(P, steers, k, np.array([t/a for t in targets], dtype=object)); self.piv = None
    def res(self, x):
        """coefficients of D - kappa F after elimination of the available functionals; the pivot columns are fixed at the first call"""
        out = []; first = self.piv is None
        if first: self.piv = []
        for s, (L, d, ka) in enumerate(self.pf.system(x)[0]):
            B = np.array([f for _, f in L]); m = B.shape[1]; B = B.copy(); d = d.copy(); piv = [] if first else self.piv[s]
            for r in range(len(B)):
                if first: j = max((j for j in range(m) if j not in piv), key=lambda j: abs(B[r, j])); piv.append(j)
                j = piv[r]; B[r] = B[r]/B[r, j]
                for l in range(r+1, len(B)): B[l] = B[l]-B[l, j]*B[r]
                d = d-d[j]*B[r]
            if first: self.piv.append(piv)
            out += [d[j] for j in range(m) if j not in piv]
        return np.array(out, dtype=object)
    def jac(self, x, h):
        r = self.res(x); J = zeros(len(r), len(x))
        for i in range(len(x)):
            y = x.copy(); y[i] += h; J[:, i] = (self.res(y)-r)/h
        return r, J
def refine(S, x, digits=6, verbose=True):
    x = np.array([M(float(v)) for v in x], dtype=object); r, J = S.jac(x, M(10)**(-mp.mp.dps//2)); m, N = J.shape
    # choose the dependent unknowns by pivoted elimination of the Jacobian (rows scaled), prefer large pivots
    import scipy.linalg as sl
    Jf = np.array(J, dtype=object); Jf = np.array([[float(v/max(abs(t) for t in row)) for v in row] for row in Jf]); Q, R, p = sl.qr(Jf*np.maximum(1, np.abs(x.astype(float))), pivoting=True)
    dep, free = sorted(p[:m]), sorted(p[m:]); 
    if digits:
        for i in free: x[i] = M(mp.nstr(x[i], digits))
    for t in range(60):
        r, J = S.jac(x, M(10)**(-mp.mp.dps//2)); dx = solve(J[:, dep], -r); x[dep] = x[dep]+dx; e = max(abs(v) for v in dx)
        if verbose: print('  newton', t, mp.nstr(max(abs(v) for v in r), 3), mp.nstr(e, 3))
        if e < M(10)**(-mp.mp.dps*3//4) and t: break
    assert e < M(10)**(-mp.mp.dps//2), 'no convergence'
    return x, dep, free
