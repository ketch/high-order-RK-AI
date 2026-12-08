"""Numerical feasibility of nonnegative order-p systems with a prescribed zero pattern.
Unknown x = y*y on the allowed positions (so x >= 0), MINPACK LM on y, residual and Jacobian from search/rkjit.py.
Numerical only: a small residual suggests a solution, failure proves nothing."""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../search'))
import numpy as np
from scipy.optimize import least_squares
from rkjit import TriJac
def idx(s, i, j): return i*(i-1)//2 + j            # 0-based, j < i; row i = s is b
def run(s, p, zero, rng, tj, scale=1.0, nfev=300):
    """zero: set of (i,j), 1-based, i = s+1 for b, that are forced to vanish."""
    n = s*(s+1)//2
    free = np.array([idx(s, i, j) for i in range(1, s+1) for j in range(i) if (i+1, j+1) not in zero])
    def full(y):
        x = np.zeros(n); x[free] = y*y; return x
    f = lambda y: tj(full(y))[0].copy()
    J = lambda y: tj(full(y))[1][:, free]*(2*y)
    c = np.sort(rng.uniform(0, 1, s)); c[0] = 0; rng.shuffle(c[1:])
    y0 = []
    for i in range(1, s+1):
        fr = [j for j in range(i) if (i+1, j+1) not in zero]
        w = rng.dirichlet(np.ones(len(fr))*0.7)*(c[i] if i < s else 1) if fr else []
        y0 += list(np.sqrt(w))
    y0 = np.array(y0)*scale
    m = len(f(y0))
    if m < len(free): sol = least_squares(f, y0, J, method='trf', max_nfev=nfev, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    else: sol = least_squares(f, y0, J, method='lm', max_nfev=nfev, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return np.abs(sol.fun).max(), full(sol.x)
def tab(x, s):
    A = np.zeros((s, s)); q = 0
    for i in range(s):
        for j in range(i): A[i, j] = x[q]; q += 1
    return A, x[q:]
def show(x, s):
    A, b = tab(x, s); c = A.sum(1); z = A@c-c*c/2
    np.set_printoptions(precision=4, suppress=True, linewidth=200)
    for i in range(s): print('%8.4f z=%9.5f |' % (c[i], z[i]), A[i, :i])
    print('b', b); print('bA', b@A); print('bA2', b@A@A)
