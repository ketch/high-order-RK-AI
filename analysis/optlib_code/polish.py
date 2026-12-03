import sys, glob
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, "/Users/user/Research/Projects/2026_high_order_exact_RK/search")
from rkorder import make_residual
f, J, ts = make_residual(9, 7, True)
for fn in sorted(glob.glob("sols/*s9_p7*.txt")):
    x = np.array([float(l) for l in open(fn)])
    res = least_squares(lambda x: np.asarray(f(x)), x, jac=lambda x: np.asarray(J(x)), method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
    m = 36; c = np.zeros(9)
    A = np.zeros((9, 9)); A[np.tril_indices(9, -1)] = res.x[:m]
    print(fn.split("/")[1], f"after polish max|r|={np.max(np.abs(f(res.x))):.1e} step={np.max(np.abs(res.x-x)):.1e} c2={A.sum(1)[1]:.2e} max|coef|={np.max(np.abs(res.x)):.1f}")
