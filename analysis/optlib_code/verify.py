"""Independent check of saved Julia solutions with rkfast (numpy) and rkorder (JAX)."""
import sys, glob
import numpy as np
sys.path.insert(0, "/Users/user/Research/Projects/2026_high_order_exact_RK/search")
from rkfast import Evaluator
from rkorder import make_residual
for fn in sorted(glob.glob("sols/*.txt")):
    parts = fn.split("_")
    s = int([q for q in parts if q.startswith("s") and q[1:].isdigit()][0][1:])
    p = int([q for q in parts if q.startswith("p") and q[1:].isdigit()][0][1:])
    x = np.array([float(l.strip().replace('"','')) for l in open(fn)])
    r1 = Evaluator(s, p).residual(x)
    f, J, ts = make_residual(s, p, True)
    r2 = np.asarray(f(x))
    c = None
    m = s*(s-1)//2
    A = np.zeros((s, s)); A[np.tril_indices(s, -1)] = x[:m]; b = x[m:]
    print(f"{fn}: max|r| rkfast {np.max(np.abs(r1)):.2e} jax {np.max(np.abs(r2)):.2e} max|coef| {np.max(np.abs(x)):.2f} c={np.round(A.sum(1),3)}")
