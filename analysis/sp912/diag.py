"""Run one LM start and print the structure of the end point (diagnose drift to infinity)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for d in ("../../search", "search"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
import numpy as np
from spinejit import Spine
from lm import lm
p, s, k = map(int, sys.argv[1:4]); f = sys.argv[4]; fixc2 = int(sys.argv[5]); fixcs = int(sys.argv[6]); iters = int(sys.argv[7])
sp = Spine(s, p)
X = np.fromfile(f).reshape(-1, sp.nx); x0 = X[k]
free = np.ones(sp.nx, bool)
if fixc2: free[0] = False
if fixcs: free[s - 2] = False
def full(y):
    x = x0.copy(); x[free] = y; return x
fun = lambda y: sp.res(full(y))
def jac(y): return sp(full(y))[1][:, free].copy()
y, it, _, _ = lm(fun, jac, x0[free], "chol", iters)
x = full(y); r = sp.res(x)
A, b, c = sp.to_full(x)
np.set_printoptions(precision=3, linewidth=200, suppress=False)
print("maxres", np.abs(r).max(), "iters", it)
print("c", c); print("b", b)
print("max|a| per row", np.abs(A).max(1)); print("max|a| per col", np.abs(A).max(0))
o = np.argsort(c); print("sorted c gaps", np.diff(c[o]), "order", o + 1)
big = np.argwhere(np.abs(A) > 20); print("big a_ij (1-based)", [(i + 1, j + 1, round(A[i, j], 1)) for i, j in big])
np.save(f"diag_{p}_{s}_{k}.npy", x)
