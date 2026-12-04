"""Constructor: which equation groups force the 4th opening relation? Kernel of the full Jacobian projected on the opening."""
import sys, re
import mpmath as mp
mp.mp.dps = 50
from linsys import params_from_point
from fullsys import Full, from_point, var_names
from seqsolve import jac_cols
par, b12, b14, x1, z, A, b = params_from_point(sys.argv[1])
V = from_point(A, b); full = Full(); names = var_names()
F0, cols = jac_cols(full, V, names, mp.mpf(10) ** -25)
eqn = full.eqnames
J = mp.matrix(len(eqn), len(names))
for k, x in enumerate(names):
    for e in range(len(eqn)): J[e, k] = cols[x][e]
op = [names.index(x) for x in ["c2", "c3", "c5", "c6", "c7", "c8", "a65", "a87"]]
def analyze(keep):
    rows = [e for e in range(len(eqn)) if keep(eqn[e])]
    Js = mp.matrix([[J[e, k] for k in range(len(names))] for e in rows])
    # kernel via eigen of Js^T Js
    _, Sg, Vt = mp.svd_r(Js.T * Js)
    ev = [Sg[i] for i in range(len(names))]
    ker = [i for i in range(len(names)) if ev[i] < mp.mpf(10) ** -40 * ev[0]]
    T = mp.matrix([[Vt[i, k] for k in op] for i in ker])
    sv = mp.svd_r(T.T * T, compute_uv=False)
    rk = sum(1 for i in range(len(op)) if sv[i] > mp.mpf(10) ** -30)
    return len(ker), rk
print("all:", analyze(lambda n: True))
groups = ["Y6q", "Y6al", "Y6u", "beta4", "d4.u", "d4.c5", "W.z", "x3.z", "ZX2", "Wsum", "D3sum", "K1", "K2", "Q5"]
for g in groups:
    print("without", g, analyze(lambda n, g=g: not n.startswith(g)))
