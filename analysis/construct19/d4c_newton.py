"""Constructor: does the subfamily with d_4 counterpoised (d_4 = 0 on columns 7, 8; no collinearity on rows 7, 8;
Y6 for a_{.7} and a_{.8} separately) exist near a C1 point?  Minimum-norm Gauss-Newton from the C1 point over all
variables; then the dimension of the solution set and an order-11 check."""
import sys
import mpmath as mp
mp.mp.dps = 50
import fullsys
fullsys.VARIANT = "d4c"
from linsys import params_from_point
from fullsys import Full, from_point, var_names
from seqsolve import jac_cols
from ordercheck import residuals
par, b12, b14, x1, z, A, b = params_from_point(sys.argv[1])
V = from_point(A, b); V["k4"] = mp.mpf(0)
full = Full(); names = var_names()
# initial k3, k4 from the point
CL = fullsys.CL
V["k3"] = A[11][6] - A[12][6]; V["k4"] = A[11][7] - A[12][7]
F0 = full.F(V)
print("initial worst equations:", [(mp.nstr(a, 3), n) for a, n in sorted([(abs(v), n) for v, n in zip(F0, full.eqnames)], reverse=True)[:6]])
for it in range(30):
    F0, cols = jac_cols(full, V, names, mp.mpf(10) ** -30)
    J = mp.matrix([[cols[x][e] for x in names] for e in range(len(F0))])
    f = mp.matrix(F0)
    U, Sg, Vt = mp.svd_r(J)
    sv = [Sg[i] for i in range(len(Sg))]
    tol = mp.mpf(10) ** -30 * sv[0]
    UTf = U.T * f
    step = [mp.mpf(0)] * len(names)
    rk = 0
    for i in range(len(sv)):
        if sv[i] > tol:
            rk += 1
            for k in range(len(names)):
                step[k] += Vt[i, k] * UTf[i] / sv[i]
    r0 = max(abs(v) for v in F0)
    lam = mp.mpf(1)
    while True:
        Vt2 = dict(V)
        for k, x in enumerate(names):
            Vt2[x] -= lam * step[k]
        res = max(abs(v) for v in full.F(Vt2))
        if res < r0 or lam < mp.mpf(10) ** -6:
            break
        lam /= 2
    V = Vt2
    print(f"it {it}: lam {mp.nstr(lam, 3)} max|F| before {mp.nstr(max(abs(v) for v in F0), 3)}, after {mp.nstr(res, 3)}, rank {rk}, step {mp.nstr(max(abs(s) for s in step), 3)}", flush=True)
    if res < mp.mpf(10) ** -40:
        break
print("dimension of solution set (vars - rank):", len(names) - rk)
A2, b2 = full.tableau(V)
o = residuals(A2, b2, 11, mp.mpf(0), mp.mpf(1))
print("max order-11 residual:", mp.nstr(max(abs(v) for t, v in o), 3))
print("c:", [mp.nstr(sum(r), 8) for r in A2[:8]], "b12, b14:", mp.nstr(b2[11], 8), mp.nstr(b2[13], 8))
print("max |a_ij|:", mp.nstr(max(abs(x) for r in A2 for x in r), 4))
import pickle
pickle.dump({k: str(v) for k, v in V.items()}, open("d4c_point.pkl", "wb"))
