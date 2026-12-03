"""Refine a float64 free-search solution to high precision (Gauss-Newton, min-norm steps with the
rank cut at the largest singular-value gap) and recompute the D(1) defects.
Usage: python d1_refine.py s p file [dps]"""
import sys, numpy as np, mpmath as mp
sys.path.insert(0, '/home/user/rk_cs/search')
from rkfast import Evaluator
s, p, f = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
mp.mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 80
one = mp.mpf(1)
E = Evaluator(s, p, dtype=object, one=one)
x0 = np.array([mp.mpf(float(v)) for v in np.loadtxt(f)], dtype=object)
assert len(x0) == E.nvar
def d1(x):
    A, b = E.unpack(x); c = A.sum(1)
    return [sum(b[i]*A[i, j] for i in range(s)) - b[j]*(1 - c[j]) for j in range(s)]
x = x0.copy()
print(f"file {f} s={s} p={p} dps={mp.mp.dps}")
print("start: max|r| %.2e  max|D1| %.2e" % (float(max(abs(v) for v in E.residual(x))), float(max(abs(v) for v in d1(x)))))
for it in range(40):
    r, J = E.residual_jacobian(x)
    rn = max(abs(v) for v in r)
    if rn < mp.mpf(10)**(-(mp.mp.dps - 15)): break
    U, S, V = mp.svd_r(mp.matrix(J.tolist()), full_matrices=False)
    sv = [S[i] for i in range(len(S))]
    ratios = [sv[i]/sv[i+1] if sv[i+1] != 0 else mp.inf for i in range(len(sv)-1)]
    k = max(range(len(ratios)), key=lambda i: ratios[i]) + 1   # rank
    if it == 0 or it % 5 == 0:
        print(f"  it {it}: max|r| {float(rn):.2e}, rank {k} of {len(sv)}, sv[k-1]={float(sv[k-1]):.2e} sv[k]={float(sv[k]) if k < len(sv) else 0:.2e} gap {float(ratios[k-1]):.1e}")
    rv = mp.matrix(list(r))
    Ut = U.T * rv
    dx = mp.matrix(len(x), 1)
    for i in range(k):
        coef = Ut[i] / sv[i]
        for j in range(len(x)): dx[j] += V[i, j] * coef
    x = np.array([x[j] - dx[j] for j in range(len(x))], dtype=object)
rn = max(abs(v) for v in E.residual(x)); D = d1(x)
A, b = E.unpack(x); c = A.sum(1)
print("final: it %d  max|r| %.2e  dist from start %.2e" % (it, float(rn), float(max(abs(x[j]-x0[j]) for j in range(len(x))))))
print("final rank %d, singular values around the cut: %s" % (k, ", ".join("%.2e" % float(v) for v in sv[max(0,k-3):k+3])))
print("c_s - 1 = %.3e, b_s = %.6f" % (float(c[-1]-1), float(b[-1])))
print("D(1) defects d_j:", " ".join("%d:%.2e" % (j+1, float(D[j])) for j in range(s)))
print("max|D1| %.3e" % float(max(abs(v) for v in D)))
