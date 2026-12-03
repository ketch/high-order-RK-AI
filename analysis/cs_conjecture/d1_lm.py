"""Damped (Levenberg-Marquardt) refinement in high precision, all directions kept; tracks the
residual, c_2 and the D(1) defects. Usage: python -u d1_lm.py s p file [dps] [iters]"""
import sys, numpy as np, mpmath as mp
sys.path.insert(0, '/home/user/rk_cs/search')
from rkfast import Evaluator
s, p, f = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
mp.mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 60
iters = int(sys.argv[5]) if len(sys.argv) > 5 else 400
E = Evaluator(s, p, dtype=object, one=mp.mpf(1))
x = np.array([mp.mpf(float(v)) for v in np.loadtxt(f)], dtype=object); x0 = x.copy()
def info(x):
    A, b = E.unpack(x); c = A.sum(1)
    d = [sum(b[i]*A[i, j] for i in range(s)) - b[j]*(1 - c[j]) for j in range(s)]
    return c, b, d, max(abs(v) for v in A.ravel())
nrm = lambda r: mp.sqrt(sum(v*v for v in r))
lam = mp.mpf('1e-12'); r, J = E.residual_jacobian(x); rn = nrm(r)
for it in range(iters + 1):
    if it % 25 == 0 or rn < mp.mpf(10)**(-(mp.mp.dps - 12)):
        c, b, d, am = info(x)
        print(f"it {it}: |r| {float(rn):.2e} lam {float(lam):.0e} c2 {float(c[1]):.3e} c_s-1 {float(c[-1]-1):.1e} "
              f"maxD1 {float(max(abs(v) for v in d)):.2e} d1+d2 {float(d[0]+d[1]):.1e} max|A| {float(am):.1f} "
              f"dist {float(max(abs(x[j]-x0[j]) for j in range(len(x)))):.1e}", flush=True)
        if rn < mp.mpf(10)**(-(mp.mp.dps - 12)): break
    Jm = mp.matrix(J.tolist()); g = Jm.T * mp.matrix(list(r)); H = Jm.T * Jm
    while True:
        Hl = H.copy()
        for i in range(H.rows): Hl[i, i] += lam * (1 + H[i, i])
        dx = mp.lu_solve(Hl, g)
        xn = np.array([x[j] - dx[j] for j in range(len(x))], dtype=object)
        rnew = E.residual(xn); rnn = nrm(rnew)
        if rnn < rn:
            x = xn; lam = max(lam / 5, mp.mpf(10)**(-mp.mp.dps + 5)); break
        lam *= 8
        if lam > 1e10: print("LM stuck", flush=True); sys.exit(0)
    r, J = E.residual_jacobian(x); rn = nrm(r)
