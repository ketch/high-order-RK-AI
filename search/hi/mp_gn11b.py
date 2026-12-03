"""High-precision confirmation of an order-11 candidate: damped Gauss-Newton via normal equations in
mpmath (rkfast object Jacobian), printing max|res| per step. Quadratic decrease to far below 1e-16 shows
an exact solution nearby. Usage: python -u mp_gn11.py FILE [dps] [steps]"""
import sys, time, numpy as np, mpmath as mp
sys.path.insert(0, '/home/user/rk_cs/search')
from rkfast import Evaluator
f = sys.argv[1]; mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 50
steps = int(sys.argv[3]) if len(sys.argv) > 3 else 5
x = np.array([mp.mpf(l.strip()) for l in open(f) if l.strip() and not l.startswith("#")], dtype=object); x0 = x.copy()
s = int(round((-1 + (1 + 8 * len(x)) ** 0.5) / 2))
E = Evaluator(s, 11, dtype=object, one=mp.mpf(1))
lam = mp.mpf(10) ** (-int(sys.argv[4]) if len(sys.argv) > 4 else -(mp.mp.dps // 2))
for it in range(steps + 1):
    t0 = time.time(); r, J = E.residual_jacobian(x)
    rn = max(abs(v) for v in r)
    print(f"step {it}: max|res| {mp.nstr(rn, 3)}  dist {mp.nstr(max(abs(x[j]-x0[j]) for j in range(len(x))), 3)}  ({time.time()-t0:.0f} s for r,J)", flush=True)
    if it == steps or rn < mp.mpf(10) ** (-(mp.mp.dps - 10)): break
    H = mp.matrix((J.T @ J).tolist()); g = mp.matrix(list(J.T @ r))
    for i in range(H.rows): H[i, i] += lam * (1 + H[i, i])
    dx = mp.lu_solve(H, g)
    x = np.array([x[j] - dx[j] for j in range(len(x))], dtype=object)
A, b = E.unpack(x); c = A.sum(1)
print("c_s - 1 = %s, sum b - 1 = %s, max|A| = %s" % (mp.nstr(c[-1]-1, 3), mp.nstr(sum(b)-1, 3), mp.nstr(max(abs(v) for v in A.ravel()), 4)))
with open(f.replace('.txt', '_mp%d.txt' % mp.mp.dps), 'w') as out:
    out.write(f"# {f} refined at {mp.mp.dps} digits, max|res| {mp.nstr(rn, 3)}; rkjit layout\n")
    for v in x: out.write(mp.nstr(v, mp.mp.dps - 5) + "\n")
