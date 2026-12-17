"""Check linsys2.equations() at a stored method: python3 verify_linsys.py METHOD_FILE  (uses startvals.py output)"""
import sys, subprocess, sympy as sp, mpmath as mp
from linsys2 import *
mp.mp.dps = 40
out = subprocess.run([sys.executable, 'startvals.py', sys.argv[1]], capture_output=True, text=True).stdout.split('\n')
V = {}
for l in out:
    w = l.split()
    if len(w) == 2: V[w[0]] = mp.mpf(w[1])
    if w and w[0] == 'c11': x11v = mp.mpf(sp.Rational(w[1]))
aa = V['a']
main = {a: aa, v6: V['x6']/aa, v8: V['x8']/aa, v9: V['x9']/aa, v10: V['x10']/aa, d: V['d'], h8: V['h8'], rho: V['rho'], sig: V['sig'], x11: x11v}
E = [e.subs(main) for e in equations()]
sol = {}
for blk, unk in ((E[0:7], [m1, l1, l2, l3, l4]), (E[7:14], list(U)), (E[14:18], list(Pp))):
    blk = [sp.expand(e.subs(sol)) for e in blk]
    A = mp.matrix([[float(0)]*len(unk) for _ in blk]); bb = mp.matrix(len(blk), 1)
    for i, e in enumerate(blk):
        P = sp.Poly(e, *unk)
        for j, u in enumerate(unk): A[i, j] = mp.mpf(sp.Float(P.coeff_monomial(u), 40))
        bb[i] = -mp.mpf(sp.Float(P.coeff_monomial(1), 40))
    x = mp.lu_solve(A.T*A, A.T*bb)
    for u, xv in zip(unk, x): sol[u] = xv
    print('block', unk, 'residual', mp.nstr(mp.norm(A*x-bb), 3))
res = [abs(mp.mpf(sp.Float(e.subs(sol), 40))) for e in E]
print('max residual of all 24 equations:', mp.nstr(max(res), 3))
for u in VARS:
    print(u, mp.nstr(main.get(u, sol.get(u)), 20))
