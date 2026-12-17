"""Check model.equations() at a stored method: python3 verify_model.py METHOD_FILE.  Solves the auxiliary linear
unknowns by least squares from the main parameters (startvals.py) and prints all 19 residuals and all values."""
import sys, subprocess, sympy as sp, mpmath as mp
from model import *
mp.mp.dps = 40
out = subprocess.run([sys.executable, 'startvals.py', sys.argv[1]], capture_output=True, text=True).stdout.split('\n')
V = {}
for l in out:
    w = l.split()
    if len(w) == 2: V[w[0]] = mp.mpf(w[1])
    if w and w[0] == 'c11': x11v = mp.mpf(sp.Rational(w[1]))
aa = V['a']
F = lambda x: sp.Float(str(x), 40)
main = {a: F(aa), v6: F(V['x6']/aa), v8: F(V['x8']/aa), v9: F(V['x9']/aa), v10: F(V['x10']/aa), d: F(V['d']), h8: F(V['h8']), rho: F(V['rho']), sig: F(V['sig']), x11: F(x11v)}
E = equations()
main[gam] = sp.Float(sp.solve(E[1].subs(main), gam)[0], 40)
sol = dict(main)
def lsq(blk, unk):
    blk = [sp.expand(e.subs(sol)) for e in blk]
    A = mp.matrix(len(blk), len(unk)); bb = mp.matrix(len(blk), 1)
    for i, e in enumerate(blk):
        P = sp.Poly(e, *unk)
        for j, u in enumerate(unk): A[i, j] = mp.mpf(str(P.coeff_monomial(u)))
        bb[i] = -mp.mpf(str(P.coeff_monomial(1)))
    x = mp.lu_solve(A.T*A, A.T*bb)
    for u, xv in zip(unk, x): sol[u] = sp.Float(str(xv), 40)
lsq(E[3:9], [mu0, mu2, k1, k2, k3]); lsq(E[10:14], list(Pp))
res = [abs(sp.N(e.subs(sol), 30)) for e in E]
print('residuals:', [mp.nstr(mp.mpf(str(r)), 2) for r in res])
for u in VARS: print(u, sp.N(sol[u], 20))
