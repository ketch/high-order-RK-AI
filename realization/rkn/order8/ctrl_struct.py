"""Which structure flags of gen8 hold at the exact 8-stage order-8 methods (Hairer 1977, DEP 1987b)?
(Used to choose positive controls with the same flags.)  Usage: python3 ctrl_struct.py"""
import sympy as sp
import gen8
from ctrl8 import read, point, evalP, BASE
for fn in ('hairer1977_o8_s8_table7.txt', 'dep1987b_rkn86_9fm_o8_s8_corrected.txt'):
    A, c, d, b = read(BASE + fn)
    x = point(A, c, d, b)
    for fl in ('START', 'END', 'TF', 'FF', 'C5a', 'R4a', 'R5a') + tuple(f'ROWSE{i}' for i in range(1, 9)):
        vars_, polys, _ = gen8.build(0, 8, 'lin', [fl])
        if 'ROWSE' in fl:
            # lam free: test rank of [rho1; rho2] restricted and the eigen-condition by solving for lam
            lam = sp.Symbol('lam')
            vals = [sp.simplify(evalP(P, [v for v in vars_ if v != lam], x)) for P in polys]
            sol = sp.solve([v for v in vals if v.has(lam)], lam, dict=True) if any(v.has(lam) for v in vals) else [{}]
            ok = any(all(sp.simplify(v.subs(s)) == 0 for v in vals) for s in sol)
        else:
            ok = all(evalP(P, vars_, x) == 0 for P in polys)
        print(fn[:12], fl, ok)
