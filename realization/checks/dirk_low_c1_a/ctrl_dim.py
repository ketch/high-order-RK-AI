"""Local dimension of the p = 6, s = 5 control family (a_11 = 0) at the author's control solutions: rank of the Jacobian of
the 37 order conditions (own polynomials) in the 19 remaining variables, at double precision.
usage: python3 ctrl_dim.py SOLFILE [n]"""
import sys
import numpy as np
import sympy as sp
from my_ms import symbols, polys
s = 5
A, b = symbols(s)
A = [[x.subs(sp.Symbol('a11'), 0) for x in row] for row in A]
P = polys(6, s, A, b)
V = [A[i][j] for i in range(s) for j in range(i + 1) if A[i][j].is_Symbol] + b
J = sp.lambdify(V, sp.Matrix(P).jacobian(V), 'numpy')
F = sp.lambdify(V, P, 'numpy')
n = int(sys.argv[2]) if len(sys.argv) > 2 else 5
k = 0
for l in open(sys.argv[1]):
    if l.startswith('#') or not l.strip():
        continue
    x = np.array(list(map(float, l.split())))
    xs = list(x[1:15]) + list(x[15:20])   # drop a_11 (index 0); layout: 15 A entries then 5 b
    sv = np.linalg.svd(np.array(J(*xs), dtype=float), compute_uv=False)
    print('res %.1e' % np.abs(F(*xs)).max(), 'singular values (smallest 6):', ' '.join('%.1e' % v for v in sv[-6:]),
          ' rank(tol 1e-8 * max) =', int((sv > 1e-8 * sv[0]).sum()))
    k += 1
    if k >= n:
        break
