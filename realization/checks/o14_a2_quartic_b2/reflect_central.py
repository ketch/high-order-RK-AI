"""Reflection invariance of the span of the eight central forms over Q(w),
as bilinear forms in the coefficients of f (left) and g (right)."""
import sympy as sp
from forms import *
fv = sp.symbols('f1:6'); gv = sp.symbols('g1:6')
f = {i + 1: fv[i] for i in range(5)}; g = {i + 1: gv[i] for i in range(5)}
C = central_forms(f, g)
def mat(F):
    return sp.Matrix(5, 5, lambda i, j: sp.Poly(F, *fv, *gv).coeff_monomial(fv[i] * gv[j]))
M = [mat(F) for F in C]
R = [m.T.subs(w, 1 - w) for m in M]
vec = lambda m: list(m)
A = sp.Matrix([vec(m) for m in M]); Bm = sp.Matrix([vec(m) for m in R])
print('rank over Q(w): own', A.rank(simplify=True), 'joint with reflected', A.col_join(Bm).rank(simplify=True))
