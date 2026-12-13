"""The stage-nine Hankel determinant det(N_{1+i+j}), 0<=i,j<=2, on the ordinary II-beta chart
(opening units, N = p A - e P), factored over Q (end_checks/README.md, 'stage-nine Hankel determinant')."""
import sympy as sp
from common import J
t, k, x = sp.symbols('t k x')
F = {j: k**j - k**3*(6*k**2-15*k+10) for j in range(1, 8)}
q4 = t*(t-1)*(t-sp.Rational(1, 2))*(t-k)
A = {1: sp.Integer(1)}; P = {1: sp.Integer(0)}
for j in range(1, 7):
    A[j+1] = x*A[j]; P[j+1] = sp.expand(x*P[j]+F[j])
J2 = sp.Poly(sp.expand(J(J(q4, t), t)), t)
e = sp.expand(sum(c*A[m[0]] for m, c in zip(J2.monoms(), J2.coeffs())))
p = sp.expand(sum(c*P[m[0]] for m, c in zip(J2.monoms(), J2.coeffs())))
N = {j: sp.expand(p*A[j] - e*P[j]) for j in range(1, 7)}
Hk = sp.Matrix(3, 3, lambda i, j: N[1+i+j])
print(sp.factor(Hk.det()))
