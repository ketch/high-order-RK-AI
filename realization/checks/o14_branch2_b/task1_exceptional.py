"""Task 1: the exceptional II-beta locus e = p = 0 (both stage-nine rows' J^2 q4 moments vanish)."""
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
print('gcd(e,p) =', sp.factor(sp.gcd(e, p)))
R = sp.factor(sp.resultant(e, p, x))
print('Res_x(e,p) =', R)
for fac, mult in sp.factor_list(sp.resultant(e, p, x))[1]:
    if sp.degree(fac, k) == 0: continue
    if fac in (k, k-1): continue
    # gcd in x over Q[k]/fac
    ge = sp.Poly(e, x); gp = sp.Poly(p, x)
    # use a groebner basis for the ideal (e,p,fac)
    G = sp.groebner([e, p, fac], x, k, order='lex')
    print('factor', fac, 'mult', mult, '->', list(G))

# I-beta: F_j = j + d[j=1], q4 = t^2 (t-1)^2, variables (x, d)
d = sp.symbols('d')
F = {j: j + (d if j == 1 else 0) for j in range(1, 8)}
q4 = t**2*(t-1)**2
A = {1: sp.Integer(1)}; P = {1: sp.Integer(0)}
for j in range(1, 7):
    A[j+1] = x*A[j]; P[j+1] = sp.expand(x*P[j]+F[j])
J2 = sp.Poly(sp.expand(J(J(q4, t), t)), t)
e = sp.expand(sum(c*A[m[0]] for m, c in zip(J2.monoms(), J2.coeffs())))
p = sp.expand(sum(c*P[m[0]] for m, c in zip(J2.monoms(), J2.coeffs())))
print('I-beta: e =', sp.factor(e), '; p =', sp.factor(p))
print('I-beta groebner(e,p):', list(sp.groebner([e, p], d, x, order='lex')))
