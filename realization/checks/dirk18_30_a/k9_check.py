"""k9_check.py: independent check of K9 (Proposition 1(c) of dirk/order18_30/NOTES.md), exact (sympy).
K9 = t*L8(t), L8 of degree 8 orthogonal to P_7 for the weight t(1-t) on [0,1], L8(0) = 1.
Built here from the Jacobi polynomial P_8^(1,1)(1-2t) (orthogonal for (1-x)(1+x) on [-1,1]), not by solving equations.
Checks: the printed coefficients; <K9> = 1/90; <t^a K9> = 1/90 for a = 0..8 (the moments forced by b C^a e = b_30);
all coefficients of t^1..t^9 nonzero; gcd(K9, J K9) = t; K9 not in t^2 P; the Legendre polynomial of degree 9 is
nonzero at 1 (used in (d)); Q(x) = sum K9_j j! x^(j-1) of (KK) has Q(0) = 1."""
from sympy import symbols, jacobi, expand, Poly, integrate, Rational, gcd, legendre, factorial, simplify
t = symbols('t')
L8 = expand(jacobi(8, 1, 1, 1-2*t)); L8 = expand(L8/L8.subs(t, 0))
K9 = Poly(expand(t*L8), t)
note = Poly(t - 44*t**2 + 616*t**3 - 4004*t**4 + 14014*t**5 - 28028*t**6 + 32032*t**7 - 19448*t**8 + 4862*t**9, t)
print('K9 =', K9.as_expr())
print('equal to the polynomial printed in the note:', K9 == note)
for a in range(8):
    assert integrate(t*(1-t)*L8*t**a, (t, 0, 1)) == 0
print('L8 orthogonal to t^0..t^7 for the weight t(1-t): True')
mom = [integrate(K9.as_expr()*t**a, (t, 0, 1)) for a in range(10)]
print('<t^a K9>, a = 0..9:', mom)
assert all(m == Rational(1, 90) for m in mom[:9]) and mom[9] != Rational(1, 90)
coef = [K9.coeff_monomial(t**j) for j in range(1, 10)]
print('coefficients of t^1..t^9:', coef, ' all nonzero:', all(c != 0 for c in coef), ' constant term:', K9.coeff_monomial(1))
JK9 = Poly(integrate(K9.as_expr(), (t, 0, t)), t)
print('gcd(K9, J K9) =', gcd(K9, JK9).as_expr())
print('K9 not in t^2 P (coefficient of t is', coef[0], ')')
print('Legendre P_9 shifted to [0,1] at t = 1:', legendre(9, 2*1-1))
Q = sum(coef[j-1]*factorial(j)*symbols('x')**(j-1) for j in range(1, 10))
print('Q(x) of (KK) =', expand(Q), ' Q(0) =', Q.subs(symbols('x'), 0))
