"""k9_own.py (check B, Section 1(c) of dirk/order18_30/NOTES.md). Exact, sympy.
K9 = t*L8(t), deg L8 = 8, <t(1-t) L8 t^a> = 0 for a <= 7, L8(0) = 1, <f> = integral over [0,1].
Derived here from the defining conditions of the proof of Prop. 1(c): P(0) = 0, deg P <= 9, <t^a P> equal for a = 0..8."""
import sympy as sp
t = sp.symbols('t')
cs = sp.symbols('q0:9')
Q = sum(c * t**i for i, c in enumerate(cs))
eqs = [sp.integrate(t * (1 - t) * Q * t**a, (t, 0, 1)) for a in range(8)] + [Q.subs(t, 0) - 1]
sol = sp.solve(eqs, cs, dict=True)
assert len(sol) == 1
K9 = sp.expand(t * Q.subs(sol[0]))
print('K9 =', K9)
note = t - 44*t**2 + 616*t**3 - 4004*t**4 + 14014*t**5 - 28028*t**6 + 32032*t**7 - 19448*t**8 + 4862*t**9
print('equal to the note:', sp.expand(K9 - note) == 0)
co = sp.Poly(K9, t).all_coeffs()[::-1]
print('coefficients t^0..t^9:', co, ' all of t^1..t^9 nonzero:', all(c != 0 for c in co[1:]))
mom = [sp.integrate(t**a * K9, (t, 0, 1)) for a in range(10)]
print('<t^a K9>, a = 0..9:', mom)
assert all(m == sp.Rational(1, 90) for m in mom[:9])
JK9 = sp.integrate(K9, (t, 0, t))
print('gcd(K9, J K9) =', sp.gcd(K9, JK9))
print('K9 in t^2 P?', sp.expand(K9).coeff(t, 1) == 0)
# Jacobi check: L8(t) proportional to P_8^(1,1)(2t-1)
x = sp.symbols('x')
jac = sp.jacobi(8, 1, 1, 2 * t - 1)
print('L8 / P8^(1,1)(2t-1) constant:', sp.simplify(sp.expand(K9 / t) / sp.expand(jac)))
# Section 1(d): Legendre of degree 9 at 1
leg = sp.legendre(9, 2 * t - 1)
print('shifted Legendre P9(1) =', leg.subs(t, 1), '; orthogonal to t^a, a<=8:', all(sp.integrate(leg * t**a, (t, 0, 1)) == 0 for a in range(9)))
# (KK): Q(x) = sum_j K9_j j! x^(j-1)
X = sp.symbols('X')
Qx = sum(co[j] * sp.factorial(j) * X**(j - 1) for j in range(1, 10))
print('Q(x) =', sp.expand(Qx))
print('Q factored over Q:', sp.factor(Qx))
print('real roots of Q:', [sp.N(r, 12) for r in sp.Poly(Qx, X).real_roots()])
# the proof of 1(c): <t^a (1-t) P> = 0 for a<=7 and P(0)=0 => P = c K9; dimension of solution space
cs2 = sp.symbols('p0:10'); P = sum(c * t**i for i, c in enumerate(cs2))
eq2 = [sp.integrate(t**a * (1 - t) * P, (t, 0, 1)) for a in range(8)] + [P.subs(t, 0)]
M = sp.Matrix([[sp.diff(e, c) for c in cs2] for e in eq2])
print('dimension of {P: deg<=9, P(0)=0, <t^a(1-t)P>=0, a<=7}:', 10 - M.rank())
