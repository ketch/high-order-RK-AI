"""Claim 3(b): independent central columns (3) of README Section 6 force w != 0 (and, reflected, w != 1).

At w = 0 the columns (t-w)f, t(t-w)f, (t-w)Jf, J^2 f of a quintic f in V_5 all have zero coefficient of t,
while K has coefficient 1; if the four were independent they would span U_7(13) (dimension four, polynomial
map injective), which contains K. Checked symbolically for generic f in V_5; control at generic w != 0.
"""
import sympy as sp

t, w = sp.symbols("t w")
F = sp.symbols("f1:6")
f = sum(F[i] * t**(i + 1) for i in range(5))
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
J = lambda p: sp.integrate(p, (t, 0, t))
cols = lambda w0: [(t - w0)*f, t*(t - w0)*f, (t - w0)*J(f), J(J(f))]
lin = [sp.Poly(sp.expand(c), t).coeff_monomial(t) for c in cols(0)]
print("linear coefficients of the four columns at w = 0:", lin)
print("linear coefficient of K:", sp.Poly(K, t).coeff_monomial(t))
assert all(x == 0 for x in lin)
# control: at w != 0 the linear coefficient of (t-w)f is -w f1, so K can lie in the span
lin_w = [sp.factor(sp.Poly(sp.expand(c), t).coeff_monomial(t)) for c in cols(w)]
print("linear coefficients at general w:", lin_w)
# control with a concrete quintic: rank of [4 columns] and [4 columns, K] at w = 0 for a random f
import random
random.seed(1)
vals = {F[i]: sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for i in range(5)}
rows = lambda ps: sp.Matrix([[sp.Poly(sp.expand(p.subs(vals)), t).coeff_monomial(t**k) for k in range(1, 8)] for p in ps])
print("random f at w=0: rank of columns", rows(cols(0)).rank(), "; with K", rows(cols(0) + [K]).rank())
print("ALL OK")
