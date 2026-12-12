"""Check the integration-by-parts identities used for the membership S g in W' (round6 README) on random
polynomials vanishing at 0 (degree <= 6), with B(f,g) = int_0^1 f(t) g(1-t) dt and K from README Section 1."""
import sympy as sp, random
t, z = sp.symbols('t z')
random.seed(1)
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
B = lambda f, g: sp.integrate(sp.expand(sp.sympify(f)*sp.sympify(g).subs(t, 1 - t)), (t, 0, 1))
J = lambda f: sp.integrate(f, (t, 0, t))
rp = lambda: sum(sp.Rational(random.randint(-9, 9), random.randint(1, 5))*t**k for k in range(1, 7))
assert all(B(K, t**j) == 0 for j in range(1, 7)) and sp.diff(K, t).subs(t, 0) == 1 and B(K, 1) == sp.Rational(1, 56)
for _ in range(3):
    g, h, f = rp(), rp(), rp()
    d = lambda p: sp.diff(p, t)
    assert B(t*d(g), J(h)) == B(g, (1 - t)*h - J(h))
    assert B(d(g), J(h)) == B(g, h)
    assert B(d(K), J(h)) == B(K, h) == 0
    assert B(d(K), g) == d(g).subs(t, 0)/56
    v = (t - z)*d(f) + z*d(f).subs(t, 0)*d(K)
    assert sp.expand(J(v) - ((t - z)*f - J(f) + z*d(f).subs(t, 0)*K)) == 0
print('integration-by-parts identities hold on random examples')
