"""Exact identities (sympy) used in CHECK.md, Sections 3 and 4."""
import sympy as S
t, k, D, e = S.symbols('t k D e'); J = lambda f: S.expand(S.integrate(S.expand(f), (t, 0, t)))
u = t*(t-1)*(t-S.Rational(1, 2))*(t-k); h = J(u); ph = S.Poly(h, t); v = t+e*sum(ph.coeff_monomial(t**j)*t**j/(j-1) for j in range(2, 6)); z = lambda x: S.expand(x) == 0
print('e h = t v\' - v:', z(t*S.diff(v, t)-v-e*h), '; e Jh = t v - 2 Jv:', z(e*J(h)-t*v+2*J(v)), '; e J(th) = t^2 v - 3 J(tv):', z(e*J(t*h)-t**2*v+3*J(t*v)))
a = k**3*(10-15*k+6*k**2); n7 = lambda f: f.subs(t, k)-a*f.subs(t, 1); ek = (72*k**3-108*k**2+12*k+12)/(6*k**4-10*k**3+3*k**2)
print('nu_7(h) = 0:', z(n7(h)), '; nu_7(v0) = 0 for the stated e:', S.simplify(n7(S.expand(v)).subs(e, ek)) == 0)
v = t-2*(D+1)*t**3+2*(D+1)*t**4-S.Rational(3, 5)*(D+1)*t**5; o = J(v); B = [o, t*o, t**2*o, J(o), t*J(o), J(J(o)), v, t*v]
M = S.Matrix([[S.Poly(S.expand(f), t).coeff_monomial(t**i) for i in range(1, 9)] for f in B]); print('right half: determinant of om, z om, z^2 om, Jom, z Jom, J^2 om, v, zv in the basis z..z^8:', S.factor(M.det()))
