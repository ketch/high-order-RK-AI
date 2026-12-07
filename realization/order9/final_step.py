"""Exact check (over Q) of the hand computation that ends Step 5 of PROOF.md.  Run: python3 final_step.py"""
from sympy import symbols, Rational as R, integrate, Poly, resultant, expand, groebner, factor
T, a, Z, X = symbols('T a Z X')
wt = R(1, 4) - T**2                       # t(1-t) with T = t - 1/2
ip = lambda f, g: integrate(expand(wt*f*g), (T, -R(1, 2), R(1, 2)))
pi3 = T**3 - R(3, 28)*T
pi4 = T**4 - T**2/6 + R(1, 336)
assert all(ip(pi3, T**k) == 0 for k in range(3)) and all(ip(pi4, T**k) == 0 for k in range(4))
assert resultant(pi3, pi4, T) != 0        # coprime
# t(1-t) * t^2 (1-t)^2 has nonzero integral (case a_76 = 0)
assert ip(wt, wt) == R(1, 140)
# case c_6 = c_7, c = 1 + a, c' = a: roots a+1/2, a-1/2, a/2, Z in the variable T
Q = expand((T - a - R(1, 2))*(T - a + R(1, 2))*(T - a/2)*(T - Z))
conds = [expand(ip(Q, T**k)) for k in range(3)]
G = groebner(conds, a, Z, order='grevlex')
print('ideal of the three orthogonality conditions:', G.exprs)
assert G.exprs == [1]
# the same by hand: with X = a^2, r = a Z/2
q1 = 168*X**2 - 49*X + 3
q2 = 231*X**2 - 68*X + 1
lam = -(a/2 + Z + 2*a)
D = Poly(Q - pi4 - lam*pi3, T).all_coeffs()   # T^2, T^1, T^0 coefficients
D = [expand(d) for d in D]
assert len(D) == 3
r = (R(1, 12) - 2*X)/5
sub = lambda e: expand(expand(e).subs(Z, 2*symbols('r')/a))
rr = symbols('r')
e2 = expand(sub(D[0]).subs(a**2, X)); assert expand(e2 - (5*rr + 2*X - R(1, 12))) == 0
e0 = expand(expand(sub(D[2])).subs(a**2, X).subs(rr, r)); print('T^0:', factor(e0))
e1 = expand(expand(a*sub(D[1])).subs(a**4, X**2).subs(a**2, X).subs(rr, r)); print('a*T^1:', factor(e1))
assert Poly(e0, X).monic() == Poly(q1, X).monic() and Poly(e1, X).monic() == Poly(q2, X).monic()
assert expand(168*q2 - 231*q1) == expand(-105*X - 525)
assert q1.subs(X, -5) != 0 and resultant(q1, q2, X) != 0
print('resultant of the two quadratics:', resultant(q1, q2, X))
print('OK')

# Remark on (8,10): cubics (t-c')(t-(1+c')/2)(t-c) and (t-c)(t-c/2)(t-c') would both equal pi3, so c = 1 + c' and the roots are a+1/2, a-1/2, a/2 in T.
Q8 = expand((T - a - R(1, 2))*(T - a + R(1, 2))*(T - a/2) - pi3)
assert groebner(Poly(Q8, T).all_coeffs(), a, order='grevlex').exprs == [1]
print('(8,10) remark OK')
