"""Exact checks of the identities and one-variable inequalities in the proof that 6 stages are not enough at order 5
(NOTES.md, Section 4). Run: python3 check_order5_lower.py"""
import sympy as sp
from sympy import Rational as Q, symbols, factor, simplify, integrate, sqrt, real_roots, Poly, together, fraction
g, x, t, a, d, T = symbols('g x t a d T')          # a: node c4 (q=3) or c3 (q=4); d: node c6; x: node c5
K = lambda y: 1-4*y+5*y**2
q = lambda y: 3-12*y+10*y**2
r1 = integrate((1-t)*t*(t-g), (t, 0, 1)); r3 = integrate((1-t)*t**2*(t-g), (t, 0, 1))
# r2 = b C A w, r4 = b A^2 w with w = c(c-g)
Jw = t**3/3-g*t**2/2
r2 = integrate(t*Jw, (t, 0, 1)); r4 = integrate((1-t)*Jw, (t, 0, 1))
assert simplify(r1-integrate(Jw, (t, 0, 1))) == 0
assert [simplify(u) for u in (r1-(1-2*g)/12, r2-(8-15*g)/120, r3-(3-5*g)/60, r4-(2-5*g)/120)] == [0]*4
N = integrate(t*(t-a)*(t-d), (t, 0, 1)); M = integrate(t**2*(t-a)*(t-d), (t, 0, 1))      # c5 = M/N
F = r4*(M-g*N)+(r3-a*r1)*(d*r1-r2)
assert simplify(F-(1-d)*(2*K(g)*a-g)/1440) == 0
S = lambda y: integrate((1-t)*t*(t-a)*(t-y), (t, 0, 1))
assert simplify(S(M/N)*N+(1-d)*q(a)/720) == 0
# q = 4: g(g-a) S N = a F
E = g*(g-a)*S(M/N)*N-a*F; th = symbols('theta')
assert simplify(E*1440+(1-d)*g**2*((2*th-3)*(th-2+8*g*th-10*g**2*th**2)).subs(th, a/g)) == 0
assert simplify((r3-a*r1).subs(a, g/(2*K(g)))-(2-5*g)*q(g)/(120*K(g))) == 0
rad = [(6-sqrt(6))/10, (6+sqrt(6))/10]
def positive_on(f, lo, hi, closed=True):
    """f rational in g, no pole and no zero on [lo,hi] (hi may be oo), positive at a sample point"""
    n, e = fraction(together(f))
    for h in (n, e):
        for r in real_roots(Poly(sp.expand(h), g)) if h.has(g) else []:
            assert not (r >= lo and r <= hi) if closed else not (r > lo and r < hi), (f, r)
    s = lo+1 if hi == sp.oo else (lo+hi)/2
    assert f.subs(g, s).evalf(30) > 0; return True
rho = r2/r1; rhop = r3/r1
# ranges: c4 = g/(2K) <= 2g iff g <= 3/10 or g >= 1/2; w4 > 0 iff 8g-1-10g^2 > 0
assert set(sp.solve(4*K(g)-1, g)) == {Q(3,10), Q(1,2)}
g0 = (4-sqrt(6)*Q(2,3))/10; assert simplify(3*K(g0)-1) == 0 and simplify(g0-Q(2,3)*rad[0]) == 0
assert simplify(rho.subs(g, g0)-rad[1]) == 0
# case (i): g in [g0, 3/10]: f > 1 and c4 f/(f-1) < rho(g)
c4 = g/(2*K(g)); TH = 1/(2*K(g)); f = (Q(3,2)*TH-1)/(TH*(TH-1)*q(g))
positive_on(f-1, g0, Q(3,10)); positive_on(rho-c4*f/(f-1), g0+Q(1,10**4), Q(3,10))
n, e = fraction(together(rho-c4*f/(f-1))); print('case (i) margin:', [(v, sp.N((rho-c4*f/(f-1)).subs(g, v), 6)) for v in (g0, Q(27,100), Q(3,10))])
positive_on(rho-c4*f/(f-1), g0, Q(3,10))
# last case, rad2 < g <= 101/100: E(c5) > 0 at c5 = rho'(g) and at c5 = rho(g); E is concave in c5
Ec = lambda y: g*(g-y)*(y-c4)-c4*y*q(g)*(g-c4)
for y in (rhop, rho):
    print('last case:', factor(Ec(y))); positive_on(Ec(y), rad[1], Q(101,100), closed=False)
# last case, g >= 101/100: c^2-(rho+rho')c+(rho'-c4)rad2+rho c4 has negative discriminant
disc = 4*((rhop-c4)*Q(8449,10000)+rho*c4)-(rho+rhop)**2; assert rad[1] > Q(8449,10000)
positive_on(disc, Q(101,100), sp.oo); positive_on(rhop-c4, Q(101,100), sp.oo)
print('last case, discriminant:', [sp.N(disc.subs(g, v), 5) for v in (Q(101,100), 2, 100)])
# case (3,2), i = 5: b5 x^2 (x/12-1/20) > max of Delta(tau), x = rad[1]
X = rad[1]; b5 = (16-sqrt(6))/36
assert simplify(b5*X+(16+sqrt(6))/36*rad[0]-Q(1,2)) == 0
m = lambda k: {1: Q(1,6), 2: Q(1,12), 3: Q(1,20)}[k]-T*X**k
Del = sp.expand(3*m(2)**2-2*m(1)*m(3)); assert simplify(Del.coeff(T, 2)-X**4) == 0
tmax = sp.solve(sp.expand(m(1)*m(3)-m(2)**2), T); assert len(tmax) == 1
lhs = b5*X**2*(X/12-Q(1,20)); print('case (3,2):', sp.N(lhs, 6), '>', sp.N(Del.subs(T, 0), 6), sp.N(Del.subs(T, tmax[0]), 6))
assert lhs > Del.subs(T, 0) and (lhs-Del.subs(T, tmax[0])).evalf(30) > 0
# q = 4, c5 = g: 20g^2-25g+9 > 0
assert sp.discriminant(20*g**2-25*g+9, g) < 0
print('all checks passed')
