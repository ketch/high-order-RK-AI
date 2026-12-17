"""Exact identities of NOTES.md, Section 1 (sympy; about 20 s on one core).
(1) E1: for V8 = {P in tau P_4: P(v6) = Dh(v6) P(1), P(v8) = Dh8 P(1)} the 6 x 6 determinant of [J V8, (tau - v9) V8]
    factors as (nonzero factors) * v9 (v8 - v9) * E1(v6, v8, v9), E1 bilinear in (v8, v9).
(2) On E1 = 0: nu9 = D_v6 - Dh(v6) D_1 + gam D_0 kills J V8 and (tau - v9) V8, gam = GAMN/GAMD.
(3) Lambda_{JF}(g) = Lambda_F(J g) (integration by parts) and s J h = J(s h) + J J h, checked on monomials."""
import sympy as sp
tau, s = sp.symbols('tau s')
v6, v8, v9 = sp.symbols('v6 v8 v9')
Dh = lambda v: v**3*(6*v**2-15*v+10)
DH6 = Dh(v6); DH8 = Dh(v8)-30*(v8-v6)*v8**2*(v8-1)**2
Nn = tau*(tau-1)*(tau-v6)*(tau-v8)
lag = lambda x, y, z: tau*(tau-y)*(tau-z)/(x*(x-y)*(x-z))
l = sp.expand(sp.fraction(sp.together(lag(1, v6, v8)+DH6*lag(v6, 1, v8)+DH8*lag(v8, 1, v6)))[0])
B = [sp.expand(Nn), sp.expand(tau*Nn), l]
for P in B:
    assert sp.expand(P.subs(tau, v6)-DH6*P.subs(tau, 1)) == 0 and sp.expand(P.subs(tau, v8)-DH8*P.subs(tau, 1)) == 0 and P.subs(tau, 0) == 0
cols = [sp.Poly(sp.integrate(P, (tau, 0, tau)), tau) for P in B]+[sp.Poly(sp.expand((tau-v9)*P), tau) for P in B]
M = sp.Matrix([[c.coeff_monomial(tau**k) for c in cols] for k in range(1, 7)])
det = sp.factor(M.det(method='berkowitz'))
E1 = 6*v6**3*v8*v9 - 6*v6**3*v8 - 6*v6**3*v9 + 6*v6**3 - 15*v6**2*v8*v9 + 15*v6**2*v8 + 15*v6**2*v9 - 14*v6**2 + 10*v6*v8*v9 - 11*v6*v8 - 11*v6*v9 + 10*v6 + v8*v9
rest = sp.cancel(det/(v9*(v8-v9)*E1))
assert not rest.has(v9), rest
print('(1) det =', det)
print('    = v9 (v8 - v9) E1 *', sp.factor(rest), '  [X]')
GAMN = (v6 - 1)**3*(v6 - v8)*(v8 - 1)*(6*v6**2 - 15*v6 + 10); GAMD = v8*(6*v6**2*v8 - 6*v6**2 - 15*v6*v8 + 14*v6 + 11*v8 - 10)
R9 = sp.solve(E1, v9)[0]
def nu9(Q): Qd = sp.diff(Q, tau); return Qd.subs(tau, v6)-DH6*Qd.subs(tau, 1)+GAMN/GAMD*Qd.subs(tau, 0)
for P in B:
    assert sp.simplify(nu9(sp.integrate(P, (tau, 0, tau)))) == 0
    assert sp.simplify(nu9(sp.expand((tau-v9)*P)).subs(v9, R9)) == 0
print('(2) v9 =', sp.factor(R9), '; nu9 = D_v6 - Dh(v6) D_1 + gam D_0 kills J V8 and (tau - v9) V8, gam =', sp.factor(GAMN/GAMD), '  [X]')
F = sp.Function('F')
J = lambda h: sp.integrate(h.subs(s, sp.Symbol('u')), (sp.Symbol('u'), 0, s))
for k in range(0, 7):
    for j in range(0, 7):
        g = s**k; Ft = (1-s)**j                    # F(t) = t^j, so F(1-s) = (1-s)^j
        JF = sp.integrate(sp.Symbol('w')**j, (sp.Symbol('w'), 0, 1-s))   # (JF)(1-s)
        assert sp.integrate(sp.expand(g*JF), (s, 0, 1)) == sp.integrate(sp.expand(J(g)*Ft), (s, 0, 1))
    h = s**k
    assert sp.expand(s*J(h)-J(s*h)-J(J(h))) == 0
print('(3) Lambda_JF(g) = Lambda_F(J g) and s J h = J(s h) + J J h on monomials  [X]')
