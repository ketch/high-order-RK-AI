"""Reduced form of the linear-problem system (model.py) in the unknowns v8, a, v10, d for a FIXED v6 (or symbolic):
v9, gam rational in (v6, v8); E2: nu9(Lt) = 0; E3: 3 x 3 determinant (nu10 in span(phi0, phi2, phi3), see model.py);
f5 = nu10(f2) f1 - nu10(f1) f2 (B5 = <f1, f2>); GA = <w1, JF>, GB = consistency of h8 with x11 eliminated.
Returns numerators and a list of denominators/nondegeneracy factors for saturation."""
import sympy as sp
from math import factorial
from model import LEG, Dh, beta
tau, t, s = sp.symbols('tau t s')
v8, a, v10, d = sp.symbols('v8 a v10 d')
def build(v6):
    DH6 = Dh(v6); DH8 = Dh(v8)-30*(v8-v6)*v8**2*(v8-1)**2
    R9n = v6*(6*v6**2*v8 - 6*v6**2 - 15*v6*v8 + 14*v6 + 11*v8 - 10); R9d = (6*v6**3*v8 - 6*v6**3 - 15*v6**2*v8 + 15*v6**2 + 10*v6*v8 - 11*v6 + v8)
    Gn = (v6 - 1)**3*(v6 - v8)*(v8 - 1)*(6*v6**2 - 15*v6 + 10); Gd = v8*(6*v6**2*v8 - 6*v6**2 - 15*v6*v8 + 14*v6 + 11*v8 - 10)
    gam = Gn/Gd
    D1 = lambda Q, x: sp.diff(Q, tau).subs(tau, x)
    D2 = lambda Q, x: sp.diff(Q, tau, 2).subs(tau, x)
    phi0 = lambda Q: D1(Q, 0)
    phi2 = lambda Q: D1(Q, v8)-DH8*D1(Q, 1)
    phi3 = lambda Q: D2(Q, v6)-DH6*D2(Q, 1)+gam*D2(Q, 0)
    nu9 = lambda Q: D1(Q, v6)-DH6*D1(Q, 1)+gam*D1(Q, 0)
    P = sp.diff(sum(L*t**(k+1) for k, L in enumerate(LEG)), t)          # (tL)'
    E2 = sp.together(P.subs(t, a*v6)-DH6*P.subs(t, a)+gam*P.subs(t, 0))
    Nn = sp.expand(tau*(tau-1)*(tau-v6)*(tau-v8))
    lag = lambda x, y, z: tau*(tau-y)*(tau-z)/(x*(x-y)*(x-z))
    l = sp.together(lag(1, v6, v8)+DH6*lag(v6, 1, v8)+DH8*lag(v8, 1, v6)); l = sp.expand(sp.fraction(l)[0])
    e = [sp.together(nu9(Q)) for Q in (Nn, tau*Nn, l)]
    f1 = sp.expand(e[2]*Nn-e[0]*l); f2 = sp.expand(e[2]*tau*Nn-e[1]*l)
    Lt = sum(L*a**(k+1)*tau**(k+1) for k, L in enumerate(LEG))
    rows = [[fn(sp.expand((tau-v10)*f)) for fn in (phi0, phi2, phi3)] for f in (f1, f2)]
    M3 = sp.Matrix(rows+[[phi0(Lt), phi2(Lt), phi3(Lt)]])
    E3 = M3.det(method='berkowitz')
    # (mu0, mu2) by Cramer: rows[j][0] mu0 + rows[j][1] mu2 = -rows[j][2]
    Dl = rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    m0 = -(rows[0][2]*rows[1][1]-rows[0][1]*rows[1][2]); m2 = -(rows[0][0]*rows[1][2]-rows[0][2]*rows[1][0])   # mu = m/Dl
    nu10D = lambda Q: m0*phi0(Q)+m2*phi2(Q)+Dl*phi3(Q)                    # Dl * nu10
    f5 = nu10D(f2)*f1-nu10D(f1)*f2                                         # Dl * f5 (up to scaling)
    F = f5.subs(tau, t/a)
    JF = sp.integrate(F, (t, 0, t)) if False else None
    return dict(E2=E2, E3=E3, F=F, Dl=Dl, e=e, R9=(R9n, R9d), G=(Gn, Gd))
def pairing_eqs(F):
    """GA, GB for a polynomial F(t) (coefficients in any ring)"""
    Fp = sp.Poly(F, t); fc = Fp.all_coeffs()[::-1]
    JFc = [0]+[c/(k+1) for k, c in enumerate(fc)]; tFc = [0]+fc
    q = s*(s-d)
    def pr(g, coeffs):
        gc = sp.Poly(sp.expand(g), s).all_coeffs()[::-1]
        return sum(gi*fj*beta(i, j) for i, gi in enumerate(gc) for j, fj in enumerate(coeffs))
    w1 = s**3*(6*s**2-15*d*s+10*d**2); q2 = q**2; sq2 = s*q**2
    GA = pr(w1, JFc)
    GB = (pr(q2, JFc)*pr(sq2, tFc)-pr(sq2, JFc)*pr(q2, tFc))*pr(w1, fc)-pr(w1, tFc)*(pr(q2, JFc)*pr(sq2, fc)-pr(sq2, JFc)*pr(q2, fc))
    return GA, GB, [pr(q2, JFc), pr(w1, fc)]
