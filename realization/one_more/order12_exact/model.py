"""Reduced polynomial model of the 'linear-problem' system of realization/checks/one_more_order12_nonlinear/CHECK.md
(Sections 2-3; code: halves.py there), found here:
  scaled left nodes v_i = x_i/a (i = 6, 8, 9, 10), tau = t/a, functionals on tau P_5;
  Dh(v) = v^3(6v^2 - 15v + 10), Dh8 = Dh(v8) - 30(v8 - v6) v8^2 (v8 - 1)^2;
  zeta7 = delta_v6 - Dh(v6) delta_1, zeta8 = delta_v8 - Dh8 delta_1 (on tau P_4), V8 = their common kernel.
  E1 (stage 9: J V8 + (tau - v9) V8 has dimension 5) has the factor v9 (v9 - v8) and one bilinear factor E1 below
     [X, factorization by sympy].  On E1 = 0, nu9 = D_v6 - Dh(v6) D_1 + gam D_0 with gam given by GAM below [X].
  phi0 = D_0, phi1 = D_v6 - Dh(v6) D_1 (= nu9 - gam D_0 ...), phi2 = D_v8 - Dh8 D_1,
  phi3 = D2_v6 - Dh(v6) D2_1 + gam D2_0 (D2 = second derivative), so phi_i o J = 0, zeta7, zeta8, nu9 on tau P_4.
  nu10 = mu0 phi0 + mu2 phi2 + phi3 (normalization mu1 = 0, mu3 = 1); it must satisfy
     nu10 o (tau - v10) = k1 zeta7 + k2 zeta8 + k3 nu9 on tau P_4.
  E2: nu9(Lt) = 0, E3: nu10(Lt) = 0, Lt(tau) = (tL)(a tau).
  f5 = sum_k p_k tau^k (p5 = 1) with zeta7, zeta8, nu9, nu10 (f5) = 0.
  join (absolute variable t, s = 1 - t): F(t) = a^5 f5(t/a); pair(w, J F) = pair(w, (t - x11) F) = 0 for
     w in {30 J q^2, (s - h8) q^2, (1 + rho s) q q' + sig q^2}, q = s(s - d).
Unknowns (20): v6 v8 v9 gam a v10 mu0 mu2 k1 k2 k3 p1 p2 p3 p4 d x11 h8 rho sig; 19 equations (a curve)."""
import sympy as sp
from math import factorial
tau, t, s = sp.symbols('tau t s')
v6, v8, v9, gam, a, v10, mu0, mu2, k1, k2, k3, d, x11, h8, rho, sig = sp.symbols('v6 v8 v9 gam a v10 mu0 mu2 k1 k2 k3 d x11 h8 rho sig')
p1, p2, p3, p4 = Pp = sp.symbols('p1:5')
VARS = [v6, v8, v9, gam, a, v10, mu0, mu2, k1, k2, k3, p1, p2, p3, p4, d, x11, h8, rho, sig]
LEG = [(-1)**(6+k)*factorial(6+k)//(factorial(k)**2*factorial(6-k))*k for k in range(1, 7)]   # tL = sum LEG[k-1] t^k
Dh = lambda v: v**3*(6*v**2-15*v+10)
DH6 = Dh(v6); DH8 = Dh(v8)-30*(v8-v6)*v8**2*(v8-1)**2
E1 = 6*v6**3*v8*v9 - 6*v6**3*v8 - 6*v6**3*v9 + 6*v6**3 - 15*v6**2*v8*v9 + 15*v6**2*v8 + 15*v6**2*v9 - 14*v6**2 + 10*v6*v8*v9 - 11*v6*v8 - 11*v6*v9 + 10*v6 + v8*v9
GAMN = (v6 - 1)**3*(v6 - v8)*(v8 - 1)*(6*v6**2 - 15*v6 + 10); GAMD = v8*(6*v6**2*v8 - 6*v6**2 - 15*v6*v8 + 14*v6 + 11*v8 - 10)
def ev(Q, x): return Q.subs(tau, x)
def D1(Q, x): return sp.diff(Q, tau).subs(tau, x)
def D2(Q, x): return sp.diff(Q, tau, 2).subs(tau, x)
zeta7 = lambda Q: ev(Q, v6)-DH6*ev(Q, 1)
zeta8 = lambda Q: ev(Q, v8)-DH8*ev(Q, 1)
nu9 = lambda Q: D1(Q, v6)-DH6*D1(Q, 1)+gam*D1(Q, 0)
nu10 = lambda Q: mu0*D1(Q, 0)+mu2*(D1(Q, v8)-DH8*D1(Q, 1))+(D2(Q, v6)-DH6*D2(Q, 1)+gam*D2(Q, 0))
Lt = sum(L*a**(k+1)*tau**(k+1) for k, L in enumerate(LEG))
beta = lambda i, j: sp.Rational(factorial(i)*factorial(j), factorial(i+j+1))
def pair(g, f):
    gc = sp.Poly(sp.expand(g), s).all_coeffs()[::-1]; fc = sp.Poly(sp.expand(f), t).all_coeffs()[::-1]
    return sum(gi*fj*beta(i, j) for i, gi in enumerate(gc) for j, fj in enumerate(fc))
def num(e):
    n, _ = sp.fraction(sp.together(sp.expand(e))); return sp.expand(n)
def equations():
    E = [E1, sp.expand(gam*GAMD-GAMN), sp.expand(nu9(Lt))]
    E += [sp.expand(nu10(sp.expand((tau-v10)*tau**k))-k1*zeta7(tau**k)-k2*zeta8(tau**k)-k3*nu9(tau**k)) for k in range(1, 6)]
    E.append(sp.expand(nu10(Lt)))
    f5 = sum(pk*tau**(k+1) for k, pk in enumerate(Pp))+tau**5
    E += [sp.expand(fun(f5)) for fun in (zeta7, zeta8, nu9, nu10)]
    q = s*(s-d)
    om = [s**3*(6*s**2-15*d*s+10*d**2), (s-h8)*q**2, (1+rho*s)*q*sp.diff(q, s)+sig*q**2]
    F = sp.expand(a**5*f5.subs(tau, t/a)); JF = sp.integrate(F, (t, 0, t)); F2 = sp.expand((t-x11)*F)
    for w in om:
        for f in (JF, F2): E.append(num(pair(w, f)))
    return E
NONZERO = [a, v6, v8, v6-1, v8-1, v6-v8, d, v9, v9-v8, v9-v6, v9-1, v10-v9, GAMD]
if __name__ == '__main__':
    E = equations(); print(len(E), 'equations')
    print([(sp.Poly(e, *VARS).total_degree(), len(sp.Poly(e, *VARS).terms())) for e in E])
