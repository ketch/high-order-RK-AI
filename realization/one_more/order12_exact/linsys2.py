"""Scaled polynomial form of the 9 'linear-problem' equations of CHECK.md Sections 2-3
(realization/checks/one_more_order12_nonlinear/halves.py).  Left nodes relative to a: x6 = a v6, x8 = a v8,
x9 = a v9, x10 = a v10; x11 is absolute.
  Dh(v) = v^3 (6v^2 - 15v + 10)  (= 30 int_0^v (t(t-1))^2 dt),  Dh8 = Dh(v8) - 30 (v8 - v6) v8^2 (v8 - 1)^2,
  z7_k = v6^k - Dh(v6), z8_k = v8^k - Dh8 (k = 1..5): the conditions zeta_7, zeta_8 on tau P_4 (tau = t/a).
  nu9 (scaled moments m_1..m_6, m_6 = 1): m_(k+1) = (k+1)(l1 z7_k + l2 z8_k), m_(k+1) - v9 m_k = l3 z7_k + l4 z8_k,
      sum_k L_k a^k m_k = 0 (nu9(tL) = 0).
  nu10 (n_1 = 1, n_6 = 0): n_(k+1) = (k+1)(u1 z7_k + u2 z8_k + u3 m_k), n_(k+1) - v10 n_k = u4 z7_k + u5 z8_k + u6 m_k,
      sum_k L_k a^k n_k = 0.
  f5(t) = sum_k p_k (t/a)^k, p_5 = 1: z7(p) = z8(p) = 0, sum m_k p_k = sum n_k p_k = 0.
  join: pair(w, J F) = pair(w, (t-x11) F) = 0, F = a^5 f5, w in <30 J q^2, (s-h8) q^2, (1+rho s) q q' + sig q^2>, q = s(s-d).
Unknowns (25): a v6 v8 v9 v10 m1 l1..l4 u1..u6 p1..p4 d h8 rho sig x11.  Equations: 24."""
import sympy as sp
from math import factorial
t, s = sp.symbols('t s')
a, v6, v8, v9, v10, d, h8, rho, sig, x11 = sp.symbols('a v6 v8 v9 v10 d h8 rho sig x11')
m1, l1, l2, l3, l4 = sp.symbols('m1 l1 l2 l3 l4')
U = sp.symbols('u1:7'); Pp = sp.symbols('p1:5')
VARS = [a, v6, v8, v9, v10, m1, l1, l2, l3, l4, *U, *Pp, d, h8, rho, sig, x11]
LEG = [(-1)**(6+k)*factorial(6+k)//(factorial(k)**2*factorial(6-k))*k for k in range(1, 7)]   # tL = sum LEG[k-1] t^k
Dh = lambda v: v**3*(6*v**2-15*v+10)
Dh8 = Dh(v8)-30*(v8-v6)*v8**2*(v8-1)**2
z7 = [sp.expand(v6**k-Dh(v6)) for k in range(1, 6)]
z8 = [sp.expand(v8**k-Dh8) for k in range(1, 6)]
beta = lambda i, j: sp.Rational(factorial(i)*factorial(j), factorial(i+j+1))
def pair(g, f):
    gc = sp.Poly(sp.expand(g), s).all_coeffs()[::-1]; fc = sp.Poly(sp.expand(f), t).all_coeffs()[::-1]
    return sum(gi*fj*beta(i, j) for i, gi in enumerate(gc) for j, fj in enumerate(fc))
def parts():
    m = [m1]+[(k+1)*(l1*z7[k-1]+l2*z8[k-1]) for k in range(1, 6)]
    n = [sp.Integer(1)]+[(k+1)*(U[0]*z7[k-1]+U[1]*z8[k-1]+U[2]*m[k-1]) for k in range(1, 6)]
    p = list(Pp)+[sp.Integer(1)]
    return m, n, p
def equations():
    m, n, p = parts(); E = []
    E.append(m[5]-1)
    E += [m[k]-v9*m[k-1]-(l3*z7[k-1]+l4*z8[k-1]) for k in range(1, 6)]
    E.append(sum(L*a**(k+1)*mk for k, (L, mk) in enumerate(zip(LEG, m))))
    E.append(n[5])
    E += [n[k]-v10*n[k-1]-(U[3]*z7[k-1]+U[4]*z8[k-1]+U[5]*m[k-1]) for k in range(1, 6)]
    E.append(sum(L*a**(k+1)*nk for k, (L, nk) in enumerate(zip(LEG, n))))
    E += [sum(z[k]*p[k] for k in range(5)) for z in (z7, z8)]
    E += [sum(mm[k]*p[k] for k in range(5)) for mm in (m, n)]
    q = s*(s-d)
    om = [s**3*(6*s**2-15*d*s+10*d**2), (s-h8)*q**2, (1+rho*s)*q*sp.diff(q, s)+sig*q**2]
    F = sum(p[k]*a**(4-k)*t**(k+1) for k in range(5))                      # a^5 f5
    JF = sp.integrate(F, (t, 0, t)); F2 = sp.expand((t-x11)*F)
    for w in om:
        for f in (JF, F2): E.append(pair(w, f))
    out = []
    for e in E:
        num, den = sp.fraction(sp.together(sp.expand(e))); out.append(sp.expand(num))
    return out
if __name__ == '__main__':
    E = equations(); print(len(E), 'equations')
    print([(sp.Poly(e, *VARS).total_degree(), len(sp.Poly(e, *VARS).terms())) for e in E])
