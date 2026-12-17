"""Polynomial form of the 9 'linear-problem' equations of CHECK.md Sections 2-3 (realization/checks/one_more_order12_nonlinear),
with auxiliary unknowns that enter linearly.  Notation as in CHECK.md:
  left half: a, x6, x8, x9, x10 (nodes), x11; right half: d, h8, rho, sig.
  zeta7(P) = a^5 P(x6) - D(x6) P(a), zeta8(P) = a^5 P(x8) - D8 P(a) on tP_4  (D(x) = 30 int_0^x q^2, q = t(t-a)),
  so V8 = ker zeta7 cap ker zeta8.
  nu9 (moments m_1..m_6, m_6 = 1): nu9 o J = l1 zeta7 + l2 zeta8 and nu9 o (t-x9) = l3 zeta7 + l4 zeta8 on tP_4, nu9(tL) = 0.
  nu10 (moments n_1..n_6, n_1 = 1, n_6 = 0): nu10 o J = u1 zeta7 + u2 zeta8 + u3 nu9, nu10 o (t-x10) = u4 zeta7 + u5 zeta8 + u6 nu9, nu10(tL) = 0.
  f5 = sum_k p_k t^k (k = 1..5, p_5 = 1) in V8, nu9(f5) = nu10(f5) = 0.
  join: pair(w, J f5) = pair(w, (t-x11) f5) = 0 for w in Om = <30 J q^2, (s-h8) q^2, (1+rho s) q q' + sig q^2>, q = s(s-d),
        pair(g, f) = int_0^1 g(1-t) f(t) dt.
Unknowns (25): a x6 x8 x9 x10 m1 l1 l2 l3 l4 u1..u6 p1..p4 d h8 rho sig x11.  Equations: 24."""
import sympy as sp
from math import factorial
t = sp.Symbol('t')
a, x6, x8, x9, x10, d, h8, rho, sig, x11 = sp.symbols('a x6 x8 x9 x10 d h8 rho sig x11')
m1, l1, l2, l3, l4 = sp.symbols('m1 l1 l2 l3 l4')
U = sp.symbols('u1:7'); Pp = sp.symbols('p1:5')
VARS = [a, x6, x8, x9, x10, m1, l1, l2, l3, l4, *U, *Pp, d, h8, rho, sig, x11]
LEG = [(-1)**(6+k)*factorial(6+k)//(factorial(k)**2*factorial(6-k))*k for k in range(1, 7)]   # tL = sum LEG[k-1] t^k
Dx = lambda x: x**3*(6*x**2-15*a*x+10*a**2)
D8 = Dx(x8)-30*(x8-x6)*x8**2*(x8-a)**2
z7 = [a**5*x6**k-Dx(x6)*a**k for k in range(1, 6)]
z8 = [a**5*x8**k-D8*a**k for k in range(1, 6)]
def equations():
    E = []
    # nu9
    m = [m1]+[(k+1)*(l1*z7[k-1]+l2*z8[k-1]) for k in range(1, 6)]          # m_1..m_6
    E.append(m[5]-1)
    E += [m[k]-x9*m[k-1]-(l3*z7[k-1]+l4*z8[k-1]) for k in range(1, 6)]     # (nu9 o (t-x9))(t^k) = m_{k+1} - x9 m_k
    E.append(sum(L*mk for L, mk in zip(LEG, m)))
    # nu10
    n = [sp.Integer(1)]+[(k+1)*(U[0]*z7[k-1]+U[1]*z8[k-1]+U[2]*m[k-1]) for k in range(1, 6)]
    E.append(n[5])
    E += [n[k]-x10*n[k-1]-(U[3]*z7[k-1]+U[4]*z8[k-1]+U[5]*m[k-1]) for k in range(1, 6)]
    E.append(sum(L*nk for L, nk in zip(LEG, n)))
    # f5
    p = list(Pp)+[sp.Integer(1)]
    E += [sum(z[k]*p[k] for k in range(5)) for z in (z7, z8)]
    E += [sum(mm[k]*p[k] for k in range(5)) for mm in (m, n)]
    # join
    s = sp.Symbol('s'); q = s*(s-d)
    om = [s**3*(6*s**2-15*d*s+10*d**2), (s-h8)*q**2, (1+rho*s)*q*sp.diff(q, s)+sig*q**2]
    f5 = sum(p[k]*t**(k+1) for k in range(5)); Jf5 = sp.integrate(f5, (t, 0, t)); F2 = sp.expand((t-x11)*f5)
    beta = lambda i, j: sp.Rational(factorial(i)*factorial(j), factorial(i+j+1))
    def pair(g, f):
        gc = sp.Poly(sp.expand(g), s).all_coeffs()[::-1]; fc = sp.Poly(sp.expand(f), t).all_coeffs()[::-1]
        return sum(gi*fj*beta(i, j) for i, gi in enumerate(gc) for j, fj in enumerate(fc))
    for w in om:
        for f in (Jf5, F2): E.append(pair(w, f))
    # clear denominators
    out = []
    for e in E:
        num, den = sp.fraction(sp.together(sp.expand(e)))
        out.append(sp.expand(num))
    return out
def nondeg():
    """quantities that must not vanish (used for saturation)"""
    return [a, x6, x8, x6-a, x8-a, x6-x8, d]
if __name__ == '__main__':
    E = equations(); print(len(E), 'equations')
    for e in E: print(sp.Poly(e, *VARS).total_degree(), len(sp.Poly(e, *VARS).terms()))
