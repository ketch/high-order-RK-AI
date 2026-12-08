"""Exact identities for claim (A) [X]: sympy, rational functions in all parameters."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
z, D, x6, x8, x10, w1, w2, xi, r2, r3, k = sp.symbols('z D x6 x8 x10 w1 w2 xi r2 r3 k'); R = sp.Rational
def zero(e): return sp.cancel(sp.together(e)) == 0
J = lambda f, v=z: sp.integrate(sp.expand(f), (v, 0, v)) if False else sp.integrate(sp.expand(f), v)
# (1) the polynomial of degree 14 and lam_0 lam_2 - lam_1^2 (unit d = 1, x = xi)
q = z*(z-1); qq = sp.expand(q*sp.diff(q, z)); JJ = lambda f: J(J(f)); k0 = sp.cancel(JJ(z*qq).subs(z, xi)/JJ(qq).subs(z, xi)); a = sp.cancel(J(q*q).subs(z, k0)/J(q*q).subs(z, 1)); Q = z**2*(z-xi)**2
lam = [sp.cancel(sp.diff(z**i*Q, z).subs(z, k0)-a*sp.diff(z**i*Q, z).subs(z, 1)) for i in range(3)]; num = sp.factor_list(sp.numer(sp.cancel(lam[0]*lam[2]-lam[1]**2)))
co = [250000,-2720000,13914000,-44001000,95712800,-151248000,179000760,-161240040,111164817,-58423320,23060256,-6634368,1316160,-161280,9216]
p14 = sp.Poly(co[::-1], xi); p14 = min((sp.Poly(co, xi), sp.Poly(co[::-1], xi)), key=lambda p: abs(p.eval(R('1.02538122293959'))))
print('(1) degree-14 polynomial divides the numerator of lam0 lam2 - lam1^2:', any(sp.Poly(f, xi).monic() == p14.monic() for f, e in num[1]), '; factors (degree, exponent):', [(sp.Poly(f, xi).degree(), e) for f, e in num[1]], '; constant term first in the list:', p14 == sp.Poly(co[::-1], xi))
# (2) the classical 4-stage family of trees16.py
g = 6*r2*r3-4*(r2+r3)+3; b2 = (2*r3-1)/(12*r2*(r3-r2)*(1-r2)); b3 = (1-2*r2)/(12*r3*(r3-r2)*(1-r3)); b4 = g/(12*(1-r2)*(1-r3)); a32 = r3*(r3-r2)/(2*r2*(1-2*r2)); a42 = (1-r2)*(r2+r3-1-(2*r3-1)**2)/(2*r2*(r3-r2)*g); a43 = (1-2*r2)*(1-r2)*(1-r3)/(r3*(r3-r2)*g)
conds = [b2*r2+b3*r3+b4-R(1,2), b2*r2**2+b3*r3**2+b4-R(1,3), b3*a32*r2+b4*(a42*r2+a43*r3)-R(1,6), b2*r2**3+b3*r3**3+b4-R(1,4), b3*r3*a32*r2+b4*(a42*r2+a43*r3)-R(1,8), b3*a32*r2**2+b4*(a42*r2**2+a43*r3**2)-R(1,12), b4*a43*a32*r2-R(1,24)]
print('(2) family of order 4:', all(zero(c) for c in conds))
# (3) Lemma A at 6'..13': nu vanishes on J(B) and (z-node)B, B = common kernel of the rows of order >= j-1
K = sp.QQ.frac_field(D, x6, x8, x10, w1, w2); part = lambda x: (1-x)/(1-(1+D)*x)
dv = lambda i, p: (lambda f: sp.diff(f, z, i).subs(z, p)); n7 = lambda f: dv(1, 1)(f)+D*dv(1, 0)(f); G = 12*D*(D+1); n9 = lambda f: dv(2, 1)(f)+D*dv(2, 0)(f); n11 = lambda f: dv(3, 1)(f)+D*dv(3, 0)(f)+G*dv(1, 0)(f)
x7, x9, x11 = map(part, (x6, x8, x10)); v0 = z-2*(D+1)*z**3+2*(D+1)*z**4-R(3,5)*(D+1)*z**5; om = J(v0); u = J(om)
def vec(nu, n): return [sp.cancel(nu(z**i)) for i in range(n+1)]
def dualf(w):
    pol = [om, z*om, u, v0, z*v0, z**2*v0, z**7]; M = DomainMatrix.from_Matrix(sp.Matrix([[sp.Poly(p, z).coeff_monomial(z**j) for j in range(1, 8)] for p in pol])).convert_to(K); s = M.lu_solve(DomainMatrix.from_Matrix(sp.Matrix([0, 0, 0, 1, w, w*w, 0])).convert_to(K)).to_Matrix(); c = [0]+list(s)
    return lambda f: sum(a*c[m[0]] for m, a in sp.Poly(f, z).terms())
d0 = lambda f: f.subs(z, 0) if hasattr(f, 'subs') else f; d1 = lambda f: f.subs(z, 1) if hasattr(f, 'subs') else f; I1 = lambda f: sp.integrate(f, (z, 0, 1))
rows = [(99, d0), (4, d1), (3, I1)]; st = [("6'", 4, x6, lambda f: dv(1, 1)(f)+(1-x6)/x6*dv(1, 0)(f)), ("7'", 5, x7, n7), ("8'", 5, x8, lambda f: (1-x9)*dv(2, 1)(f)-x9*D*dv(2, 0)(f)), ("9'", 6, x9, n9), ("10'", 6, x10, lambda f: (1-x11)*dv(3, 1)(f)-x11*(D*dv(3, 0)(f)+G*dv(1, 0)(f))), ("11'", 7, x11, n11), ("12'", 7, w1, dualf(w1)), ("13'", 7, w2, dualf(w2))]
def kernel(j):
    M = DomainMatrix.from_Matrix(sp.Matrix([vec(f, j) for o, f in rows if o >= j])).convert_to(K); N = M.nullspace().to_Matrix(); return [sum(sp.cancel(N[i, l])*z**l for l in range(j+1)) for i in range(N.shape[0])]
for nm, j, x, nu in st:
    Bk = kernel(j-1); ok = all(zero(nu(sp.expand(J(f)))) and zero(nu(sp.expand((z-x)*f))) for f in Bk); print("(3) stage %-3s order %d: kernel dimension %d, conditions hold identically: %s" % (nm, j, len(Bk), ok), flush=True); rows.append((j, nu))
B7 = kernel(7); y = sp.expand((z-w1)*(z-w2)*v0); cl = [om, sp.expand(z*om), u, y]
print("(4) kernel of order >= 7 in P_7 after 13': dimension", len(B7), "; contains om, z om, J om, (z-w')(z-w'')v0:", all(zero(f(g_)) for o, f in rows if o >= 7 for g_ in cl), '; these are independent:', sp.Matrix([[sp.Poly(p, z).coeff_monomial(z**i) for i in range(8)] for p in cl]).subs({D: R(1, 3), w1: 2, w2: 5}).rank() == 4)
e = sp.expand(J(y)-((z-w1)*(z-w2)*om-J((2*z-w1-w2)*om))); print('(5) J((z-w1)(z-w2)v0) identity:', sp.expand(e-e.subs(z, 0)) == 0, '; J(z om) = z J om - J^2 om:', zero(J(z*om)-(z*u-J(u))))
# (6) left opening: row e_5 has order 4 with functional f(d) (d = 1), all 31 words
r = sp.symbols('r'); A = sp.Matrix(5, 5, lambda i, j: 0); A[1, 0] = r; A[2, 0] = R(1,2)-1/(8*r); A[2, 1] = 1/(8*r); A[3, 0] = 1/(2*r)-1; A[3, 1] = -1/(2*r); A[3, 2] = 2; A[4, 0] = R(1,6); A[4, 2] = R(2,3); A[4, 3] = R(1,6)
c = A*sp.ones(5, 1); C = sp.diag(*c); W = [(sp.ones(5, 1), sp.Integer(1))]; ok = True; cnt = 0
for h in range(5):
    ok &= all(zero(v[4]-q_) for v, q_ in W); cnt += len(W); W = [t for v, q_ in W for t in (((A*v).applyfunc(sp.cancel), q_/(h+1)), ((C*v).applyfunc(sp.cancel), q_))]
print('(6) left opening, %d words: %s; F_2 = <e_2>: %s' % (cnt, ok, [sp.cancel(t) for t in (A*c-c.applyfunc(lambda t: t**2/2))]))
