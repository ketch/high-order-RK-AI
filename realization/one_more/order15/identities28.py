"""Exact identities for the left half with 14 stages (NOTES.md, Section 9), d = 1."""
from sympy import *
t, x, k = symbols('t x k'); J = lambda f: (lambda F: expand(F-F.subs(t, 0)))(integrate(expand(f), t)); q = t*(t-1); u4 = expand((t-k)*q*diff(q, t)); ks = x*(x-1)*(4*x-5)/(6*x**2-15*x+10); a = k**3*(6*k**2-15*k+10)
nu7 = lambda f: f.subs(t, k)-a*f.subs(t, 1)
print('nu_7 kills Jq^2, (t-k)q^2, Ju4, (t-k)u4, u4:', [simplify(nu7(expand(v))) for v in (J(q**2), (t-k)*q**2, J(u4), (t-k)*u4, u4)], '; on q^2 it is', factor(nu7(expand(q**2))))
print('I_x(J u4) = 0:', simplify(J(J(u4)).subs(t, x).subs(k, ks)), ' I_x((t-x)u4)+I_x(J u4) =', simplify(J((t-x)*u4).subs(t, x)+J(J(u4)).subs(t, x)))
p = Poly(9216*x**14-161280*x**13+1316160*x**12-6634368*x**11+23060256*x**10-58423320*x**9+111164817*x**8-161240040*x**7+179000760*x**6-151248000*x**5+95712800*x**4-44001000*x**3+13914000*x**2-2720000*x+250000, x)
lam = [nu7(diff(t**2*(t-x)**2*t**i, t)).subs(k, ks) for i in range(3)]; E = factor(together(lam[0]*lam[2]-lam[1]**2)); print('lam0 lam2 - lam1^2 divisible by the polynomial of degree 14:', rem(Poly(numer(E), x), p) == 0, '; its real zeros:', [N(r, 12) for r in real_roots(p)])
