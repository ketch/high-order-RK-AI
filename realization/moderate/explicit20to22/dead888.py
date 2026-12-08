"""Exact check [X]: after I alpha, stages of orders 7, 8, 8, 8 exist (with nodes != 0 and admissible equal nodes) only if
   s g v0 - 2 g om = (l0 + l1 s) u + l2 J u,  g = (s-p)(s-w),  om = J v0, u = J om,  and this forces E = 0, i.e. D = -1.   NOTES.md, Section 2."""
from sympy import symbols, Rational as R, integrate, Poly, expand, groebner, factor, resultant, together, numer, solve
s,E,P,M,l0,l1,l2=symbols('s E P M l0 l1 l2')
J=lambda f: expand(integrate(expand(f),(s,0,s)))
v0=s+E*(s**3/6-s**4/6+s**5/20); om=J(v0); u=J(om); g=s**2-P*s+M
eq=Poly(expand(s*g*v0-2*g*om-(l0+l1*s)*u-l2*J(u)),s).all_coeffs(); eq=[e for e in eq if e!=0]
G=groebner(eq,l0,l1,l2,P,M,E,order='lex'); print("ideal, g monic:",[factor(x) for x in G.exprs])
