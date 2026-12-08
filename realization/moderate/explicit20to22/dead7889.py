"""Exact [X]: after I alpha and stages of orders 7, 8, 8 (nodes w, p and p or w; A(q) = 0) a stage of order 9.   NOTES.md, Section 2.
q = node of 14', r = the other one of p, w. U(8) = <h, sh, u, su, Ju, y>, h = (s-q) om, y = g v0, g = (s-p)(s-w).
Condition for 13', 14':  s y = (2 + de) s h - 2 r h + (l0 + l1 s) u + l2 Ju.  (1)
15' (order 9) with the node r: functional 1, r, r^2 on h, sh, s^2h, 0 on u, su, s^2u, Ju, sJu, J^2u.  Needs (relation among these nine elements of degree <= 9, O(s^2))
   s (s-r) h + (b0 + b1 s + b2 s^2) u + (c0 + c1 s) Ju + c2 J^2 u = 0,   (2)      or a relation without h."""
from sympy import symbols, integrate, Poly, expand, groebner, factor, Matrix, resultant, numer, together, factor_list, solve
s,E,q,r,de=symbols('s E q r de'); L=symbols('l0 l1 l2'); B=symbols('b0 b1 b2 c0 c1 c2')
J=lambda f: expand(integrate(expand(f),(s,0,s)))
v0=s+E*(s**3/6-s**4/6+s**5/20); om=J(v0); u=J(om); ju=J(u); jju=J(ju); g=(s-q)*(s-r); h=(s-q)*om
co=lambda f,lo,hi:[expand(f).coeff(s,k) for k in range(lo,hi+1)]
e1=co(s*g*v0-((2+de)*s-2*r)*h-(L[0]+L[1]*s)*u-L[2]*ju,2,8); sol=solve([x for x in e1 if x!=0][:0] or [],[]) 
def elim(eqs,un):
    M=Matrix([[x.coeff(t) if False else x.diff(t) for t in un]+[x.subs({t:0 for t in un})] for x in eqs]); return M
import itertools
def minors(M):
    m,n=M.shape; out=[]
    for c in itertools.combinations(range(m),n): out.append(factor(M.extract(list(c),list(range(n))).det()))
    return [x for x in out if x!=0]
e1=[x for x in e1 if x!=0]; M1=elim(e1,(de,)+L); m1=minors(M1); print("(1):",len(e1),"equations; minors:"); [print("  ",x) for x in m1]
e2=[x for x in co(s*(s-r)*h+(B[0]+B[1]*s+B[2]*s*s)*u+(B[3]+B[4]*s)*ju+B[5]*jju,2,9) if x!=0]; M2=elim(e2,B); m2=minors(M2); print("(2):",len(e2),"equations; minors:"); [print("  ",x) for x in m2]
M3=elim([x for x in co((B[0]+B[1]*s+B[2]*s*s)*u+(B[3]+B[4]*s)*ju+B[5]*jju,2,9) if x!=0],B)[:,:6]; print("relation without h:",[factor(x) for x in minors(M3)])
