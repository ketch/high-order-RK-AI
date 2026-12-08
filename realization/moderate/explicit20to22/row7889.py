"""Exact [X]: the multiplication row of a stage of order 9 directly after I alpha and stages of orders 7, 8, 8 on the rational curve
   r = q(6q-11)/(12q^2-12q-5), D = -(1-q)(1-r)/(qr); node of 15' = r.   Case 1: p = q, w = r (r is the node of 12'). Case 2: w = q, p = r (r is the node of 13').  NOTES.md, Section 2."""
from sympy import symbols, integrate, Poly, expand, factor, Matrix, cancel, QQ, together
from sympy.polys.matrices import DomainMatrix
s,q=symbols('s q'); r=q*(6*q-11)/(12*q**2-12*q-5); D=cancel(-(1-q)*(1-r)/(q*r)); E=cancel(-12*(D+1)); print("E",factor(E),"D",factor(D))
K=QQ.frac_field(q)
J=lambda f: integrate(f,(s,0,s))
v0=s+E*(s**3/6-s**4/6+s**5/20); om=J(v0); u=J(om); ju=J(u); jju=J(ju)
cv=lambda f,j:[cancel(c) for c in (lambda P:[P.coeff_monomial(s**k) for k in range(1,j+1)])(Poly(expand(f),s))]
def fun(fs,vals,j):
    """functional on sP_(j-1) with the given values (consistent system with a unique solution)"""
    M=Matrix([cv(f,j)+[v] for f,v in zip(fs,vals)]); M=DomainMatrix.from_Matrix(M).convert_to(K); R,pv=M.rref(); R=R.to_Matrix()
    assert list(pv)==list(range(j)),pv
    return [cancel(R[i,j]) for i in range(j)]
ap=lambda nu,f: cancel(sum(a*b for a,b in zip(nu,cv(f,len(nu)))))
for case in (1,2):
    p,w=(q,r) if case==1 else (r,q); z=(s-w)*v0; y=(s-p)*z; B=[om,s*om,s**2*om,u,s*u,ju]
    n13=fun(B+[z,y],[0]*6+[1,0],8)
    n14=fun(B+[(s-q)*y,z],[1,q,q**2,0,0,0,0,0],8); h=(s-q)*om
    n15=fun([h,s*h,s**2*h,u,s*u,s**2*u,ju,s*ju,jju,(s-r)*y],[1,r,r**2]+[0]*7,9)
    # (s-r) n15 = c13 n13 + c14 n14 on sP_7
    c14=ap(n15,(s-r)*om); c13=ap(n15,(s-r)*z); t=symbols('t')
    chk=[cancel(ap(n15,(s-r)*f)-c13*ap(n13,f)-c14*ap(n14,f)) for f in (s*om,u,v0,s*v0,ju,s**3*v0)]; print("check",chk)
    if case==1: # entries at 12' divided by zeta: r13: n13((s-p)v0)/(w-p) , r14: n14((s-p)v0)/(w-p)
        a13=cancel(ap(n13,(s-p)*v0)/(w-p)); a14=cancel(ap(n14,(s-p)*v0)/(w-p)); res=c13*a13+c14*a14
    else: # entries at 13': r13: 1 (zeta), r14: coefficient of n13 in n14((s-w).) divided by (p-w)
        a14=cancel(ap(n14,(s-w)*z)/(p-w)); res=c13+c14*a14
    res=factor(cancel(res)); print("case",case,"entry =",res)
    from sympy import numer, real_roots, N
    P=Poly(numer(together(res)),q)
    for x in sorted(set(real_roots(P))): print("   q =",N(x,15)," r =",N(r.subs(q,x),15) if (12*x**2-12*x-5)!=0 else None," D =",N(D.subs(q,N(x,40)),15) if x!=0 and x!=1 else None)
