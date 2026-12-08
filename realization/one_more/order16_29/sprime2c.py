"""Points left by sprime2b.py: which are real solutions of (E), and is N(Jq) = 0 there (state gamma)?"""
from sympy import symbols, integrate, expand, factor, factor_list, Rational as R, groebner, Matrix, Poly, reduced, resultant, together, fraction
t,y,k,r,D=symbols('t y k r D'); om=expand(t*(t-y)*(t-k)*(t-1)); o1=om.diff(t); o2=o1.diff(t)
M=Matrix([[x*o2.subs(t,x),o2.subs(t,x),o1.subs(t,x)] for x in (y,k,1)]); nz=expand(D*y*(y-1)*k*(k-1)*(y-k)-1)
f1=factor_list(M.det())[1][-1][0]
c=M.row(1).cross(M.row(2)); strip=lambda e:[f for f,_ in factor_list(e)[1] if f not in (y,y-1,k,k-1,y-k,k-y)]
P0=strip(c[0]); print('first component of the kernel vector:',P0)
def rad(e):
    p=1
    for f in strip(e): p*=f
    return expand(p)
G=groebner([nz]+[rad(c[i]) for i in range(3)],D,y,k,order='lex'); print('rows k and 1 of the matrix dependent:',[factor(g) for g in G.exprs if D not in g.free_symbols] or G.exprs)
aa=k**3*(6*k**2-15*k+10); la=-c[1]/c[0]; w=lambda x:1/(o1.subs(t,x)**2*(x-la))
q=expand(t*(t-1)*(t-R(1,2))*(t-k)); J1=integrate(q.subs(t,r),(r,0,t)).expand(); J2=integrate(J1.subs(t,r),(r,0,t)).expand()
num=lambda e:fraction(together(e))[0]
E2=[f for f in strip(num(w(k)*aa*(k-y)+w(1)*(1-y))) if f not in P0 and -f not in P0]; E3=[f for f in strip(num(sum(w(x)*J2.subs(t,x) for x in (y,k,1)))) if f not in P0 and -f not in P0]
print('number of factors of E2, E3:',len(E2),len(E3)); G=groebner([nz,f1,E2[0],E3[0]],D,y,k,order='lex'); S=[g for g in G.exprs if D not in g.free_symbols]; print('solutions:',[factor(g) for g in S])
NJ=[f for f in strip(num(sum(w(x)*J1.subs(t,x) for x in (y,k,1)))) if f not in P0 and -f not in P0]; print('factors of N(Jq):',NJ)
for fac,_ in factor_list(S[-1])[1]:
    H=groebner(S+[fac],y,k,order='lex'); pr=1
    for f in NJ: pr*=f
    print('component',fac,': y:',H.exprs[0],'; N(Jq) = 0:',H.reduce(expand(pr))[1]==0,'; kernel component c_0 = 0:',H.reduce(expand(c[0]))[1]==0,'; c = 0:',all(H.reduce(expand(x))[1]==0 for x in c))
