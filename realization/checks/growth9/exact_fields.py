"""exact_fields.py   Exact computations over Q and number fields Q[k]/(P) for the check of growth9 (own arithmetic, only Fractions).
Part 1 (4.1, stage 10 of order 7, gamma): I_2(s)(q) = I_3(s)(q) = 0, s != 0.
Part 2 (4.2, gamma with rho(q) = 0): dim Q_2(q) <= 5, the relation, x, the exponent e, (J^2q)(x), dim Q_3(q).
Opening I: q = t^2(t-1)^2.  Opening II: q = t(t-1)(t-1/2)(t-k), N_7 = f(k)-a f(1) with N_7(Jq) = 0."""
from fractions import Fraction as Fr
from sympy import symbols, Poly, QQ, resultant, factor, factor_list, subresultants
class NF:                       # elements of Q[k]/(P), P a list of coefficients, lowest first, P irreducible
    P=None
    def __init__(s,c): s.c=s.red([Fr(x) for x in c])
    @classmethod
    def red(cls,c):
        P=cls.P; n=len(P)-1; c=list(c)
        while len(c)>n:
            f=c[-1]/P[-1]
            for i in range(n+1): c[len(c)-1-n+i]-=f*P[i]
            c.pop()
        return c+[Fr(0)]*(n-len(c))
    def o(s,y): return y if isinstance(y,NF) else NF([y])
    def __add__(s,y): y=s.o(y); return NF([a+b for a,b in zip(s.c,y.c)])
    __radd__=__add__
    def __neg__(s): return NF([-a for a in s.c])
    def __sub__(s,y): return s+(-s.o(y))
    def __rsub__(s,y): return s.o(y)-s
    def __mul__(s,y):
        y=s.o(y); r=[Fr(0)]*(len(s.c)+len(y.c)-1)
        for i,a in enumerate(s.c):
            for j,b in enumerate(y.c): r[i+j]+=a*b
        return NF(r)
    __rmul__=__mul__
    def inv(s):                 # solve s*y = 1
        n=len(s.c); M=[[ (s*NF([0]*j+[1])).c[i] for j in range(n)]+[Fr(int(i==0))] for i in range(n)]; gauss(M,n); return NF([M[i][n] for i in range(n)])
    def __truediv__(s,y): return s*s.o(y).inv()
    def __rtruediv__(s,y): return s.o(y)/s
    def __eq__(s,y): return all(a==b for a,b in zip(s.c,s.o(y).c))
    def __pow__(s,n):
        r=NF([1])
        for _ in range(n): r=r*s
        return r
def gauss(M,n):                 # reduced row echelon form on the first n columns, in place; returns the pivot columns
    piv=[]; r=0
    for c in range(n):
        p=next((i for i in range(r,len(M)) if not M[i][c]==0),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; v=M[r][c]; M[r]=[a/v for a in M[r]]
        for i in range(len(M)):
            if i!=r and not M[i][c]==0: f=M[i][c]; M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    return piv
def rank(S):
    n=max(map(len,S)); return len(gauss([list(f)+[Fr(0)]*(n-len(f)) for f in S],n))
def null(M,n):                  # right null space
    M=[list(r) for r in M]; piv=gauss(M,n); out=[]
    for f in range(n):
        if f in piv: continue
        v=[Fr(0)]*n; v[f]=Fr(1)
        for r,c in enumerate(piv): v[c]=-M[r][f]
        out.append(v)
    return out
# polynomials: lists of coefficients of t^0, t^1, ...
T=lambda f:[Fr(0)]+list(f)
J=lambda f:[Fr(0)]+[a*Fr(1,i+1) for i,a in enumerate(f)]
def mul(f,g):
    r=[Fr(0)]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g): r[i+j]=r[i+j]+a*b
    return r
def ev(f,x):
    r=Fr(0)
    for a in reversed(f): r=r*x+a
    return r
def Q(v,L):
    S=[v]; new=[v]
    for _ in range(L): new=[g(f) for f in new for g in (T,J)]; S+=new
    return S
pad=lambda S:[list(f)+[Fr(0)]*(max(map(len,S))-len(f)) for f in S]
qI=[Fr(0),Fr(0),Fr(1),Fr(-2),Fr(1)]
def qII(k): return mul(mul([0,-1,1],[Fr(-1,2),Fr(1)]),[-1*k,Fr(1)])
t,k=symbols('t k')
def sy(f): return Poly(sum(a*t**i for i,a in enumerate(f)),t)
print('Part 1')
j2=J(J(qI)); j3=J(j2); print('opening I : resultant of J^2q/t^4 and J^3q/t^5 =',resultant(sy(j2[4:]),sy(j3[5:]),t))
qs=sum(c*t**i for i,c in enumerate([0,k/2*(-1)*(-1),0,0,0]))*0+Poly(t*(t-1)*(t-QQ(1,2))*(t-k),t).as_expr()
from sympy import integrate, expand, cancel, fraction
Js=lambda f:integrate(expand(f),(t,0,t)); a2=cancel(Js(Js(qs))/t**3); a3=cancel(Js(Js(Js(qs)))/t**4)
R=factor(resultant(a2,a3,t)); print('opening II: resultant of J^2q/t^3 and J^3q/t^4 =',R)
lin=[p for p in subresultants(a2,a3,t) if Poly(p,t).degree()==1][0]; n1,n0=Poly(lin,t).all_coeffs()
for fac,_ in factor_list(R)[1]:
    if Poly(fac,k).degree()<2: print('   factor',fac,'excluded: k != 0'); continue
    NF.P=[Fr(int(c.p),int(c.q)) for c in reversed(Poly(fac,k).all_coeffs())]; kk=NF([0,1])
    val=lambda e:ev([Fr(int(c.p),int(c.q)) for c in reversed(Poly(e,k).all_coeffs())],kk)
    s=-1*val(n0)/val(n1); q=qII(kk); Jq=J(q); a=ev(Jq,kk)/ev(Jq,Fr(1))
    print('   on',fac,'= 0 (irreducible: %s): J^2q(s) = J^3q(s) = 0: %s; s = 0, 1, k: %s %s %s'%(Poly(fac,k).is_irreducible,ev(J(Jq),s)==0 and ev(J(J(Jq)),s)==0,s==0,s==1,s==kk))
    from math import factorial as F
    rows=[[kk**j-a for j in range(1,6)]]+[[s**(j+i)*Fr(F(j),F(j+i)) for j in range(1,6)] for i in (2,1,0)]
    ns=null(rows,5); v0=[Fr(0)]+ns[0]; print('   rank of N_7, I_2, I_1, I_0 on V_5:',5-len(ns),'  dim Q_2(v0) =',rank(pad(Q(v0,2))))
print('Part 2')
def rel(q,x=None):
    w=J(q); u=J(w); S=pad([q,T(q),T(T(q)),w,T(w),u]); M=[[f[i] for f in S] for i in range(1,7)]; ns=null(M,6)
    print('   dim Q_1, Q_2, Q_3(q) =',[rank(pad(Q(q,L))) for L in (1,2,3)],'  relations:',len(ns)); v=ns[0]
    print('   coefficient of q is 0: %s;  q1, q2 nonzero: %s %s'%(v[0]==0,not v[1]==0,not v[2]==0))
    x=-1*v[1]/v[2]; e=1-(v[3]+v[4]*x)/(v[1]+2*v[2]*x); print('   e = 0: %s  e = 1: %s  (J^2q)(x) = 0: %s  x = 1: %s'%(e==0,e==1,ev(u,x)==0,x==1)); return x,e,ev(u,x)
print('opening I'); print('   x, e, J^2q(x) =',*rel(qI))
from sympy import Matrix
w_=Js(qs); u_=Js(w_); D=factor(Matrix([[Poly(expand(f),t).coeff_monomial(t**i) for i in range(1,7)] for f in (qs,t*qs,t**2*qs,w_,t*w_,u_)]).det()); print('opening II: det of Q_2(q) in V_6 =',D)
for fac,_ in factor_list(D)[1]:
    if Poly(fac,k).degree()<2: print('   factor',fac,'excluded: k != 0'); continue
    NF.P=[Fr(int(c.p),int(c.q)) for c in reversed(Poly(fac,k).all_coeffs())]; kk=NF([0,1]); print('   on',fac,'= 0, irreducible:',Poly(fac,k).is_irreducible)
    x,e,v=rel(qII(kk)); print('   x =',*x.c,' e =',*e.c,' (coefficients of 1, k, k^2)')
