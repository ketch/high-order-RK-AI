"""special_exact.py: exact computations in Q or in Q[k]/(m), m irreducible (own arithmetic: elements are lists of Fractions modulo m).
1. dim Q_2(q) <= 5: opening I, and opening II with m = 18k^3-39k^2+25k-3: the relation t(t-x) u''+(l0+l1 t)u'+c u = 0, u = J^2 q; exponents (0,e) at x;
   dim Q_3(q), u(x), (Ju)(x).
2. stage 10 of order 7 (rows I_1(s), value at s), opening II, m = 196k^4-672k^3+713k^2-147k+7: rank of N_7, I_2, I_1, value at s on V_5; dim Q_2(v0)."""
from fractions import Fraction as Fr
import sympy as sp
class Field:
    def __init__(F,m): F.m=[Fr(c)/m[-1] for c in m]; F.d=len(m)-1                       # m: coefficients, lowest first
    def red(F,a):
        a=list(a)
        while len(a)>F.d:
            c=a.pop()
            if c:
                for i in range(F.d): a[len(a)-F.d+i]-=c*F.m[i]
        return tuple(a+[Fr(0)]*(F.d-len(a)))
    def c(F,x): return F.red([Fr(x)])
    def add(F,a,b): return tuple(x+y for x,y in zip(a,b))
    def sub(F,a,b): return tuple(x-y for x,y in zip(a,b))
    def mul(F,a,b):
        r=[Fr(0)]*(2*F.d-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b): r[i+j]+=x*y
        return F.red(r)
    def inv(F,a):                                                                        # solve a*z = 1
        e=[F.mul(a,tuple(Fr(int(i==j)) for i in range(F.d))) for j in range(F.d)]
        M=[[e[j][i] for j in range(F.d)]+[Fr(int(i==0))] for i in range(F.d)]
        for p in range(F.d):
            q=next(i for i in range(p,F.d) if M[i][p]); M[p],M[q]=M[q],M[p]; k=M[p][p]; M[p]=[x/k for x in M[p]]
            for i in range(F.d):
                if i!=p and M[i][p]: k=M[i][p]; M[i]=[x-k*y for x,y in zip(M[i],M[p])]
        return tuple(M[i][-1] for i in range(F.d))
def rref(F,M):
    M=[list(r) for r in M]; r=0; piv=[]; z=F.c(0)
    for c in range(len(M[0])):
        p=next((i for i in range(r,len(M)) if M[i][c]!=z),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; k=F.inv(M[r][c]); M[r]=[F.mul(k,x) for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]!=z: k=M[i][c]; M[i]=[F.sub(x,F.mul(k,y)) for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    return M[:r],piv
NN=11                                                                                    # polynomials in t: lists of NN field elements
def J(F,f): return [F.c(0)]+[F.mul(F.c(Fr(1,i+1)),f[i]) for i in range(NN-1)]
def T(F,f): assert f[-1]==F.c(0); return [F.c(0)]+f[:-1]
def ev(F,f,x):
    r=F.c(0)
    for c in reversed(f): r=F.add(F.mul(r,x),c)
    return r
def poly(F,s): # sympy polynomial in t, k
    t,k=sp.symbols('t k'); p=sp.Poly(sp.expand(s),t,k); f=[[Fr(0)]*8 for _ in range(NN)]
    for (i,j),c in p.terms(): f[i][j]+=Fr(int(c.p),int(c.q))
    return [F.red(x) for x in f]
def words(F,q,n):
    L=[[q]]
    for _ in range(n): L.append([g(F,f) for f in L[-1] for g in (T,J)])
    return sum(L,[])
rank=lambda F,M: len(rref(F,M)[1])
t,k=sp.symbols('t k'); show=lambda a:' '.join(str(x) for x in a)
def special(nm,q,m):
    F=Field(m); q=poly(F,q); w=J(F,q); u=J(F,w); print(nm,'dim Q_2 =',rank(F,words(F,q,2)),' dim Q_3 =',rank(F,words(F,q,3)))
    # t^2 q = x (t q) - l0 w - l1 t w - c u
    L=[T(F,q),w,T(F,w),u]; M=[[f[i] for f in L]+[T(F,T(F,q))[i]] for i in range(NN)]; R,piv=rref(F,M); assert piv==[0,1,2,3],piv
    x,l0,l1,c=R[0][4],F.sub(F.c(0),R[1][4]),F.sub(F.c(0),R[2][4]),F.sub(F.c(0),R[3][4]); lx=F.add(l0,F.mul(l1,x)); e=F.sub(F.c(1),F.mul(lx,F.inv(x)))
    print('   x = [%s]  e = [%s]  order at 0: 1+l0/x = [%s]'%(show(x),show(e),show(F.add(F.c(1),F.mul(l0,F.inv(x))))))
    print('   x != 0:',x!=F.c(0),' e != 0:',e!=F.c(0),' e != 1:',e!=F.c(1),' u(x) != 0:',ev(F,u,x)!=F.c(0),' Ju(x) != 0:',ev(F,J(F,u),x)!=F.c(0),flush=True)
special('I',t**2*(t-1)**2,[0,1])
for p in (18*k**3-39*k**2+25*k-3,196*k**4-672*k**3+713*k**2-147*k+7): assert sp.Poly(p,k).is_irreducible
special('II, cubic',t*(t-1)*(2*t-1)*(t-k),[-3,25,-39,18])
m=[7,-147,713,-672,196]; F=Field(m); q=poly(F,t*(t-1)*(2*t-1)*(t-k)); a,b=J(F,J(F,q))[3:],J(F,J(F,J(F,q)))[4:]
def deg(f): return max([i for i,c in enumerate(f) if c!=F.c(0)],default=-1)
while deg(b)>=0:                                                                         # gcd
    while deg(a)>=deg(b): d,g=deg(a),deg(b); z=F.mul(a[d],F.inv(b[g])); a=[F.sub(a[i],F.mul(z,b[i-(d-g)])) if 0<=i-(d-g)<=g else a[i] for i in range(len(a))]
    a,b=b,a
assert deg(a)==1; s=F.mul(F.sub(F.c(0),a[0]),F.inv(a[1])); print('quartic: s = [%s]'%show(s)); K=F.red([Fr(0),Fr(1)])
A=F.mul(F.mul(K,F.mul(K,K)),F.add(F.sub(F.mul(F.c(6),F.mul(K,K)),F.mul(F.c(15),K)),F.c(10)))
mono=lambda i:[F.c(int(j==i)) for j in range(NN)]
fn=[lambda f:F.sub(ev(F,f,K),F.mul(A,ev(F,f,F.c(1)))),lambda f:ev(F,J(F,J(F,f)),s),lambda f:ev(F,J(F,f),s),lambda f:ev(F,f,s)]
print('   check: N_7 on q, tq, Jq; I_2, I_3 on q are 0:',all(fn[0](f)==F.c(0) for f in (q,T(F,q),J(F,q))),fn[1](q)==F.c(0),fn[1](J(F,q))==F.c(0),'  I_1(q) != 0:',fn[2](q)!=F.c(0))
R,piv=rref(F,[[g(mono(i)) for i in range(1,6)] for g in fn]); print('   rank of N_7, I_2, I_1, value at s on V_5:',len(piv)); assert piv==[0,1,2,3]
v0=[F.c(0)]+[F.sub(F.c(0),R[i][4]) for i in range(4)]+[F.c(1)]+[F.c(0)]*(NN-6); assert all(g(v0)==F.c(0) for g in fn)
print('   dim Q_2(v0) =',rank(F,words(F,v0,2)))
