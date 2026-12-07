"""Exact rational six-stage openings of each sparse type (a1),(a2),(b): irreducible, dim F_2,F_3,F_4 = 1,2,3.
Everything is recomputed from the definitions with Fractions (no use of Lemmas 3,4)."""
from fractions import Fraction as Fr
def rref(M):
    M=[list(r) for r in M]; pc=[]; r=0
    for j in range(len(M[0]) if M else 0):
        i=next((i for i in range(r,len(M)) if M[i][j]!=0),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]; f=M[r][j]; M[r]=[x/f for x in M[r]]
        for q in range(len(M)):
            if q!=r and M[q][j]!=0: f=M[q][j]; M[q]=[x-f*y for x,y in zip(M[q],M[r])]
        pc.append(j); r+=1
    return M[:r],pc
def null(M,n):
    R,pc=rref(M) if M else ([],[]); out=[]
    for f in range(n):
        if f in pc: continue
        x=[Fr(0)]*n; x[f]=Fr(1)
        for r,j in zip(R,pc): x[j]=-r[f]
        out.append(x)
    return out
def solve(M,b):
    n=len(M[0]); R,pc=rref([list(r)+[y] for r,y in zip(M,b)]); assert pc==list(range(n)); return [R[i][n] for i in range(n)]
def analyze(c,a):                         # stages 2..6; eta=1, first column of A free, so y=c
    n=len(c); A=lambda x:[sum(a[i][j]*x[j] for j in range(i)) for i in range(n)]; C=lambda x:[u*v for u,v in zip(c,x)]
    pw=lambda k:[x**k for x in c]
    X=[pw(1)]
    for _ in range(n): X=rref(X+[A(x) for x in X]+[C(x) for x in X])[0]
    assert len(X)==n,'reducible'
    F=[]; dims=[]
    for k in (1,2,3):
        d=[u-v/(k+1) for u,v in zip(A(pw(k)),pw(k+1))]; F=rref(F+[A(x) for x in F]+[C(x) for x in F]+[d])[0]; F=[r for r in F if any(r)]; dims.append(len(F))
    assert dims==[1,2,3],dims
    R=null(F,n); assert len(R)==2
    Mo=[[sum(r[i]*c[i]**k for i in range(n)) for k in (1,2,3,4)] for r in R]
    u=[r for r in null(F+[[Fr(i==n-1) for i in range(n)]],n)]; assert len(u)==1; m=[sum(u[0][i]*c[i]**k for i in range(n)) for k in (1,2,3,4)]
    G=null(rref(Mo)[0],4); return [str(x) for x in m],[[str(x) for x in g] for g in G]
F1=lambda L:[Fr(x) for x in L]
def weights(nodes,x,ks):                  # p_i with sum p_i c_i^k + x^k = 0, k in ks
    return solve([[v**k for v in nodes] for k in ks],[-x**k for k in ks])
ex={}
# Euler stages 2,3,4 (no coupling): F_k spanned by C^2..C^k eta
p3=weights(F1([1,2]),Fr(3),(2,3))+[Fr(1)]
ex['a1 (c5=0)']=(F1([1,2,3,0,5]),[[],[0],[0,0],p3,[0,0,0,0]])
ex['a2, G4']=(F1([1,2,3,4,5]),[[],[0],[0,0],[0,0,0],[0,0,0,0]])
ex['a2, G2 (c6=0)']=(F1([1,2,3,4,0]),[[],[0],[0,0],[0,0,0],p3+[Fr(0)]])
# type (b): rows with q(C-x)=(j)qA and vanishing lower moments
def btype(c5,c6):
    c=F1([1,2,3])+[Fr(c5),Fr(c6)]; w=weights(c[:1],c[1],(1,))+[Fr(1)]; a=[[]]
    a.append([w[0]*(c[0]-c[1])/2])
    p=weights(c[:2],c[2],(1,2))+[Fr(1)]
    a.append([p[0]*(c[0]-c[2])/3-p[1]*a[1][0], p[1]*(c[1]-c[2])/3])
    for x in c[3:]:                       # next stage uses stages 2,3,4 only; moments 1,2,3 of the row (u2,u3,u4,1) vanish if x!=0
        if x!=0: u=weights(c[:3],x,(1,2,3))
        else: u=[p[i]/c[i] for i in range(3)]  # u C = p (then m_1,m_2=0.. m_4 = s_3), m_1 = p.1
        f=Fr(1,4)
        row=[u[j]*(c[j]-x)*f - sum(u[i]*a[i][j] for i in range(j+1,3)) for j in range(3)]
        a.append(row+[Fr(0)]*(len(a)-3))
    return c,a
ex['b, G5']=btype(4,5); ex['b, G3 (c5=0)']=btype(0,5)
for nm,(c,a) in ex.items():
    m,G=analyze(c,[[Fr(x) for x in r] for r in a]); print(nm,'c2..c6 =',[str(x) for x in c],'m(u) =',m,' G basis (coeffs of t..t^4) =',G)
