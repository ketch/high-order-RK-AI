"""Tableaux modulo a prime: halves stage by stage, join, tests from the definitions (own code; NOTES.md, Section 3)."""
import random
class Fp:
    def __init__(s,p,seed=1): s.p=p; s.rnd=random.Random(seed)
    def inv(s,a): return pow(a%s.p,-1,s.p)
    def rref(s,M,n):
        p=s.p; M=[[a%p for a in r] for r in M]; pv=[]; k=0
        for c in range(n):
            q=next((i for i in range(k,len(M)) if M[i][c]),None)
            if q is None: continue
            M[k],M[q]=M[q],M[k]; v=s.inv(M[k][c]); M[k]=[a*v%p for a in M[k]]
            for i in range(len(M)):
                if i!=k and M[i][c]: f=M[i][c]; M[i]=[(a-f*b)%p for a,b in zip(M[i],M[k])]
            pv.append(c); k+=1
        return M[:k],pv
    def rank(s,M,n): return len(s.rref(M,n)[1]) if M else 0
    def null(s,M,n):
        R,pv=s.rref(M,n) if M else ([],[]); N=[]
        for f in range(n):
            if f in pv: continue
            v=[0]*n; v[f]=1
            for r,c in zip(R,pv): v[c]=-r[f]%s.p
            N.append(v)
        return N
    def solve(s,E,r,n,rand=False):
        """one solution of E x = r (free unknowns 0 or random), and the number of free unknowns; None if there is none"""
        R,pv=s.rref([list(e)+[b] for e,b in zip(E,r)],n+1)
        if pv and pv[-1]==n: return None,0
        x=[0 if (c in pv or not rand) else s.rnd.randrange(s.p) for c in range(n)]; fr=[c for c in range(n) if c not in pv]
        for q,c in zip(R,pv): x[c]=(q[n]-sum(q[j]*x[j] for j in fr))%s.p
        return x,len(fr)
def words(F,A,C,z,L):
    """lev[l]: list of independent (column, polynomial) that span the words of length <= l"""
    p=F.p; m=len(z); B={}; iv=[0]+[F.inv(j) for j in range(1,L+2)]
    def add(v):
        for c in range(len(v)):
            if v[c]:
                if c in B: f=v[c]; v=[(a-f*b)%p for a,b in zip(v,B[c])]
                else: i=F.inv(v[c]); v=[a*i%p for a in v]; B[c]=v; return v
        return None
    cur=[add(list(z)+[1]+[0]*L)]; lev=[list(cur)]
    for l in range(L):
        new=[]
        for v in cur:
            x,q=v[:m],v[m:]
            for w in ([sum(a*b for a,b in zip(A[i],x))%p for i in range(m)]+[0]+[q[j]*iv[j+1]%p for j in range(L)],[c*a%p for c,a in zip(C,x)]+[0]+q[:L]):
                u=add(w)
                if u: new.append(u)
        cur=new; lev.append(lev[-1]+new)
    return lev
def add_stage(F,H,k,x,N,rand=False,zero=()):
    """new stage of order k, node x, functional moments N[1..k] (N[0] unknown); H=(A,C,z).  zero: stages where the row must vanish.
    Returns the number of free parameters, or None.  Row r=(-tau,ze): r.phi(w)=N(w^), |w|<=k."""
    A,C,z=H; p=F.p; m=len(z); A0=[r+[0]*(m-len(r)) for r in A]; lev=words(F,A0,C,z,max(k-1,1))[k-1]; E=[]; r=[]; iv=F.inv
    for v in lev:
        y,q=v[:m],v[m:]+[0]*9
        E.append(y+[0]*m+[x*q[0]]); r.append(sum(q[j]*N[j+1] for j in range(k))-x*sum(q[j]*N[j] for j in range(1,k)))
        E.append([0]*m+y+[0]); r.append(sum(q[j]*iv(j+1)*N[j+1] for j in range(k)))
    for i in range(m):
        if C[i]==x or i in zero: e=[0]*(2*m+1); e[i]=1; E.append(e); r.append(0)
    s,nf=F.solve(E,r,2*m+1,rand)
    if s is None: return None
    tau=[(F.rnd.randrange(p) if rand and i not in zero else 0) if C[i]==x else s[i]*iv(x-C[i])%p for i in range(m)]; ze=(s[2*m]+sum(a*b for a,b in zip(tau,z)))%p
    a=[(s[m+j]+sum(tau[i]*A0[i][j] for i in range(m)))%p for j in range(m)]
    assert (sum(u*v for u,v in zip(a,z))-x*ze)%p==0
    A.append(a); C.append(x); z.append(ze); return nf
def square(H): m=len(H[2]); return [r+[0]*(m-len(r)) for r in H[0]],list(H[1]),list(H[2])
def pmul(a,b,p):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%p
    return r
def refl(f,p):   # f(1-t)
    r=[0]
    for a in reversed(f): r=pmul(r,[1,-1],p); r[0]=(r[0]+a)%p
    return r
def join(F,HL,HR,lR=6,lL=6):
    """left half HL, reflected right half HR; returns generalized tableau (A,C,eta,b) or a string"""
    p=F.p; A1,C1,z1=square(HL); Ar,Cr,zr=square(HR); m1,m2=len(z1),len(zr); iv=F.inv
    if set(C1)&{(1-c)%p for c in Cr}: return 'common node'
    wl=words(F,A1,C1,z1,lL)[lL]; wr=words(F,Ar,Cr,zr,lR)[lR]
    # combination of right words with column e_i, and its weight
    X=[]; 
    for i in range(m2):
        s,_=F.solve([[w[j] for w in wr] for j in range(m2)],[int(j==i) for j in range(m2)],len(wr))
        if s is None: return 'right words do not span'
        X.append(refl([sum(a*w[m2+j] for a,w in zip(s,wr))%p for j in range(lR+1)],p))
    integ=lambda f:sum(a*iv(j+1) for j,a in enumerate(f))%p
    E=[w[:m1] for w in wl]; P=[w[m1:] for w in wl]
    if F.rank(E,m1)<m1: return 'left words do not span'
    def row(f):  # g with g.phi(v)=<f v^>
        g,_=F.solve(E,[integ(pmul(f,q,p)) for q in P],m1); return g
    y=[(1-c)%p for c in Cr]; rho=[]; A21=[]; eta=[]; hh=[]
    for i in range(m2):
        g=row(pmul(X[i],[-y[i],1],p)); 
        if g is None: return 'not orthogonal (t)'
        rh=[a*iv(c-y[i])%p for a,c in zip(g,C1)]; rho.append(rh); eta.append((integ(X[i])-sum(a*b for a,b in zip(rh,z1)))%p)
        h=[0]+[ -a*iv(j+1)%p for j,a in enumerate(X[i])]; h[0]=-sum(h)%p   # int_t^1 X_i
        for k in range(m2):                                                # row e_i of the right block: A2[i][k] = Ar[k][i]
            if Ar[k][i]: h=[(u-Ar[k][i]*v)%p for u,v in zip(h,X[k]+[0])]
        h=row(h)
        if h is None: return 'not orthogonal (J)'
        hh.append(h)
    for i in range(m2): A21.append([(hh[i][j]+sum(Ar[k][i]*rho[k][j] for k in range(m2))-sum(rho[i][l]*A1[l][j] for l in range(m1)))%p for j in range(m1)])
    u0=[1]+[0]*lR
    for i in range(m2): u0=[(a-zr[i]*b)%p for a,b in zip(u0,X[i])]
    b1=row(u0)
    if b1 is None: return 'not orthogonal (b)'
    b1=[(b1[j]+sum(zr[i]*rho[i][j] for i in range(m2)))%p for j in range(m1)]
    n=m1+m2; A=[A1[i]+[0]*m2 for i in range(m1)]; o=list(reversed(range(m2)))
    for i in o: A.append(A21[i]+[Ar[j][i] for j in o])
    return A,C1+[y[i] for i in o],z1+[eta[i] for i in o],b1+[zr[i] for i in o]
def caterpillars(F,T,L=13):
    """number of words of length <= L with b w eta != <w^>, by length (all words, from the definition)"""
    A,C,eta,b=T; p=F.p; n=len(b); S=[[(j,a) for j,a in enumerate(r) if a] for r in A]; iv=[0]+[F.inv(j) for j in range(1,L+3)]; bad=[0]*(L+1)
    def rec(x,c,d,l):         # column x, polynomial c t^d
        if (sum(a*v for a,v in zip(b,x))-c*iv[d+1])%p: bad[l]+=1
        if l<L: rec([sum(a*x[j] for j,a in r)%p for r in S],c*iv[d+1]%p,d+1,l+1); rec([a*v%p for a,v in zip(C,x)],c,d+1,l+1)
    rec(eta,1,0,0); return bad
def ordinary(F,T):
    A,C,eta,b=T; p=F.p; n=len(b)
    if 0 in eta: return None
    iv=[F.inv(e) for e in eta]; return [[A[i][j]*eta[j]*iv[i]%p for j in range(n)] for i in range(n)],[b[i]*eta[i]%p for i in range(n)]
def alltrees(p,A,b,N):
    """numbers of violated conditions by order, all rooted trees of order <= N (p > N)"""
    import numpy as np
    n=len(b); A=np.array(A,dtype=np.int64); b=np.array(b,dtype=np.int64); T=[]; out=[]
    def forests(m,mx):
        if m==0: yield 1,np.ones(n,dtype=np.int64); return
        for i in range(mx,-1,-1):
            o,g,v=T[i]
            if o>m: continue
            for gg,x in forests(m-o,i): yield gg*g%p,x*v%p
    for q in range(1,N+1):
        new=[]; bad=c=0
        for gg,x in forests(q-1,len(T)-1):
            c+=1; bad+=int((int(b@x%p)*gg*q-1)%p!=0)
            if q<N: new.append((q,gg*q%p,A@x%p))
        T+=new; out.append((q,c,bad))
    return out
