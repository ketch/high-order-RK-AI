"""Refine a solution of the reduced system (half.py) to high precision, build both halves and join them.
usage: python3 build_lin.py SOLFILE INDEX OUT [DPS]"""
import sys, ast, random
import numpy as np, half as H
from mpmath import mp, mpf, polyroots, nstr
mp.dps=int(sys.argv[4]) if len(sys.argv)>4 else 100
EPS=mpf(10)**(-mp.dps*0.45)
N=8                                   # polynomials: coefficients of t^0..t^N
# ---------- linear algebra
def rref(M,tol=None,nc=None):
    """complete pivoting among the first nc columns"""
    tol=tol or EPS; M=[r[:] for r in M]; piv=[]; r=0; nc=nc or len(M[0])
    for _ in range(min(len(M),nc)):
        best=0
        for i in range(r,len(M)):
            s=max(abs(a) for a in M[i][:nc])
            if s==0: continue
            for c in range(nc):
                if c not in piv and abs(M[i][c])>best: best=abs(M[i][c]); bi,bc=i,c
        if best<tol: break
        M[r],M[bi]=M[bi],M[r]; v=M[r][bc]; M[r]=[a/v for a in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][bc]!=0:
                f=M[i][bc]; M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(bc); r+=1
    if nc<len(M[0]): assert all(abs(a)<EPS*mpf(10)**10 for q in M[r:] for a in q),'inconsistent'
    return M[:r],piv
def null(M,n):
    if not M: return [[mpf(int(i==k)) for i in range(n)] for k in range(n)]
    R,piv=rref(M); out=[]
    for f in range(n):
        if f in piv: continue
        v=[mpf(0)]*n; v[f]=mpf(1)
        for r,c in zip(R,piv): v[c]=-r[f]
        out.append(v)
    return out
def det(M):
    M=[r[:] for r in M]; n=len(M); d=mpf(1)
    for c in range(n):
        k=max(range(c,n),key=lambda i:abs(M[i][c]))
        if M[k][c]==0: return mpf(0)
        if k!=c: M[c],M[k]=M[k],M[c]; d=-d
        d*=M[c][c]
        for i in range(c+1,n):
            f=M[i][c]/M[c][c]; M[i]=[a-f*b for a,b in zip(M[i],M[c])]
    return d
dot=lambda a,b: sum((x*y for x,y in zip(a,b)),mpf(0))
# ---------- polynomials (index = power of t)
J=lambda u:[mpf(0)]+[u[i]/(i+1) for i in range(N)]
T=lambda u:[mpf(0)]+u[:-1]
lc=lambda a,u,b,v:[a*x+b*y for x,y in zip(u,v)]
mono=lambda k:[mpf(int(i==k)) for i in range(N+1)]
def cut(U,nu):
    v=[dot(nu,u) for u in U]; k=max(range(len(v)),key=lambda i:abs(v[i])); assert abs(v[k])>EPS
    return [lc(1,u,-v[i]/v[k],U[k]) for i,u in enumerate(U) if i!=k]
def S(U,ka,x): return [lc(1,J(u),-ka,u) for u in U]+[lc(1,T(u),-x,u) for u in U]
def func(U,S_,j):
    """functional on t P_{j-1} that vanishes on S_, modulo those vanishing on U"""
    ker=null([u[1:j+1] for u in U],j); ns=null([s[1:j+1] for s in S_],j)
    assert len(ns)==len(ker)+1,(len(ns),len(ker))
    # component orthogonal to ker: choose combination killed by ker^T
    if ker:
        G=[[dot(k,v) for v in ns] for k in ker]; c=null(G,len(ns)); assert len(c)==1; c=c[0]
        v=[dot(c,[n_[i] for n_ in ns]) for i in range(j)]
    else: v=ns[0]
    m=max(abs(a) for a in v); return [mpf(0)]+[a/m for a in v]+[mpf(0)]*(N-j)
def root(U,V,ka,deg,near,rel=None):
    """root x near the given value of det of (J-ka)V+(t-x)V in U (rel: vector left out of the second group)"""
    piv=rref([u[:] for u in U])[1]
    # coordinates in the basis U through its pivot columns
    Ui=[[u[c] for c in piv] for u in U]; n=len(U)
    V2=V if rel is None else rel
    def f(x):
        s=[lc(1,J(u),-ka,u) for u in V]+[lc(1,T(u),-x,u) for u in V2]
        return det([[v[c] for c in piv] for v in s])
    xs=[mpf(k)/deg for k in range(deg+1)]; ys=[f(x) for x in xs]
    A=[[x**(deg-i) for i in range(deg+1)]+[y] for x,y in zip(xs,ys)]
    R,pv=rref(A,nc=deg+1); co=[None]*(deg+1)
    for r,c in zip(R,pv): co[c]=r[-1]
    rt=polyroots(co,maxsteps=500,extraprec=400); z=min(rt,key=lambda z:abs(z-near)); assert abs(mp.im(z))<EPS
    return mp.re(z)
def half(p,near):
    th,xi,ka5,x6,ka7,x7,ka9=p; nx5,nx8,nx9=near; st=[]
    nu=[mpf(0),mpf(1)]
    for j in range(1,5): nu.append(xi*nu[j]/(j+1-th))
    s=[nu[j]*mp.factorial(j) for j in range(6)]+[mpf(0)]*(N-5); s[0]=mpf(0)
    st.append((5,mpf(0),xi,s))
    I=lambda j:[mono(k) for k in range(1,j+1)]
    U5=cut(I(5),s); U4=cut(cut(I(4),s),[dot(s,J(mono(k))) if 1<=k<=4 else mpf(0) for k in range(N+1)])
    x5=root(U5,U4,ka5,2,nx5); v=func(U5,S(U4,ka5,x5),5); st.append((5,ka5,x5,v)); U4=cut(U4,v); U5=cut(U5,v)
    v=func(I(6),S(U5,0,x6),6); st.append((6,mpf(0),x6,v)); U6=cut(I(6),v); U5=cut(U5,v)
    v=func(U6,S(U5,ka7,x7),6); st.append((6,ka7,x7,v)); U6=cut(U6,v); U5=cut(U5,v)
    Ju=J(U5[0]); R,piv=rref([[u[i] for u in U6]+[Ju[i]] for i in range(N+1)],nc=4)
    c=[mpf(0)]*4
    for r,k in zip(R,piv):
        c[k]=r[4]
    k=max(range(4),key=lambda i:abs(c[i])); U6r=[u for i,u in enumerate(U6) if i!=k]
    x8=root(I(7),U6,mpf(0),3,nx8,rel=U6r); v=func(I(7),S(U6,0,x8),7); st.append((7,mpf(0),x8,v)); U7=cut(I(7),v); U6=cut(U6,v)
    x9=root(U7,U6,ka9,3,nx9); v=func(U7,S(U6,ka9,x9),7); st.append((7,ka9,x9,v)); U7=cut(U7,v); U6=cut(U6,v)
    return U6,U7,st
def refl(f):     # f(1-t)
    out=[mpf(0)]*(N+1)
    for k,a in enumerate(f):
        for i in range(k+1): out[i]+=a*mp.binomial(k,i)*(-1)**i
    return out
def B(f,g):
    h=refl(f); return sum((h[i]*g[k]/(i+k+1) for i in range(N+1) for k in range(N+1) if h[i]!=0 and g[k]!=0),mpf(0))
def ech(U,piv=None):
    if piv is None: R,piv=rref(U); 
    n=len(U); M=[[u[c] for c in piv]+u for u in U]
    # reduce with fixed pivots
    for c in range(n):
        k=max(range(c,n),key=lambda i:abs(M[i][c])); M[c],M[k]=M[k],M[c]; v=M[c][c]; M[c]=[a/v for a in M[c]]
        for i in range(n):
            if i!=c: f=M[i][c]; M[i]=[a-f*b for a,b in zip(M[i],M[c])]
    return [m[n:] for m in M],piv
def refine(sol):
    near=[]
    for k in range(2): q=sol['nodes'][k]; near.append((q[1],q[4],q[5]))
    p=[mpf(x) for x in sol['p']]; pv=[None]*4
    def F(p):
        a=half(p[:7],near[0]); b=half(p[7:],near[1]); Z=[]
        for i,U in enumerate((a[0],a[1],b[0],b[1])):
            E,pv[i]=ech(U,pv[i]); Z.append(E)
        return [B(f,g) for f in Z[2] for g in Z[1]]+[B(f,g) for f in Z[3] for g in Z[0]]
    r=F(p); cols=None
    for it in range(12):
        n=max(abs(x) for x in r); print('iter',it,nstr(n,3),flush=True)
        if n<mpf(10)**(-mp.dps*0.8): break
        h=mpf(10)**(-mp.dps//3)
        if cols is None:
            Jac=[]
            for k in range(14):
                q=p[:]; q[k]+=h; Jac.append([(a-b)/h for a,b in zip(F(q),r)])
            import scipy.linalg as sl
            Jd=np.array([[float(x) for x in c] for c in Jac]).T
            sv=np.linalg.svd(Jd)[1]; print('singular values',np.array2string(sv,precision=2)); rk=int((sv>1e-6*sv[0]).sum())
            cols=sorted(sl.qr(Jd,pivoting=True)[2][:rk]); rows=sorted(sl.qr(Jd[:,cols].T,pivoting=True)[2][:rk]); print('rank',rk,'cols',cols)
        else:
            Jac={}
            for k in cols: q=p[:]; q[k]+=h; Jac[k]=[(a-b)/h for a,b in zip(F(q),r)]
        M=mp.matrix(rk,rk); v=mp.matrix(rk,1)
        for i,a in enumerate(rows):
            v[i]=-r[a]
            for k,c in enumerate(cols): M[i,k]=Jac[c][a]
        d=mp.lu_solve(M,v)
        for k,c in enumerate(cols): p[c]+=d[k]
        r=F(p)
    return p,near
# ---------- tableau of one half
def build_half(p,near,k1,k2):
    th,xi=p[0],p[1]; U6,U7,st=half(p,near)
    s3=st[0][3]; x=[None]+[s3[j]/mp.factorial(j) for j in range(1,6)]
    a=[None]+[x[j+2]-k2*x[j+1] for j in range(1,4)]
    # (j+1-th1) a_{j+1} = xi1 a_j, j=1,2
    # 2a2 = th1 a2 + xi1 a1 ; 3a3 = th1 a3 + xi1 a2
    D=a[2]*a[2]-a[1]*a[3]; th1=(2*a[2]*a[2]-a[1]*3*a[3])/D; xi1=(a[2]*3*a[3]-a[3]*2*a[2])/D
    t=[None,a[2]-k1*a[1],a[3]-k1*a[2]]; k0=t[2]/t[1]
    f=lambda m:[mpf(0)]+[m[j]*mp.factorial(j) for j in range(1,len(m))]+[mpf(0)]*(N+1-len(m))
    stages=[(2,k0,2*k0,f(t)),(3,k1,xi1+th1*k1,f(a)),(4,k2,xi+(th-1)*k2,f([None]+x[2:6]))]+st
    A=[[mpf(0)]]; C=[mpf(0)]
    for j,ka,xx,nu in stages:
        n=len(C)
        # columns of words of length <= j-1 on the present stages with their polynomials; basis via closure
        E=[(mono(0),[mpf(1)]*n)]; layer=E[:]; basis=[]
        def add(basis,e):
            v=e[0]+e[1]
            for b,c in basis:
                if v[c]!=0: g=v[c]; v=[q-g*w for q,w in zip(v,b)]
            m=max(range(len(v)),key=lambda i:abs(v[i]))
            if abs(v[m])<EPS: return False
            basis.append(([q/v[m] for q in v],m)); return True
        add(basis,E[0])
        for l in range(j-1):
            new=[]
            for P,c in layer:
                for e in ((J(P),[dot(A[i],c) for i in range(n)]),(T(P),[C[i]*c[i] for i in range(n)])):
                    if add(basis,e): new.append(e); E.append(e)
            layer=new
        def row(phi):     # r with r c = phi(P) for all (P,c) in E
            M=[c+[dot(phi,P)] for P,c in E]; R,pv=rref(M,nc=n)
            r=[mpf(0)]*n
            for q,c in zip(R,pv): r[c]=q[n]
            return r
        phi1=[dot(nu,lc(1,J(mono(k)),-ka,mono(k))) if k<N else mpf(0) for k in range(N+1)]
        phi2=[-dot(nu,lc(1,T(mono(k)),-xx,mono(k))) if k<N else mpf(0) for k in range(N+1)]
        # value nu(1): chosen so that z=1. contributions: nu(1)=e enters phi1(1) as -ka e, phi2(1) as +x e
        def make(e):
            p1=phi1[:]; p2=phi2[:]; p1[0]+=-ka*e; p2[0]+=xx*e
            g=row(p1); mm=row(p2); m=[q/(c-xx) if q!=0 else mpf(0) for q,c in zip(mm,C)]; return g,m,e+sum(m)
        z0=make(mpf(0))[2]; z1=make(mpf(1))[2]
        e=(1-z0)/(z1-z0) if abs(z1-z0)>EPS else mpf(0); g,m,z=make(e)
        assert abs(z)>EPS,'z=0'
        new=[(g[i]+sum((m[k]*A[k][i] for k in range(n)),mpf(0))-ka*m[i])/z for i in range(n)]+[ka]
        A=[r+[mpf(0)] for r in A]+[new]; C=C+[xx]
        assert abs(sum(new)-xx)<EPS*1000,(len(C),nstr(sum(new)-xx,5))
    return A,C
def join(A1,C1,A2r,C2r,p):
    n1,n2=len(C1),len(C2r); A2=[[A2r[n2-1-k][n2-1-i] for k in range(n2)] for i in range(n2)]; C2=[1-C2r[n2-1-i] for i in range(n2)]
    print('closest nodes of the two halves',nstr(min(abs(a-b) for a in C1 for b in C2),5))
    nv=n1+n2+n1*n2; rows=[]; rnd=random.Random(5); piv=[]
    L={'A':None}
    from functools import lru_cache
    @lru_cache(None)
    def left(w):      # w(A1,C1) 1
        if not w: return tuple([mpf(1)]*n1)
        v=left(w[1:]); return tuple(dot(A1[i],v) for i in range(n1)) if w[0]=='A' else tuple(C1[i]*v[i] for i in range(n1))
    @lru_cache(None)
    def right(w):     # b2 w(A2,C2), b2=1
        if not w: return tuple([mpf(1)]*n2)
        v=right(w[:-1]); return tuple(sum((v[i]*A2[i][k] for i in range(n2)),mpf(0)) for k in range(n2)) if w[-1]=='A' else tuple(v[k]*C2[k] for k in range(n2))
    def integ(w):
        c,d=mpf(1),0
        for ch in reversed(w):
            d+=1
            if ch=='A': c/=d
        return c/(d+1)
    words=[''.join(q) for l in range(0,p) for q in ([] if l>5 else __import__('itertools').product('AC',repeat=l))]
    words+=[''.join(rnd.choice('AC') for _ in range(rnd.randrange(6,p))) for _ in range(700)]
    red=[]; maxres=mpf(0); since=0
    for w in words:
        r=list(left(w))+list(right(w))+[mpf(0)]*(n1*n2)
        for k,ch in enumerate(w):
            if ch=='A':
                u=right(w[:k]); v=left(w[k+1:])
                for i in range(n2):
                    if u[i]!=0:
                        b=n1+n2+i*n1
                        for j in range(n1): r[b+j]+=u[i]*v[j]
        r.append(integ(w))
        for b,c in red:
            if r[c]!=0: g=r[c]; r=[x-g*y if y!=0 else x for x,y in zip(r,b)]
        m=max(range(nv),key=lambda i:abs(r[i]))
        if abs(r[m])<EPS: maxres=max(maxres,abs(r[-1])); since+=1; assert abs(r[-1])<sqrt_eps,('inconsistent',w,nstr(r[m],3),nstr(r[-1],3)); continue
        since=0; red.append(([x/r[m] for x in r],m))
    print('independent equations',len(red),'of',nv,'unknowns; last new one',since,'words ago; consistency',nstr(maxres,3),flush=True)
    x=[mpf(0)]*nv
    for b,c in reversed(red): x[c]=b[-1]-sum((b[i]*x[i] for i in range(nv) if i!=c and x[i]!=0),mpf(0))
    b1=x[:n1]; z2=x[n1:n1+n2]; BB=[x[n1+n2+i*n1:n1+n2+(i+1)*n1] for i in range(n2)]
    print('z2',[nstr(z,4) for z in z2])
    A=[r+[mpf(0)]*n2 for r in A1]+[[BB[i][j]/z2[i] for j in range(n1)]+[A2[i][j]*z2[j]/z2[i] for j in range(n2)] for i in range(n2)]
    return A,C1+C2,b1+z2
sqrt_eps=EPS*mpf(10)**10
if __name__=='__main__':
    import re; sol=ast.literal_eval(re.sub(r'np\.float64\(([^)]*)\)',r'\1',open(sys.argv[1]).read().strip().split('\n')[int(sys.argv[2])]))
    p,near=refine(sol)
    ks=[mpf(x) for x in (sys.argv[5:9] or ['0.21','0.13','0.17','0.11'])]        # free diagonal entries of stages 3, 4 and of the reflected ones
    A1,C1=build_half(p[:7],near[0],ks[0],ks[1]); A2,C2=build_half(p[7:],near[1],ks[2],ks[3])
    print('left nodes',[nstr(c,6) for c in C1]); print('right nodes (reflected)',[nstr(c,6) for c in C2])
    A,C,b=join(A1,C1,A2,C2,14)
    print('row sums',nstr(max(abs(sum(r)-c) for r,c in zip(A,C)),3),'max|a|',nstr(max(abs(x) for r in A for x in r),5),'max|b|',nstr(max(abs(x) for x in b),5))
    with open(sys.argv[3],'x') as f:
        f.write('# DIRK, 20 stages, order 14 for linear problems y\'=M(t)y; lines: a i j value, b i value\n')
        for i,r in enumerate(A):
            for j in range(i+1):
                f.write(f'a {i+1} {j+1} {nstr(r[j],int(mp.dps*0.7))}\n')
        for i,x in enumerate(b): f.write(f'b {i+1} {nstr(x,int(mp.dps*0.7))}\n')
