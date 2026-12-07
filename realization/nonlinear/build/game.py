"""Polynomial-space form of the construction (NOTES.md, Section 3). All arithmetic modulo the prime P of ../../quadratic/construct/tools.py.
U[j]: basis (rows = coefficients) of the polynomials of degree <= j killed by all functionals of good rows of order >= j.
A layer (o1,tau,w): nodes x_1..x_w, orders o_i = min(o1+i-1,tau), functionals psi p_i with p_i = product over u>i of (t-x_u)."""
import sys; sys.dont_write_bytecode=True
import numpy as np, random, heapq, os
# NLBITS=n in the environment: modulus = a prime with n bits and Python integers (slow; used to recover rational coefficients, rational.py).
BITS=int(os.environ.get('NLBITS','0'))
if BITS:
    import sympy; P=sympy.prevprime(2**BITS) if BITS<600 else {2203:2**2203-1,4423:2**4423-1,9689:2**9689-1,19937:2**19937-1,44497:2**44497-1,86243:2**86243-1}[BITS]   # Mersenne primes
    DT=object; NBDT=object
    def njit(cache=True): return lambda f:f
else:
    import numba
    # NLP=prime in the environment: another prime below 2^31 (numba's cache is then switched off, because compiled code contains P)
    P=int(os.environ.get('NLP','2147483579')); DT=np.int64; NBDT=np.int64; assert 2**20<P<2**31
    def njit(cache=True): return numba.njit(cache=cache and 'NLP' not in os.environ)
@njit(cache=True)
def _inv(a):
    r=1; e=P-2; a%=P
    while e:
        if e&1: r=r*a%P
        a=a*a%P; e>>=1
    return r
if BITS:
    def _inv(a): return pow(int(a),-1,P)
@njit(cache=True)
def rref(M):
    """in place; returns pivots"""
    n,m=M.shape; piv=[]; r=0
    for j in range(m):
        if r==n: break
        q=-1
        for i in range(r,n):
            if M[i,j]!=0: q=i; break
        if q<0: continue
        if q!=r:
            for k in range(m): t=M[q,k]; M[q,k]=M[r,k]; M[r,k]=t
        iv=_inv(M[r,j])
        for k in range(j,m): M[r,k]=M[r,k]*iv%P
        for i in range(n):
            f=M[i,j]
            if i!=r and f!=0:
                for k in range(j,m): M[i,k]=(M[i,k]-f*M[r,k])%P
        piv.append(j); r+=1
    return np.array(piv+[0])[:r]
def null(M):
    """basis of {v: M v = 0}, rows"""
    M=M.copy()%P; n=M.shape[1]; piv=rref(M) if len(M) else np.zeros(0,dtype=DT)
    free=[j for j in range(n) if j not in set(piv.tolist())]; N=np.zeros((len(free),n),dtype=DT)
    for a,j in enumerate(free):
        N[a,j]=1
        for i,pj in enumerate(piv): N[a,pj]=(-M[i,j])%P
    return N
def rank(M): return len(rref(M.copy()%P)) if len(M) else 0
@njit(cache=True)
def mulmod(A,B):
    n,m=A.shape; l=B.shape[1]; C=np.zeros((n,l),dtype=NBDT)
    for i in range(n):
        for k in range(m):
            a=A[i,k]
            if a!=0:
                for j in range(l): C[i,j]=(C[i,j]+a*B[k,j])%P
    return C
IV=np.array([0]+[pow(d,-1,P) for d in range(1,400)],dtype=DT)
def pad(U,m):
    R=np.zeros((len(U),m),dtype=DT); k=min(m,U.shape[1]); R[:,:k]=U[:,:k]; assert not U[:,k:].any(); return R
def Jop(U): R=np.zeros((len(U),U.shape[1]+1),dtype=DT); R[:,1:]=U*IV[1:U.shape[1]+1]%P; return R
def top(U): R=np.zeros((len(U),U.shape[1]+1),dtype=DT); R[:,1:]=U; return R
def polymul(p,U):
    R=np.zeros((len(U),U.shape[1]+len(p)-1),dtype=DT)
    for i,a in enumerate(p):
        if a: R[:,i:i+U.shape[1]]=(R[:,i:i+U.shape[1]]+int(a)*U)%P
    return R
def suffix_products(xs):
    """p_0..p_w"""
    ps=[[1]]
    for x in reversed(xs): q=ps[-1]; ps.append([(( q[i-1] if i else 0)-(x*q[i] if i<len(q) else 0))%P for i in range(len(q)+1)])
    return ps[::-1]
def functional(psi,p,j):
    """psi p on P_j as a vector"""
    out=np.zeros(j+1,dtype=DT)
    for i,a in enumerate(p): out=(out+int(a)*psi[i:i+j+1])%P
    return out
def cut(U,fs):
    """subspace of span U killed by the functionals fs"""
    if not len(U) or not len(fs): return U
    V=mulmod(U,np.array(fs).T.copy())          # u x fs
    return mulmod(null(V.T.copy()),U)
# ---------- layers that need a root of a polynomial (one condition too many) -------------------
@njit(cache=True)
def det(M):
    M=M.copy()%P; n=len(M); d=1
    for j in range(n):
        q=-1
        for i in range(j,n):
            if M[i,j]!=0: q=i; break
        if q<0: return 0
        if q!=j:
            for k in range(n): t=M[q,k]; M[q,k]=M[j,k]; M[j,k]=t
            d=P-d
        d=d*M[j,j]%P; iv=_inv(M[j,j])
        for i in range(j+1,n):
            f=M[i,j]*iv%P
            if f:
                for k in range(j,n): M[i,k]=(M[i,k]-f*M[j,k])%P
    return d
def interpolate(xs,ys):
    """coefficients (constant first) of the polynomial through the points"""
    n=len(xs); V=np.array([[pow(x,d,P) for d in range(n)]+[y] for x,y in zip(xs,ys)],dtype=DT); rref(V); return [int(V[i,n]) for i in range(n)]
def simple_roots(f,rnd):
    """all simple roots in F_P"""
    def trim(a):
        while a and a[-1]%P==0: a.pop()
        return a
    def divmod_(a,b):
        a=a[:]; iv=pow(b[-1],-1,P); q=[0]*max(len(a)-len(b)+1,0)
        while len(a)>=len(b):
            c=a[-1]*iv%P; d=len(a)-len(b); q[d]=c
            for i,x in enumerate(b): a[d+i]=(a[d+i]-c*x)%P
            a.pop()
        return q,trim(a)
    def mulp(a,b,m):
        r=[0]*(len(a)+len(b)-1) if a and b else []
        for i,x in enumerate(a):
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%P
        return divmod_(trim(r),m)[1]
    def pw(a,e,m):
        r=[1]
        while e:
            if e&1: r=mulp(r,a,m)
            a=mulp(a,a,m); e>>=1
        return r
    def gcd(a,b):
        while b: a,b=b,divmod_(a,b)[1]
        return a
    f0=trim([x%P for x in f])
    if len(f0)<2: return []
    if len(f0)==2: return [-f0[0]*pow(f0[1],-1,P)%P]
    x=pw([0,1],P,f0); x=x+[0]*(2-len(x)); x[1]=(x[1]-1)%P; g=gcd(f0,trim(x)); out=[]
    def split(g):
        if len(g)<2: return
        if len(g)==2: out.append(-g[0]*pow(g[1],-1,P)%P); return
        while True:
            h=pw([rnd.randrange(P),1],(P-1)//2,g); h=h+[0]*(1-len(h)); h[0]=(h[0]-1)%P; d=gcd(g,trim(h))
            if 1<len(d)<len(g): split(d); split(divmod_(g,d)[0]); return
    split(g); df=[i*a%P for i,a in enumerate(f0)][1:]
    return [r for r in out if sum(a*pow(r,i,P) for i,a in enumerate(df))%P]
RATIONAL=True
def roots(f,rnd,known=()):
    """roots to be used. RATIONAL: only if one root remains after the known ones (old nodes) have been divided out; it is then a rational
    function of the parameters. Otherwise all simple roots in F_P."""
    f=strip([int(x)%P for x in f])
    for r in set(int(x)%P for x in known if x%P):
        while len(f)>1 and sum(a*pow(r,i,P) for i,a in enumerate(f))%P==0:
            q=[0]*(len(f)-1); c=0
            for i in range(len(f)-1,0,-1): c=(f[i]+c*r)%P; q[i-1]=c
            f=q
    if len(f)<2 or (RATIONAL and len(f)>2): return []
    return simple_roots(f,rnd)
def conditions(UR,UG,xs,o,beta):
    """matrix of the conditions on psi(t^1),...,psi(t^v). All U[j] vanish at 0 (delta_0 belongs to stage 1), so psi(1) is free."""
    w=len(xs); ps=suffix_products(xs); v=max(o[i]+w-1-i for i in range(w)); C=[]
    if len(UG[o[0]-1]): C.append(pad(polymul(ps[0],UG[o[0]-1]),v+1))
    for i in range(1,w+1):
        u=UR[o[i-1]-1]
        if not len(u): continue
        c=pad(polymul(ps[i],Jop(u)),v+1)
        for k in range(1,i):
            if (i,k) in beta: c=(c-beta[i,k]*pad(polymul(ps[k],u),v+1))%P
        C.append(c)
    C=np.concatenate(C) if C else np.zeros((0,v+1),dtype=DT); assert not C[:,0].any(); return ps,v,C[:,1:].copy()
def solve_layer(UR,UG,o1,tau,w,rnd,special=True,xs=None,used=()):
    """yields (xs,ps,o,v,beta,N,kind); N: basis of the functionals psi on t^1..t^v. kind 0: linear equations only;
    1: one coefficient beta is a root of a polynomial; 2: the first node is a root"""
    xs=xs or [rnd.randrange(1,P) for _ in range(w)]; o=[min(o1+i,tau) for i in range(w)]
    beta={(i,k):rnd.randrange(1,P) for i in range(2,w+1) if len(UR[o[i-1]-1]) for k in range(1,i) if o[k-1]>=o[i-1]-1}
    ps,v,C=conditions(UR,UG,xs,o,beta); N=null(C)
    if beta:                                           # kind 3: no own rows in the conditions with J (as in the pipeline)
        N0=null(conditions(UR,UG,xs,o,{})[2])
        if len(N0): yield xs,ps,o,v,{},N0,3
    if len(N): yield xs,ps,o,v,beta,N,0; return
    if not special or len(C)!=v: return
    pts=list(range(1,v+2))
    for key in list(beta)[-1:]:
        ys=[det(conditions(UR,UG,xs,o,{**beta,key:b})[2]) for b in pts]
        for b in roots(interpolate(pts,ys),rnd):
            if b: be={**beta,key:b}; yield xs,ps,o,v,be,null(conditions(UR,UG,xs,o,be)[2]),1
    if len(UG[o1-1]):
        ys=[det(conditions(UR,UG,[x]+xs[1:],o,beta)[2]) for x in pts]
        for x in roots(interpolate(pts,ys),rnd,tuple(used)+tuple(xs)):
            if x and x not in xs: X=[x]+xs[1:]; ps,v,C=conditions(UR,UG,X,o,beta); yield X,ps,o,v,beta,null(C),2
def layers(UR,UG,o1,tau,w,rnd,special=True,detail=False,used=()):
    """yields the new spaces after adding the layer; used: nodes that must not occur again"""
    for xs,ps,o,v,beta,N,kind in solve_layer(UR,UG,o1,tau,w,rnd,special,None,used):
        if any(x in used for x in xs) or len(set(xs))<len(xs): continue
        psi=np.concatenate([arr1(rnd.randrange(P)),mulmod(np.array([[rnd.randrange(P) for _ in range(len(N))]],dtype=DT),N)[0]])
        F=[(o[i],functional(psi,ps[i+1],o[i])) for i in range(w)]; R2,G2={},{}
        for U,V in ((UR,R2),(UG,G2)):
            for j in U: fs=[f[:j+1] for oo,f in F if oo>=j]; V[j]=cut(U[j],fs) if fs else U[j]
        yield R2,G2,((o1,tau,w,kind) if not detail else (xs,F,kind)),tuple(xs)
def arr1(x): return np.array([x],dtype=DT)
# ---------- pairs "integral over [0,X] of order o, then evaluation at X of order o+1" ------------
def integral(x,n): return np.array([pow(int(x),d+1,P)*int(IV[d+1])%P for d in range(n)],dtype=DT)      # on P_{n-1}
def powers(x,n): return np.array([pow(int(x)%P,d,P) for d in range(n)],dtype=DT)
def dot(a,b): return sum(int(x)*int(y) for x,y in zip(a,b))%P
def pairs(UR,UG,o,rnd,used=()):
    """yields (x,X,kind): nu = integral over [0,X] is admissible for a stage of order o with node x"""
    a,b=UR[o-1],UG[o-1]
    if len(a)>1 or len(b)>1: return
    if len(a): Xs=[(X,1) for X in roots(Jop(Jop(a))[0],rnd,used) if X]
    else: Xs=[(rnd.randrange(1,P),0)]
    for X,k in Xs:
        if not len(b): yield rnd.randrange(1,P),X,k
        else:
            i=integral(X,o+1); d=dot(i,b[0])
            if d: yield dot(i[1:],b[0])*pow(d,-1,P)%P,X,k
def strip(f):
    """divide by the power of t"""
    f=list(map(int,f))
    while f and f[0]==0: f.pop(0)
    while f and f[-1]==0: f.pop()
    return f
def add(U,o,nu): return {j:(cut(U[j],[nu[:j+1]]) if j<=o else U[j]) for j in U}
def pair_moves(UR,UG,o,rnd,used=()):
    for x,X,k in pairs(UR,UG,o,rnd,used):
        if x in used or X in used: continue
        R,G=add(UR,o,integral(X,o+1)),add(UG,o,integral(X,o+1)); t=min(o+1,max(UR)); yield add(R,t,powers(X,t+1)),add(G,t,powers(X,t+1)),('E',o,2,k),(x,X)
