"""Builds explicit methods of classical order modulo P with the rules of NOTES.md (good rows, layers, evaluation stages), and tests them."""
from game import *
from functools import lru_cache
INF=10**6
def solve_left(G,T):
    """y with y G = T (rows); asserts that it exists"""
    n=len(G); M=np.concatenate([G.T,T.reshape(-1,1)],1).copy()%P; piv=rref(M); assert n not in piv.tolist(),"functional not available"
    y=np.zeros(n,dtype=DT)
    for i,j in enumerate(piv): y[j]=M[i,n]
    return y
class Fail(Exception): pass
class NL:
    """stage 1: node 0, value y0. rows: (order j, functional on t^0..t^j, row vector, least valuation of the stage errors on its support)"""
    def __init__(s,cap,seed):
        s.rnd=random.Random(seed); s.cap=cap; s.A=np.zeros((cap,cap),dtype=DT); s.c=[0]; s.z=[1]; s.val=[INF]; s.n=1; s.log=[]
        e=np.zeros(cap,dtype=DT); e[0]=1; s.rows=[(INF,np.array([1],dtype=DT),e,INF)]; s.q=0
    def table(s,j,vmin=0):
        G=[];R=[];V=[]
        for o,f,r,v in s.rows:
            if o>=j and v>=vmin: g=np.zeros(j+1,dtype=DT); m=min(len(f),j+1); g[:m]=f[:m]; G.append(g); R.append(r); V.append(v)
        return np.array(G),np.array(R),V
    def spaces(s,q,K):
        """UR, UG for a generation with threshold q (stage errors O(h^{q+1})), orders <= K <= 2q+1"""
        assert K<=2*q+1 or s.linear; s.q=q; s.K=K
        s.UR={j:null(s.table(j)[0]) for j in range(max(q-1,0),K+1)}; s.UG={j:null(s.table(j,q+1)[0]) for j in range(max(q-1,0),K+1)}
        assert not len(s.UR[max(q-1,0)])
    linear=False; first_node=None
    def stage(s,x,o,nu,mp=None):
        """Lemma A: node x, order o, functional nu. mp: the good row for -nu((t-x).), else it is computed"""
        G,R,V=s.table(o-1); g=mulmod(solve_left(G,nu[1:o+1]*IV[1:o+1]%P)[None,:],R)[0]
        if mp is None:
            T=(x*nu[:o]-nu[1:o+1])%P
            if T.any(): G,R,V=s.table(o-1,s.q+1); y=solve_left(G,T); mp=mulmod(y[None,:],R)[0]
            else: mp=np.zeros(s.cap,dtype=DT)
        m=np.zeros(s.cap,dtype=DT); v=o+1
        if any((s.c[u]-x)%P==0 for u in np.nonzero(mp)[0]): raise Fail("node used")      # equal nodes are allowed off the support of m'
        for u in np.nonzero(mp)[0]: m[u]=int(mp[u])*pow(s.c[u]-x,-1,P)%P; v=min(v,s.val[u])
        z=(int(nu[0])+sum(int(m[u])*s.z[u] for u in np.nonzero(m)[0]))%P; zs=1
        if s.linear: zs,z=z,1                              # linear problems: (A,C,z) with Az = Cz, z_s = 0 allowed
        if z==0: raise Fail("z=0")
        n=s.n; s.A[n]=(g+mulmod(m[None,:],s.A)[0])%P*pow(z,-1,P)%P; assert (sum(int(s.A[n,u])*s.z[u] for u in range(n))-x*zs)%P==0 and not s.A[n,n:].any()
        assert s.linear or 2*v>=o+1
        r=(-m)%P; r[n]=z; s.c.append(x); s.z.append(zs); s.val.append(v); s.rows.append((o,nu[:o+1].copy(),r,v)); s.n+=1; return r
    def cutspaces(s,o,nu):
        for U in (s.UR,s.UG):
            for j in U:
                if j<=o: U[j]=cut(U[j],[nu[:j+1]])
    def layer(s,o1,tau,w,kind=None):
        L=[a for a in layers(s.UR,s.UG,o1,tau,w,s.rnd,True,True,s.c) if kind is None or a[2][2]==kind]
        if not L: raise Fail("no layer")
        R2,G2,(xs,F,k),_=L[0]; r=None
        for i,(x,(o,nu)) in enumerate(zip(xs,F)): r=s.stage(x,o,nu,None if r is None else (-r)%P)
        # m' of stage i is -r_{i-1}:  -nu_i((t-x_i).) = -nu_{i-1}
        s.UR,s.UG=R2,G2; s.log.append(('layer',o1,tau,w,k))
    def pair(s,o,kind=None):
        L=[a for a in pairs(s.UR,s.UG,o,s.rnd,s.c) if a[0] not in s.c and a[1] not in s.c]
        if not L: raise Fail("no pair")
        x,X,k=L[0]
        if o==1 and s.first_node is not None: x=s.first_node   # free; used for a stage with rho_s = 0 (NOTES.md, Theorem E)
        nu=integral(X,o+1); s.stage(x,o,nu); s.cutspaces(o,nu); s.evaluation(X,o+1)
    def run(s,hist):
        for m in hist:
            if m[0]=='E': s.pair(m[1])
            else: s.layer(*m[:3],m[3] if len(m)>3 else None)
    def evaluation(s,x,o):
        """stage with m=0: value y(x)+O(h^{o+1}); needs the integral over [0,x] as a functional of order o-1"""
        s.stage(x,o,np.array([pow(x,d,P) for d in range(o+1)],dtype=DT)); s.cutspaces(o,s.rows[-1][1]); s.log.append(('eval',o))
    def dense(s,K):
        """B: coefficient rows, y' = sum_d t^d B_d k modulo h^{K+2}"""
        G,R,V=s.table(K); return np.array([mulmod(solve_left(G,np.eye(K+1,dtype=DT)[d])[None,:],R)[0] for d in range(K+1)])[:,:s.n]
    def matrix(s): return s.A[:s.n,:s.n].copy()
# ---------- rooted trees -------------------------------------------------------------------
@lru_cache(None)
def trees(n):
    def forests(m,mx):
        if m==0: yield (); return
        for k in range(min(m,mx[0]),0,-1):
            for i,t in enumerate(trees(k)):
                if (k,i)<=mx:
                    for f in forests(m-k,(k,i)): yield ((k,i),)+f
    return tuple(forests(n-1,(n-1,10**9)))
def tree_columns(A,N):
    """yields n, matrix (stages x trees) of the products of the subtree columns, gamma"""
    U={};g={}
    for n in range(1,N+1):
        T=trees(n); X=np.ones((len(A),len(T)),dtype=DT); ga=np.full(len(T),n,dtype=DT)
        for i,t in enumerate(T):
            for k,a in t: X[:,i]=X[:,i]*U[k][:,a]%P; ga[i]=ga[i]*g[k][a]%P
        g[n]=ga; U[n]=mulmod(A,X) if n<N else None; yield n,X,ga
def test_dense(A,B,N):
    """number of failing trees for n = 1..N:  B_d X = delta(d,n-1) n/gamma"""
    out=[]
    for n,X,ga in tree_columns(A,N):
        Y=mulmod(B,X); T=np.zeros_like(Y)
        if n-1<len(B): T[n-1]=[n*pow(int(a),-1,P)%P for a in ga]
        else: out.append(-1); continue
        out.append(int((Y!=T).any(0).sum()))
    return out
def test_end(A,b,N):
    out=[]
    for n,X,ga in tree_columns(A,N): out.append(int(((mulmod(b[None,:],X)[0]*ga-1)%P!=0).sum()))
    return out
# ---------- last steps ----------------------------------------------------------------------
def rndvec(rnd,n): return np.array([rnd.randrange(1,P) for _ in range(n)],dtype=DT)
def single(s,K,U1=None):
    """one stage of order K with a random functional that vanishes on U1. If the front is below K-1, it must also vanish on J UR[K-1] + (t-x) UG[K-1]"""
    x=s.rnd.randrange(1,P); C=[np.zeros((0,K+1),dtype=DT) if U1 is None else U1.reshape(-1,K+1)]
    if len(s.UR[K-1]): C.append(Jop(s.UR[K-1]))
    if len(s.UG[K-1]): C.append((top(s.UG[K-1])-x*pad(s.UG[K-1],K+1))%P)
    A=null(np.concatenate(C)); nu=mulmod(rndvec(s.rnd,len(A))[None,:],A)[0]
    if not mulmod(s.UR[K],nu[:,None].copy()).any(): raise Fail("single stage not useful")
    s.stage(x,K,nu); s.cutspaces(K,nu); s.log.append(('single',K))
def cut_down(s,K,U1):
    """single stages until UR[K] = U1 (a subspace of UR[K])"""
    while len(s.UR[K])>len(U1): single(s,K,U1)
    assert len(s.UR[K])==len(U1)==len(s.UG[K])
    if len(s.UG[K-1]): raise Fail("front")
def subspace(rnd,W,m): return mulmod(np.array([rndvec(rnd,len(W)) for _ in range(m)]).reshape(m,len(W)),W)
def finish_dense(s,K,m=None,root=False,pre=0):
    """Lemma C: the last m stages are evaluations with error O(h^{K+2}); returns their indices"""
    if K==s.q:                                         # only evaluations so far: one node y is chosen such that the integral over [0,x] becomes available
        w=len(s.UG[K]); x=s.rnd.randrange(1,P)
        while len(s.UG[K])>2: s.evaluation(s.rnd.randrange(1,P),K)
        if w<2 or m==0:
            while len(s.UG[K]): s.evaluation(s.rnd.randrange(1,P),K)
            return []
        v=[a for a in s.UG[K] if a[K]==0] or [(s.UG[K][0]*int(s.UG[K][1][K])-s.UG[K][1]*int(s.UG[K][0][K]))%P]; v=v[0]
        I0=sum(int(a)*int(b) for a,b in zip(v,integral(x,K+1)))%P; I1=sum(int(a)*int(b) for a,b in zip(v[:K],integral(x,K+1)[1:]))%P
        s.evaluation(I1*pow(I0,-1,P)%P,K); s.evaluation(x,K+1); assert not len(s.UG[K]) and not len(s.UR[K]); return [s.n-1]
    for _ in range(pre): single(s,K)
    w=len(s.UR[K]); m=w//2 if m is None else m; assert 2*m<=w or (root and 2*m<=w+1)
    m0=w-m if root and 2*m>w else m; xs=[s.rnd.randrange(1,P) for _ in range(m0)]; first=s.n
    W=cut(s.UR[K],[integral(x,K+1) for x in xs]); assert len(W)==w-m0
    cut_down(s,K,subspace(s.rnd,W,m)); first=s.n
    for x in xs: s.evaluation(x,K+1)
    if m0<m:                                           # one more: a root of the integral of the last polynomial
        u=s.UR[K]; assert len(u)==1; f=Jop(u)[0]; R=[x for x in simple_roots(list(map(int,f)),s.rnd) if x and x not in s.c]
        if not R: raise Fail("no root")
        s.evaluation(R[0],K+1)
    assert not len(s.UR[K]); return list(range(first,s.n))
def finish_second(s,K,psi,I,pre=0):
    """Lemma D: the last I stages have order K+1 and the functionals psi p_i; returns the row with functional psi"""
    for _ in range(pre): single(s,K)
    w=len(s.UR[K]); xs=[s.rnd.randrange(1,P) for _ in range(I)]; ps=suffix_products(xs)
    if I==0:
        cut_down(s,K,np.zeros((0,K+1),dtype=DT)); G,R,_=s.table(K); return mulmod(solve_left(G,psi[:K+1])[None,:],R)[0]
    assert w>=2*I+1; C=[functional(psi,ps[0],K)]
    for i in range(1,I+1): f=functional(psi,ps[i],K+1); C.append(f[1:]*IV[1:K+2]%P)
    W=cut(s.UR[K],C); assert len(W)==w-I-1; cut_down(s,K,subspace(s.rnd,W,I)); r=None
    for i,x in enumerate(xs): r=s.stage(x,K+1,functional(psi,ps[i+1],K+1),None if r is None else (-r)%P); s.cutspaces(K+1,s.rows[-1][1])
    assert not len(s.UR[K]); return r
def polyint01(a,b):
    """integral over [0,1] of the product of two polynomials"""
    return sum(int(x)*int(y)%P*int(IV[i+j+1]) for i,x in enumerate(a) for j,y in enumerate(b))%P
def polyfrom(xs):
    p=[1]
    for x in xs: p=[((p[i-1] if i else 0)-(x*p[i] if i<len(p) else 0))%P for i in range(len(p)+1)]
    return p
def reflect(p):
    """coefficients of p(1-s)"""
    from math import comb
    q=[0]*len(p)
    for d,a in enumerate(p):
        for k in range(d+1): q[k]=(q[k]+a*comb(d,k)*(-1)**k)%P
    return q
def lagrange(xs):
    out=[]
    for j,x in enumerate(xs):
        p=polyfrom([y for i,y in enumerate(xs) if i!=j]); v=1
        for i,y in enumerate(xs):
            if i!=j: v=v*(x-y)%P
        out.append([a*pow(v,-1,P)%P for a in p])
    return out
def endpoint(s,n,good,I,second,seed):
    """Theorem E. s: first part, dense order n; good: indices of stages (stage 0 included) with value y(x)+O(h^{n+1});
    second(psi,seed,nodes): (At,ct,zt,rho,e) linear system admissible at e with the row rho for psi, see finish_second. Returns A,b,p"""
    rnd=random.Random(seed); g=n+1-I; assert len(good)<=g
    D=s.dense(n-1); N=s.n; cap=N+g-len(good)
    beta=np.zeros((n+1,cap),dtype=DT); beta[1:,:N]=D*IV[1:n+1,None]%P                  # Y(t) = y0 + sum_d t^d beta_d k
    xs=[int(s.c[i]) for i in good]; A1=np.zeros((cap,cap),dtype=DT); A1[:N,:N]=s.matrix()
    ev=lambda x:mulmod(powers(x,n+1)[None,:],beta)[0]
    L=lagrange(xs)                                                                          # vanish at 0 = xs[0] for j >= 1
    assert xs[0]==0; dY=[(A1[i]-ev(x))%P for i,x in zip(good,xs)]
    for j in range(1,len(xs)):
        for d,a in enumerate(L[j]): beta[d]=(beta[d]+a*dY[j])%P
    for i,x in zip(good,xs): assert ((ev(x)-A1[i])%P==0).all()
    idx=list(good); k=N
    while len(xs)<g:
        x=rnd.randrange(2,P)
        if x in xs: continue
        A1[k]=ev(x); xs.append(x); idx.append(k); k+=1
    pi=polyfrom(xs); rp=reflect(pi)
    At,ct,zt,rho,e=second(lambda m:np.array([polyint01(rp,[0]*d+[1]) for d in range(m)],dtype=DT),seed,xs)
    n2=len(At); T=cap+n2; p=n+e+2; assert p<=2*n+2
    Bt=linear_coefficients(At,ct,zt,e); b2=np.array(zt[::-1],dtype=DT)                                                         # order e, rows B_d
    x2=[(1-int(c))%P for c in ct][::-1]; A2=At.T[::-1,::-1].copy(); rho=rho[:n2][::-1].copy()
    if any((r==0)!=(x in xs) for r,x in zip(rho,x2)): raise Fail("rho %d, node %d"%(sum(r==0 for r in rho),sum(x in xs for x in x2)))
    val=lambda q,x:sum(a*pow(x,i,P) for i,a in enumerate(q))%P
    z=[int(r)*pow(val(pi,x),-1,P)%P if r else 1 for r,x in zip(rho,x2)]
    M=np.zeros((T,T),dtype=DT); M[:cap,:cap]=A1; bt=np.zeros((n+1,T),dtype=DT); bt[:,:cap]=beta
    dbt=(bt[1:]*np.arange(1,n+1)[:,None])%P                                                 # Y'
    L=lagrange(xs)
    F=[]                                                                                    # rows of F_j = k_j - Y'(x_j)
    for j,x in zip(idx,xs): r=(-mulmod(powers(x,n)[None,:],dbt)[0])%P; r[j]=(r[j]+1)%P; F.append(r)
    F=np.array(F)
    from math import comb
    lam=[[(comb(d,k)*(-1)**k)%P for k in range(d+1)] for d in range(e+1)]                    # (1-t)^d
    Yj=np.zeros((n2,g),dtype=DT)                                                      # y(J l_j)
    for j in range(g):
        Jl=[0]+[a*int(IV[i+1])%P for i,a in enumerate(L[j])]; w=np.array([polyint01(lam[d],Jl) for d in range(e+1)],dtype=DT)
        Yj[:,j]=mulmod(w[None,:],Bt)[0][::-1]
    G=np.zeros((n2,T),dtype=DT)                                                       # rows of K - z F_pi
    for a in range(n2):
        Yx=mulmod(powers(x2[a],n+1)[None,:],bt)[0]; zh=(mulmod(Yj[a:a+1],F)[0]+mulmod(A2[a:a+1],G)[0])%P
        M[cap+a]=(Yx+zh*pow(z[a],-1,P))%P; assert not M[cap+a,cap+a:].any() and sum(map(int,M[cap+a]))%P==x2[a]
        r=(-mulmod(powers(x2[a],n)[None,:],dbt)[0])%P; r[cap+a]=(r[cap+a]+1)%P
        lx=np.array([[val(l,x2[a]) for l in L]],dtype=DT); G[a]=(z[a]*((r-mulmod(lx,F)[0])%P))%P
    b=mulmod(powers(1,n+1)[None,:],bt)[0]; w=np.array([[polyint01(l,[1]) for l in L]],dtype=DT)
    b=(b+mulmod(w,F)[0]+mulmod(b2[None,:],G)[0])%P
    return M,b,p
def linear_coefficients(A,c,z,e):
    """rows B_d with B_d w(A,C)z = coefficient of t^d of w(J,t)1, |w| <= e, from the definition"""
    n=len(A); c=np.array(c,dtype=DT)%P; new=np.zeros((1,n+e+1),dtype=DT); new[0,:n]=z; new[0,n]=1; R=new
    for _ in range(e):
        x,q=new[:,:n],new[:,n:]; Jq=np.zeros_like(q); Jq[:,1:]=q[:,:-1]*IV[1:e+1]%P; tq=np.zeros_like(q); tq[:,1:]=q[:,:-1]
        V=np.concatenate([np.concatenate([mulmod(x,A.T.copy()),Jq],1),np.concatenate([x*c%P,tq],1)]); V0=np.concatenate([R,V]); p=rref(V0); V0=V0[:len(p)]
        assert all(i<n for i in p),"not admissible"; R=V0; new=V0
    B=[]
    S=R.copy(); p=rref(S)                               # S = (X | Q), B X^T = Q^T; pivots are stage columns
    B=np.zeros((e+1,n),dtype=DT)
    for i,j in enumerate(p): B[:,j]=S[i,n:]
    assert ((mulmod(B,S[:,:n].T.copy())-S[:,n:].T)%P==0).all(); return B
def dense5(seed,cap=60):
    """8 stages, dense order 5; the last one is an evaluation with error O(h^6) (NOTES.md, Section 4). Linear equations only.
    Stages 1-4: order 4 on [0,X] with the nodes 0, c2, X/2, X and Simpson's weights; stage 5: evaluation at X."""
    s=NL(cap,seed); X=s.rnd.randrange(2,P); s.spaces(1,1); s.layer(1,1,1); s.spaces(2,4); s.evaluation(X*pow(2,-1,P)%P,2)
    nu=integral(X,4); s.stage(X,3,nu); s.cutspaces(3,nu); s.evaluation(X,4); assert [len(s.UR[j]) for j in (2,3,4)]==[0,1,3]
    single(s,4); g=finish_dense(s,4); assert s.n==8; return s,[0]+g
