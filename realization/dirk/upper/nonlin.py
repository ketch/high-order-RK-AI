"""Nonlinear problems with diagonal entries: dense output by generations (Theorem 5) and the endpoint correction (Theorem 6)."""
from sdirk import *
def ev_stage(s,x,kappa,o): return s.stage(x,kappa,o,powers(x,o+1))           # value y(x)+O(h^{o+1}); m' = 0
def new_node(s):
    while True:
        x=s.rnd.randrange(2,P)
        if x not in s.c: return x
def dense_sdirk(gens,gamma,seed,mode):
    """gens = [K_1,K_2,...]: after generation i all functionals of order K_i are available, dense order K_i+1. K_1 <= 3, K_{i+1} <= 2(K_i+1)+1"""
    s=Sys(600,seed,linear=False); s.first(gamma); s.vmin=2; K=gens[0]; assert K<=3; U=s.space(1)
    if K==0: return s
    if K>1: U=levels(s,U,1,K,gamma,mode)
    while len(U): U=single(s,U,K,gamma)
    for K2 in gens[1:]:
        q=K+1; assert K<K2<=2*q+1; s.vmin=q+1
        for _ in range(q+1): ev_stage(s,new_node(s),gamma,q)
        if K2>q:
            U=np.eye(q+2,dtype=DT); U=levels(s,U,q+1,K2,gamma,mode)
            while len(U): U=single(s,U,K2,gamma)
        assert min(s.val[-(q+1):])>=q+1; K=K2
    return s
def poly_int(a,b): return sum(int(x)*int(y)%P*int(IV[i+j+1]) for i,x in enumerate(a) for j,y in enumerate(b) if x and y)%P
def from_roots(xs):
    p=[1]
    for x in xs: p=[((p[i-1] if i else 0)-(x*p[i] if i<len(p) else 0))%P for i in range(len(p)+1)]
    return p
def lagrange(xs):
    out=[]
    for j,x in enumerate(xs):
        p=from_roots([y for i,y in enumerate(xs) if i!=j]); v=1
        for i,y in enumerate(xs):
            if i!=j: v=v*(x-y)%P
        iv=inv(v); out.append([a*iv%P for a in p])
    return out
val=lambda q,x:sum(int(a)*pow(int(x),i,P) for i,a in enumerate(q))%P
def endpoint(s,n,gamma,At,e,seed):
    """Theorem 6. s: method of dense order n. At: linear system (c = At 1) admissible at e <= n, any diagonal. The n+1 evaluations have the diagonal entry gamma.
    If gamma = 0 and the first stage is explicit, it is used as the evaluation at 0. Returns A,b,p = n+e+2"""
    assert 0<=e<=n; rnd=random.Random(seed); N=s.n; share=1 if gamma%P==0 and s.A[0,0]==0 else 0; n2=len(At); ct=rsum(At); X2=[(1-int(c))%P for c in ct][::-1]
    cap=N+n+1-share; T=cap+n2; beta=np.zeros((n+1,T),dtype=DT); beta[1:,:N]=s.coefficient_rows(n-1)*IV[1:n+1,None]%P                  # Y = y0 + sum t^d beta_d k
    dbeta=beta[1:]*np.arange(1,n+1)[:,None]%P; Y=lambda x:mul(powers(x,n+1)[None,:],beta)[0]; dY=lambda x:mul(powers(x,n)[None,:],dbeta)[0]
    M=np.zeros((T,T),dtype=DT); M[:N,:N]=s.matrix(); xs=[0]*share; G=[]
    if share: r=(-dY(0))%P; r[0]=(r[0]+1)%P; G.append(r)
    for i in range(N,cap):
        x=rnd.randrange(2,P); assert x not in xs and x not in X2; d=dY(x); M[i]=(Y(x)-gamma*d)%P; M[i,i]=(M[i,i]+gamma)%P; r=(-d)%P; r[i]=(r[i]+1)%P; G.append(r); xs.append(x)
    G=np.array(G); L=lagrange(xs); pi=from_roots(xs)
    pr=[0]*len(pi)                                          # pi(1-s)
    for d,a in enumerate(pi):
        for k in range(d+1): pr[k]=(pr[k]+a*comb(d,k)*(-1)**k)%P
    Bt=coefficient_rows(At,e); psi=np.array([poly_int(pr,[0]*d+[1]) for d in range(e+1)],dtype=DT); rho=mul(psi[None,:],Bt)[0]
    R,_=stacked(At,e)[-1]; N0=null(R[:,:n2])                # rows of order e with functional 0
    if len(N0): rho=(rho+mul(rvec(rnd,len(N0))[None,:],N0)[0])%P
    rho=rho[::-1]
    if not rho.all(): raise Fail("rho_s = 0")
    z=[int(r)*inv(val(pi,x))%P for r,x in zip(rho,X2)]; A2=At.T[::-1,::-1]
    lam=[[(comb(d,k)*(-1)**k)%P for k in range(d+1)] for d in range(e+1)]                                                              # (1-t)^d
    yv=np.zeros((n2,n+1),dtype=DT)                          # y((J-gamma) l_i) + gamma z l_i(X2)
    for i,l in enumerate(L):
        Jl=[0]+[a*int(IV[k+1])%P for k,a in enumerate(l)]; Jl=[(a-gamma*(l[k] if k<len(l) else 0))%P for k,a in enumerate(Jl)]
        yv[:,i]=mul(np.array([[poly_int(lam[d],Jl) for d in range(e+1)]],dtype=DT),Bt)[0][::-1]
        for a in range(n2): yv[a,i]=(yv[a,i]+gamma*z[a]%P*val(l,X2[a]))%P
    G2=np.zeros((n2,T),dtype=DT)
    for a in range(n2):
        lx=np.array([[val(l,X2[a]) for l in L]],dtype=DT); r=(-dY(X2[a])-mul(lx,G)[0])%P; r[cap+a]=(r[cap+a]+1)%P; G2[a]=r*z[a]%P
        w=(mul(yv[a:a+1],G)[0]+mul(A2[a:a+1].copy(),G2)[0])%P; M[cap+a]=(Y(X2[a])+w*inv(z[a]))%P; assert not M[cap+a,cap+a+1:].any() and sum(map(int,M[cap+a]))%P==X2[a] and M[cap+a,cap+a]==A2[a,a]
    b=(Y(1)+mul(np.array([[poly_int(l,[1]) for l in L]],dtype=DT),G)[0]+mul(np.ones((1,n2),dtype=DT),G2)[0])%P
    return M,b,n+e+2
