"""Systems with all diagonal entries equal to gamma (NOTES.md, Section 2), built level by level.
mode 'rational': linear equations only (the proved construction, floor((K+1)^2/4)+K stages for K >= 1).
mode 'optimal': at even levels one node is a root of a determinant; floor((K+2)^2/4) stages, the minimum for invertible diagonals."""
from core import *
def level_paired(s,U,k,gamma,root):
    """adds dim U stages of order k+1 that are useful at the orders k and k+1. Returns U(k+1). U: basis of U(k); U(k+1) is P_{k+1} at the start"""
    W=np.eye(k+2,dtype=DT)
    while len(U):
        a,w=len(U),len(W)
        if 2*a<w: x=s.rnd.randrange(1,P)
        elif 2*a==w and root:
            C=np.zeros((w,w),dtype=DT); M,p=rref(W); pts=list(range(2,a+4))      # coordinates in W: the pivot columns
            f=interpolate(pts,[det(Sx(U,x,gamma)[:,p]) for x in pts]); assert not any(f[a+1:]); R=[r for r in simple_roots(f,s.rnd) if r and r not in s.c]
            if not R: raise Fail("no root")
            x=s.rnd.choice(R)
        else: raise Fail("too many conditions")
        S=Sx(U,x,gamma); r=rank(S); 
        if r!=(2*a if 2*a<w else 2*a-1): raise Fail("rank")
        N=null(S); nu=mul(rvec(s.rnd,len(N))[None,:],N)[0]
        if not mul(U,nu[:,None]).any(): raise Fail("not useful at k")
        s.stage(x,gamma,k+1,nu); a0=len(U); U=cut(U,nu[:k+1]); W=cut(W,nu); assert len(U)==a0-1 and len(W)==w-1
    return W
def single(s,U,k,gamma,keep=None):
    """free stage of order k (all functionals of order k-1 are available)"""
    nu=rvec(s.rnd,k+1) if keep is None else mul(rvec(s.rnd,k+1-len(keep))[None,:],null(keep))[0]; s.stage(s.rnd.randrange(1,P),gamma,k,nu); return cut(U,nu)
def levels(s,U,k0,k1,gamma,mode):
    """levels k0..k1-1, each with single stages and stages useful at two orders. If a root is missing in F_P, the last two levels are repeated with other random numbers"""
    hist={k0:(s.snap(),U)}; k=k0; tries=0
    while k<k1:
        try:
            while 2*len(U)>k+(1 if mode=='rational' else 2): U=single(s,U,k,gamma)
            U=level_paired(s,U,k,gamma,mode!='rational'); k+=1; hist[k]=(s.snap(),U)
        except Fail:
            tries+=1
            if tries>400: raise
            k=max(k0,k-1-(tries%7==0)); t,U=hist[k]; s.restore(t)
    return U
def build(K,gamma,seed=1,mode='rational',cap=None,tail=False):
    """SDIRK system admissible at K, distinct nodes, z = 1. tail: the stages of the last level are useful at K+1 as well (same number of stages)"""
    s=Sys(cap or (K+2)**2//4+K+4,seed); gamma%=P; s.first(gamma)
    if K==0: return s
    U=null(s.table(1)[0]); assert len(U)==1; U=levels(s,U,1,K+(1 if tail else 0),gamma,mode)
    while len(U) and not tail: U=single(s,U,K,gamma)
    return s
def attempt(f,seeds=range(1,400)):
    bad={}
    for sd in seeds:
        try: return f(sd),sd
        except Fail as e: bad[str(e)]=bad.get(str(e),0)+1
    raise Exception(("no construction",bad))
if __name__=="__main__":
    for mode in ('rational','optimal'):
        for K in range(0,int(sys.argv[1])+1):
            g=123456789; s,sd=attempt(lambda sd:build(K,g,sd,mode)); A=s.matrix(); pr=profile(A,K+1); n=len(A)
            assert (np.diag(A)==g).all() and len(set(s.c))==n and all(a for d,a in pr[:K+1]) and not pr[K+1][1]
            f=(K+2)**2//4 if mode=='optimal' else max(1,(K+1)**2//4+K); print(mode,"K",K,"stages",n,"formula",f,"dim E",[d for d,_ in pr],"seed",sd,flush=True); assert n==f==pr[K][0]
