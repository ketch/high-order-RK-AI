"""SDIRK methods for linear problems with e+e'+3 = p (Theorem 3).  python3 sdirk_matched.py PMIN PMAX
The last level of the first system is chosen such that U_1(e+1) is nearly orthogonal to V(e'+1); a few single stages finish (NOTES.md, Section 3).
All words are tested through the closure of the stacked columns; order p+1 must fail."""
from sdirk import *; from joining import join
from math import factorial as F
def pairing(V,m):
    """functionals f -> <v(1-t) f(t)> on P_{m-1}"""
    be=np.array([[F(d)%P*(F(j)%P)%P*inv(F(d+j+1))%P for j in range(m)] for d in range(V.shape[1])],dtype=DT); return mul(V,be)
def root_of(s,f):
    Z=[r for r in simple_roots(f,s.rnd) if r and r not in s.c]; return s.rnd.choice(Z) if Z else None
def matched(p,mode,g,sd,e1,e2):
    """e1+e2+3 = p"""
    R=build(e2,g,sd+1000,mode,None,True); V=pairing(R.space(e2+1),e1+2); s=Sys(500,sd); s.first(g); root=mode!='rational'; U=s.space(1); free=0
    if e1>0:
        U=levels(s,U,1,e1,g,mode)
        while 2*len(U)>e1+(2 if root else 1): U=single(s,U,e1,g)
    if e1==0: W=U
    else:                                                  # last level k = e1, if possible with functionals in V
        k=e1; W=np.eye(k+2,dtype=DT)
        while len(U):
            a,w=len(U),len(W); _,pv=rref(mul(V,W.T).T); Vi=V[pv]; al=len(pv); nu=x=None      # functionals of V that are independent on the present W
            if al>2*a: x=s.rnd.randrange(1,P)
            elif al==2*a and root: pts=list(range(2,a+4)); x=root_of(s,interpolate(pts,[det(mul(Sx(U,y,g),Vi.T)) for y in pts]))
            if x is not None:
                N=null(mul(Sx(U,x,g),Vi.T)); nu=mul(mul(rvec(s.rnd,len(N))[None,:],N),Vi)[0]
                if not mul(U,nu[:k+1][:,None]).any(): nu=None
            if nu is None:                                 # as in level_paired
                free+=1
                if 2*a<w: x=s.rnd.randrange(1,P)
                else: assert root; _,pc=rref(W); pts=list(range(2,a+4)); x=root_of(s,interpolate(pts,[det(Sx(U,y,g)[:,pc]) for y in pts]))
                if x is None: raise Fail("no root")
                N=null(Sx(U,x,g)); nu=mul(rvec(s.rnd,len(N))[None,:],N)[0]
                if not mul(U,nu[:k+1][:,None]).any(): raise Fail("not useful")
            s.stage(x,g,k+1,nu); U=cut(U,nu[:k+1]); W=cut(W,nu)
    while mul(V,W.T).any(): nu=mul(rvec(s.rnd,len(V))[None,:],V)[0]; s.stage(s.rnd.randrange(1,P),g,e1+1,nu); W=cut(W,nu)
    return join(s.matrix(),R.matrix(),p)
def best(p,mode,g,seeds=range(1,60)):
    out=[]
    for e1 in {(p-3)//2,p-3-(p-3)//2,(p-3)//2+1,(p-3)//2-1}:
        e2=p-3-e1; c={}
        if e2<0 or e1<0: continue
        for sd in seeds:
            try: A,b=matched(p,mode,g,sd,e1,e2)
            except Fail: continue
            if len(A) not in c: c[len(A)]=(sd,A,b)
            if mode=='rational' or sd>20: break
        if c: n=min(c); out.append((n,e1,e2)+c[n])
    return min(out,key=lambda r:r[:3])
if __name__=="__main__":
    g=inv(7)
    for p in range(int(sys.argv[1]),int(sys.argv[2])+1):
        q=(p+1)//2; lower=q*(q+1)//2 if p%2==0 else (q*q+1)//2; row=[]
        for mode in ('optimal','rational'):
            r=best(p,mode,g); assert linear_order(r[4],r[5],p)==p and (np.diag(r[4])==g).all() and r[0]>=lower; row.append(r[:4])
        print("p %d  lower bound %d | algebraic nodes: %d stages (e,e',seed %s) | rational: %d %s"%(p,lower,row[0][0],row[0][1:],row[1][0],row[1][1:]),flush=True)
