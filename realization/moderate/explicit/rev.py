"""Reversed part: free stages and a chain for psi = pi(1-d tau), with given forward marks. python3 rev.py K e nstarts seed [sol]"""
import numpy as np, sys, json, time
from scipy.optimize import least_squares
from polysolve import seedU,run,nfree,Par,cut,norm,Jp,polymul,RV,S0
MARKS={7:[[0.1104647658,0.6183639901],[0.8895352342,0.3816360099]],
 8:[[.07865199362,.4429367866],[.08094857631,.7670117742],[.4011096185,.3366177717],[.4633556855,.6773078970],[.5366443145,.3226921030],[.5988903815,.6633822283],[.9190514237,.2329882258],[.9213480064,.5570632134]]}
def third(K,x1,x2,s):
    """third mark for K=8: root of the last integral"""
    from fwd import I_,E_
    U=seedU(10,9); q=U[6][0]; n=9
    w=norm(np.convolve(q,[-s,1])); V=np.array([Jp(Jp(q)),np.convolve(Jp(q),[-s,1]),np.convolve(w,[-s,1])])
    M=np.array([[I_(x1,n)@v for v in V],[E_(x1,n)@v for v in V]]).T; h=np.linalg.lstsq(M,np.array([I_(x2,n)@v for v in V]),rcond=None)[0]; T=I_(x2,n)-h[0]*I_(x1,n)-h[1]*E_(x1,n)
    L=U[8]
    for f in (T,I_(x1,n),E_(x1,n),E_(x2,n)): L=cut(L,f)
    g=Jp(L[0]); den=np.array([0,0,1.0])
    for y in [1.0,x1,x2]: den=np.convolve(den,[y*y,-2*y,1])
    qq,R=np.polydiv(g[::-1],den[::-1]); return -qq[1]/qq[0],abs(R).max()
GL=np.polynomial.legendre.leggauss(24)
def residual(v,e,mk0,I,detail=False):
    par=Par(v); a=par(); d=par(); pi=np.array([1.0])
    for x in [0.0]+[a*y for y in mk0]: pi=polymul(pi,np.array([1-x,-d]))
    nd=(GL[0]+1)/(2*d); wt=GL[1]/(2*d); W=wt*np.polyval(pi[::-1],nd); q,ords=RV[e]; V=seedU(q,e+1); ro=[]; run(V,ords,par,20,ro); xs=[par() for _ in range(I)]
    pw=nd[None,:]**np.arange(e+2)[:,None]; MP=[]; w=W.copy(); m=pw@w; MP.append(m/np.linalg.norm(m))
    for x in xs[::-1]: w=w*(nd-x); m=pw@w; MP.insert(0,m/np.linalg.norm(m))
    r=[]; L=V[e]
    for u in L: r.append(MP[0][:e+1]@u)
    for i in range(1,I+1):
        for u in L: r.append(MP[i]@Jp(u))
        L=cut(L,MP[i])
    if detail: return dict(a=a,d=d,rev=[(H,x) for H,x,_ in ro],chain=xs,left=len(L))
    return np.array(r)
if __name__=='__main__':
    K,e,ns,seed=map(int,sys.argv[1:5]); sol=MARKS[K]; rng=np.random.default_rng(seed); S8=[.03334381789,.03408320371,.6944125197,.5399534795,.4600465205,.3055874803,.9659167963,.9666561821]
    if K==8: sol=[m+[third(8,m[0],m[1],s)[0]] for m,s in zip(sol,S8)]; print("marks",np.round(sol,5).tolist())
    q,o=RV[e]; n2,_=nfree(q,o,e+1); g=2+len(sol[0]); I=K+2-g; n=2+n2+I; print("K",K,"e",e,"p",K+e+3,"I",I,"stages",{7:18,8:22}[K]+I+S0[q]+len(o),"unknowns",n)
    best=[]; t0=time.time()
    for t in range(ns):
        mk=[1.0]+sol[rng.integers(len(sol))]
        v=np.concatenate([[rng.uniform(.3,1),rng.uniform(.3,1)],rng.uniform(-.2,1.5,n2),rng.uniform(0,1.5,I)])
        lo=np.full(n,-20.0); hi=np.full(n,20.0); lo[:2]=.05; hi[:2]=1.5
        try: s=least_squares(residual,v,args=(e,mk,I),bounds=(lo,hi),max_nfev=300,xtol=1e-15,ftol=1e-15,gtol=1e-15)
        except (np.linalg.LinAlgError,ValueError) as x: continue
        res=np.sqrt(2*s.cost); best.append(res)
        if res<1e-11:
            J=np.linalg.svd(s.jac,compute_uv=False); D=residual(s.x,e,mk,I,True); print("res %.1e sv %.1e..%.1e eqs %d"%(res,J[0],J[-1],len(s.fun)),np.round(mk,4).tolist(),{k:np.round(x,4).tolist() for k,x in D.items()},flush=True)
            with open('tmp/rev_K%de%d.jsonl'%(K,e),'a') as f: f.write(json.dumps(dict(mk=mk,v=s.x.tolist(),res=res))+'\n')
    print("best",np.sort(best)[:12],"time",time.time()-t0)
