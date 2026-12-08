# case (C), U0 part: nodes p,q,l (stage order, order-3 rows), R nodes e1<e2<e3, X affine. params: s, e's, tau
import numpy as np, sys, time, itertools
from scipy.optimize import linprog, minimize
def b3(s):
    r=np.roots([35,-60-10*s,30+12*s,-4-3*s])
    if abs(r.imag).max()>1e-12: return None
    x=np.sort(r.real)
    if x[0]<=0: return None
    w=np.linalg.solve(np.vander(np.r_[0,x],4,increasing=True).T,1/np.arange(1,5))
    if w.min()<-1e-13: return None
    return x,w
I=lambda c:sum(ck/(k+1) for k,ck in enumerate(c))
from numpy.polynomial import polynomial as P
def AB(p,q,phi):
    W=P.polymul([1,-1],P.polyfromroots([0,p,q])); m0=I(W); m1=I(P.polymul([0,1],W)) # A' m0+B' m1=0
    Bp=phi; Ap=-phi*m1/m0; return .5-Ap,.5-Bp
def lpC(x,b,e,phi,useX=True,full=False):
    p,q,l=x; nodes=np.r_[e,p,q]; U=[(0,k) for k in range(3)]+[(1,k) for k in range(4)]+[(2,k) for k in range(5)]
    N=len(U); A,B=AB(p,q,phi)
    Ae=[];be=[];Au=[];bu=[]
    for i in range(3):
        for d in (1,2): Ae.append([nodes[k]**d*b[a] if a==i else 0 for a,k in U]); be.append(b[i]*x[i]**(d+1)/(d+1))
        Au.append([b[a] if a==i else 0 for a,k in U]); bu.append(b[i]*x[i])
    Ae.append([b[a]*nodes[k]**3 for a,k in U]); be.append(1/20)
    Ae.append([b[a]*x[a]*nodes[k]**3 for a,k in U]); be.append(1/24)
    Ae.append([b[a]*nodes[k]**4 for a,k in U]); be.append(1/30)
    if useX:
        for j in range(3): Ae.append([b[a]*(x[a]-A-B*e[j]) if k==j else 0 for a,k in U]); be.append(0)
    Ae=np.array(Ae);be=np.array(be);Au=np.array(Au);bu=np.array(bu);m=len(be)
    G=np.block([[Ae,-np.ones((m,1))],[-Ae,-np.ones((m,1))],[Au,-np.ones((len(bu),1))]])
    r=linprog(np.r_[np.zeros(N),1],A_ub=G,b_ub=np.r_[be,-be,bu],method='highs')
    return (r,U,A,B) if full else r.fun
def run(perm,T,rng,useX=True):
    def f(z):
        Q=b3(z[0]); e=z[1:4]
        if Q is None or min(e)<=0: return 9
        x=Q[0][perm]; b=Q[1][1:][perm]; return lpC(x,b,e,z[4],useX)
    t0=time.time(); L=[]
    while time.time()-t0<T*.4:
        z=np.r_[rng.standard_cauchy()*1.5,np.sort(rng.random(3)),rng.normal()]; v=f(z)
        if v<9: L.append((v,tuple(z)))
    L.sort(); o=[]
    for v,z in L[:40]:
        if time.time()-t0>T: break
        R=minimize(f,z,method='Nelder-Mead',options=dict(maxfev=500,xatol=1e-9,fatol=1e-14)); o.append((R.fun,R.x.round(4).tolist()))
        if R.fun<1e-12: break
    o.sort(); return len(L),o[:2]
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for perm in itertools.permutations(range(3)):
        print(perm,'noX',run(list(perm),2,rng,False)); print(perm,'X  ',run(list(perm),7,rng,True),flush=True)
