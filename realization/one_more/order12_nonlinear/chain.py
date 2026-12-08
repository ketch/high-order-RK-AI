"""Left chain of branch K-II: (p,q) -> c9 (<=2 roots), a (<=5 roots), c10 (roots), Pi11 = polynomial in tP_4 killed by zeta7, zeta8, phi9, phi10.
All nodes divided by a; tau = t/a."""
import numpy as np, warnings
from kii import K,TL,t8,BE
warnings.filterwarnings('ignore')
k=np.arange(2,6)
def dl(x): return x**K*1.0
def base(p,q):
    t7=10*p**3-15*p**4+6*p**5
    return np.array([dl(p)-t7,dl(q)-t8(p,q)])
def mat(c,Z): return np.concatenate([np.array([(k+1)*r[k-1]-c*k*r[k-2] for r in Z]),-np.array([r[k-1] for r in Z])]).T
def finish(co,c,Z):
    m=len(Z); f=np.zeros(6); f[1:]=K[1:]*(co[:m]@Z)[:5]; f[0]=(f[1]-co[m:]@Z[:,0])/c; return f
def nullv(M,m):
    s=np.linalg.norm(M,axis=0); V=np.linalg.svd(M/s)[2]; return V[-m:]/s
def polyroots(fun,deg,scale=1.5):
    x=scale*np.cos(np.pi*(np.arange(deg+1)+.5)/(deg+1)); y=np.array([fun(v) for v in x])
    r=np.polynomial.chebyshev.Chebyshev.fit(x,y,deg,domain=[-scale,scale]).roots()
    return r[np.abs(r.imag)<1e-7].real
def phi9(c9,Z):
    f=finish(nullv(mat(c9,Z),1)[0],c9,Z); return f/np.linalg.norm(f)
def phi10fun(Z3,tl):
    """c10 -> det whose zeros are the admissible c10: 4 equations k=2..5 + (phi(tL)=0), 6 unknowns, modulo phi9 (remove by fixing the coefficient of phi J at phi9's own solution)"""
    def g(c):
        M=mat(c,Z3)
        # solution space is 2-dim and contains phi9; append phi(tL)*c (k=1 multiplied by c) as row and a row normal to phi9's coefficients
        row=np.zeros(6)
        for j in range(6):
            co=np.zeros(6); co[j]=1; m=3; f=np.zeros(6); f[1:]=K[1:]*(co[:3]@Z3)[:5]; f[0]=(f[1]-co[3:]@Z3[:,0]); 
            row[j]=f[0]*tl[0]+c*(f[1:]@tl[1:])
        return M,row
    return g
def chain(p,q,amax=30):
    Z=base(p,q); out=[]
    s=np.linalg.norm(Z,axis=1)
    for c9 in polyroots(lambda c:np.linalg.det(mat(c,Z/s[:,None])),2):
        if min(abs(c9-x) for x in (0,1,p,q))<1e-6: continue
        co=nullv(mat(c9,Z),1)[0]; f9=finish(co,c9,Z); n9=np.linalg.norm(f9); f9=f9/n9; co=co/n9
        ar=np.roots((f9*TL[1:])[::-1]); 
        for a in ar[np.abs(ar.imag)<1e-10].real:
            if abs(a)<1e-3: continue
            tl=TL[1:]*a**K; tl=tl/np.linalg.norm(tl); Z3=np.array([Z[0],Z[1],f9])
            g=phi10fun(Z3,tl); w9=np.array([co[0],co[1],0,0,0,0])
            def det(c):
                M,row=g(c); w=np.array([co[0],co[1],0,co[2],co[3],c9-c]); w=w/np.linalg.norm(w)
                return np.linalg.det(np.concatenate([M,[row],[w]]))
            cand=[]
            for c10 in polyroots(det,6):          # the fit is inaccurate far from [-1.5,1.5]: refine by the secant method
                x0,x1=c10,c10*(1+1e-5)+1e-7; d0,d1=det(x0),det(x1)
                for _ in range(40):
                    if d1==d0: break
                    x2=x1-d1*(x1-x0)/(d1-d0); x0,d0=x1,d1; x1=x2; d1=det(x1)
                    if abs(x1-x0)<1e-14*(1+abs(x1)): break
                if abs(x1-x0)<1e-9*(1+abs(x1)) and not any(abs(x1-y)<1e-7*(1+abs(y)) for y in cand): cand.append(x1)
            for c10 in cand:
                if min(abs(c10-x) for x in (0,1,p,q,c9))<1e-6: continue
                M,row=g(c10); w=np.array([co[0],co[1],0,co[2],co[3],c9-c10]); w/=np.linalg.norm(w)
                B=np.concatenate([M,[row],[w]]); sv=np.linalg.svd(B)
                f10=finish(sv[2][-1],c10,Z3); f10/=np.linalg.norm(f10)
                N=np.array([Z[0][:5],Z[1][:5],f9[:5],f10[:5]]); ss=np.linalg.norm(N,axis=0)
                # polynomial in tau, coefficients deg 1..5;   phi(t^6) is not needed
                S=np.linalg.svd(N/ss); Pi=S[2][-1]/ss
                out.append((c9,a,c10,Pi,sv[1][-1]/sv[1][0],S[1][-1]))
    return out
def hat(a,Pi):
    """phihat[s^k], k=1..6, s=1-t, normalized"""
    P=Pi/a**np.arange(1,6)
    f=np.array([sum(P[j-1]*BE(i,j) for j in range(1,6)) for i in range(1,6)])
    # s L(1-s) = -s L(s): phihat(s L(s)) = 0
    f6=-(f@TL[1:6])/TL[6]; f=np.append(f,f6); return f/np.linalg.norm(f)
def res_I1(f):
    h=f[2:]/np.array([6,12,20,30.]); h=h/np.linalg.norm(h)
    return np.array([h[0]*h[2]-h[1]**2,h[1]*h[3]-h[2]**2])
if __name__=='__main__':
    np.set_printoptions(linewidth=180,precision=6)
    for p,q in ((.4,.7),(.43,.25),(1.3,.6)):
        for o in chain(p,q): print(p,q,o[:3],'%.1e %.1e'%o[4:],res_I1(hat(o[1],o[3])))
