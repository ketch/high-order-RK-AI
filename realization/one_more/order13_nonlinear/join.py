"""Solutions of the join equations (7 equations, 10 unknowns), random starts, then test of one tableau-free identity."""
import sys,time,warnings
from fun import *
warnings.filterwarnings('ignore')
def lm(f,x,it=60,tol=1e-13,maxstep=.3,ok=None):
    lam=1e-3; r=f(x); 
    for _ in range(it):
        J=jac(f,x); D=np.sqrt((J*J).sum(0))+1e-12
        for t in range(8):
            M=np.concatenate([J/D,np.sqrt(lam)*np.eye(len(x))]); d=-np.linalg.lstsq(M,np.concatenate([r,np.zeros(len(x))]),rcond=None)[0]/D
            n=(np.abs(d)/(1+np.abs(x))).max(); d=d*min(1,maxstep/n); rn=f(x+d)
            if np.isfinite(rn).all() and np.linalg.norm(rn)<np.linalg.norm(r) and (ok is None or ok(x+d)): x=x+d;r=rn;lam*=.1;break
            lam=max(lam,1e-14)*10
        else: break
        if np.linalg.norm(r)<tol: break
    return np.linalg.norm(r),x
def mind(v): v=np.sort(v); return np.min(np.diff(v))
def nodesL(X): p,q,a,r10,r11,s=X[:6]; return a*np.concatenate([[0],left(p,q,r10,r11,s)[0]])
def start(rng):
    from numpy.polynomial import polynomial as Po
    while 1:
        p,q=rng.uniform(-.6,2.5,2); a=rng.uniform(.1,.9); r10,r11=rng.uniform(-.3,1.3,2)/a; s11=rng.uniform(0,np.pi); X=np.array([p,q,a,r10,r11,s11])
        nod,t,Z,R=left(p,q,r10,r11,s11); V=VR(Z[2:],a); d1=np.eye(6)[0]; d2=2*np.eye(6)[1]; xs=np.linspace(-1,1,4); V=np.array([sc(x) for x in V]); g=lambda x:np.array([0,0,6,12*x,20*x*x,30*x**3])
        dt=[np.linalg.det(np.array([V@g(x),V@d2,V@d1])) for x in xs]; ro=np.roots(np.polyfit(xs,dt,3)); ro=ro[np.abs(ro.imag)<1e-9].real
        if not len(ro): continue
        C=rng.choice(ro); kv=np.linalg.lstsq(np.array([V@d2,V@d1]).T,-V@g(C),rcond=None)[0]
        X=np.concatenate([X,[C,*kv,0]]); r=E_join(X,True); MJ=r[7]; th=np.linspace(0,np.pi,60,endpoint=False); X[9]=th[np.argmin([np.linalg.norm(E3f(MJ,r[8],x)[0]) for x in th])]; return X
if __name__=='__main__':
    np.set_printoptions(linewidth=200,precision=6,suppress=True)
    rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); n=c=0
    while time.time()-t0<float(sys.argv[2]):
        n+=1
        try: r,x=lm(E_join,start(rng))
        except np.linalg.LinAlgError: continue
        if r<1e-11: c+=1; print('%.1e'%r,x,'nodes',nodesL(x),'mind %.1e'%mind(nodesL(x)),'sv %.1e'%np.linalg.svd(jac(E_join,x))[1][-1],flush=True)
    print(n,c)
