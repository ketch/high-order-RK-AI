"""K-II x hat-A-I: three equations after eliminating the mixing parameter of stages 15,16, unknowns c11,r2,r3,r6.
usage: nl3.py SEED SECONDS p q c9 a c10"""
import fastjoin, build as Bd, sys, time, warnings, functools
from build import *
from search_I1 import track
warnings.filterwarnings('ignore'); np.set_printoptions(linewidth=200,precision=6)
tr=functools.lru_cache(None)(lambda p,q,r: track(p,q,r))
Bd.track=lambda p,q,r: tr(p,q,tuple(r))
PAIR={(3,4),(5,6),(14,15)}
def mind(c): return min(abs(c[i]-c[j]) for i in range(19) for j in range(i) if (j,i) not in PAIR)
def ev(s,q,rs=.3):
    A,b,c,i=Bd.build(s,q[0],q[1],q[2],rs,q[3]); t,h,e=nonlinear(A,b); k=t[4]; t=t/k; h=h/k
    E1,E2,E3=b@t**2,b@(c*t*t),b@(t*h); d=t[14]-t[15]; rho=(h[14]-h[15])/d
    return np.array([t[18],E2-c[14]*E1,E3-rho*E1]),(E1,E2,E3),A,b,c,t,h,i
def gsc(f): 
    _,_,A,b,c,t,h,i=f; 
    return np.array([np.abs(t[11:]).max(),np.sqrt(np.sum((b*t*t*(c-c[14]))**2)),np.sqrt(np.sum((b*t*h)**2))])
def solve(s,q,it=60,tol=1e-9,dmin=1e-3):
    q=np.array(q,float); f=ev(s,q); 
    if mind(f[4])<dmin or f[7][3][0]>1e-7: return None
    for k in range(it):
        sc=gsc(f); e=f[0]/sc; J=np.zeros((3,4)); st=1e-5
        for j in range(4):
            y=q.copy();y[j]+=st;z=q.copy();z[j]-=st; J[:,j]=(ev(s,y)[0]-ev(s,z)[0])/sc/(2*st)
        U,S,V=np.linalg.svd(J,full_matrices=False); d=-V.T@((U.T@e)/S); n=np.abs(d).max(); fac=min(1,.1/n); ok=False
        for _ in range(9):
            g=ev(s,q+fac*d)
            if np.linalg.norm(g[0]/sc)<np.linalg.norm(e) and mind(g[4])>dmin: ok=True;break
            fac/=3
        if not ok: break
        q=q+fac*d; f=g
        if np.linalg.norm(f[0]/gsc(f))<tol: break
    return np.linalg.norm(f[0]/gsc(f)),q,f
if __name__=='__main__':
    s=[float(x) for x in sys.argv[3:8]]; rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); R=[];n=0
    while time.time()-t0<float(sys.argv[2]):
        q=[rng.uniform(-.3,1.3),rng.uniform(-.3,1.5),rng.uniform(-.3,1.5),rng.uniform(-.3,1.3)]; n+=1
        try: r=solve(s,q)
        except (np.linalg.LinAlgError,ValueError,TypeError,IndexError): continue
        if r is None: continue
        R.append(r)
        if r[0]<1e-7: print('ZERO %.1e'%r[0],'q',repr(list(map(float,r[1]))),'mind %.1e maxb %.1e maxA %.1e join %.0e cat %.0e'%(mind(r[2][4]),np.abs(r[2][3]).max(),np.abs(r[2][2]).max(),r[2][7][3][0],catres(r[2][2],r[2][3]).max()),flush=True)
    R.sort(key=lambda r:r[0]); print('starts',n,'run',len(R),'zeros',sum(r[0]<1e-7 for r in R)); 
    for r in R[:8]: print('%.1e'%r[0],r[1],'mind %.1e'%mind(r[2][4]))
