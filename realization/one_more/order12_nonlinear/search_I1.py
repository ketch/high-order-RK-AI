"""K-II x hat-A-I, alternative 1 (c11 != c12, then c11 is free): two equations in (p,q) on each branch. usage: SEED SECONDS"""
import sys,time
from chain import *
np.set_printoptions(linewidth=180,precision=10)
def ratios(a,Pi):
    f=hat(a,Pi); h=f[2:]/np.array([6,12,20,30.]); return h[1:]/h[:-1]
def R(a,Pi):
    r=ratios(a,Pi); return np.array([r[0]-r[1],r[1]-r[2]])
def track(p,q,ref):
    o=chain(p,q)
    if not o: return None
    d=[abs(x[0]-ref[0])/(1+abs(ref[0]))+abs(x[1]-ref[1])+abs(x[2]-ref[2])/(1+abs(ref[2])) for x in o]; i=int(np.argmin(d)); return o[i] if d[i]<.5 else None
def newton(p,q,o,it=40):
    z=np.array([p,q]); r=R(o[1],o[3]); lam=1e-2
    for _ in range(it):
        J=np.zeros((2,2)); h=1e-6
        for j in range(2):
            y=z.copy(); y[j]+=h; ob=track(*y,o)
            if ob is None: return None
            J[:,j]=(R(ob[1],ob[3])-r)/h
        for t in range(8):
            d=np.linalg.solve(J.T@J+lam*np.diag(np.diag(J.T@J)+1e-12),-J.T@r); n=np.linalg.norm(d)
            if n>.2: d*=.2/n
            on=track(*(z+d),o)
            if on is not None and np.linalg.norm(R(on[1],on[3]))<np.linalg.norm(r):
                z=z+d;o=on;r=R(o[1],o[3]);lam*=.1;break
            lam=max(lam,1e-12)*10
        else: return z,o,r
        if np.linalg.norm(r)<1e-9: return z,o,r
    return z,o,r
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); ns=0; found=[]; best=[]
    while time.time()-t0<float(sys.argv[2]):
        p,q=rng.uniform(-1,3,2)
        try: L=chain(p,q)
        except np.linalg.LinAlgError: continue
        for o in L:
            ns+=1
            try: s=newton(p,q,o)
            except np.linalg.LinAlgError: continue
            if s is None: continue
            z,o2,r=s; best.append(np.linalg.norm(r))
            if np.linalg.norm(r)<1e-8:
                key=np.array([*z,o2[0],o2[1],o2[2]])
                if not any(np.linalg.norm(key-f)<1e-4 for f in found):
                    found.append(key); print('p,q,c9/a,a,c10/a',key,'c_hat',ratios(o2[1],o2[3])[0],'nodes',key[[0,1,2,4]]*o2[1],'sv %.1e %.1e'%o2[4:],flush=True)
    print('starts',ns,'conv',sum(b<1e-8 for b in best),'distinct',len(found))
