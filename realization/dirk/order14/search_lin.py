import sys,time
from half import *
from scipy.optimize import least_squares
rng=np.random.default_rng(int(sys.argv[1])); tmax=float(sys.argv[2])
def rp(): return np.array([rng.normal(0,2),rng.uniform(.1,1),rng.normal(0,.3),rng.uniform(-.2,1.2),rng.normal(0,.3),rng.uniform(-.2,1.2),rng.normal(0,.3)])
def rb(): return (int(rng.integers(2)),int(rng.integers(2)),int(rng.integers(3)))
t0=time.time(); n=0; bad=0; res=[]; out=open(sys.argv[3],'a')
while time.time()-t0<tmax:
    p=np.concatenate([rp(),rp()]); br=(rb(),rb())
    try: r0=residual(p,br)
    except Bad: bad+=1; continue
    n+=1
    def f(q):
        try: return residual(q,br)
        except (Bad,np.linalg.LinAlgError): return np.full(84,1.)
    s=least_squares(f,p,method='lm',max_nfev=1500,xtol=1e-15,ftol=1e-15,gtol=1e-15)
    nr=np.linalg.norm(s.fun); res.append(nr)
    if nr<1e-9:
        i1={};i2={}; half(*s.x[:7],br=br[0],info=i1); half(*s.x[7:],br=br[1],info=i2)
        sv=np.linalg.svd(s.jac)[1]
        out.write(repr(dict(p=s.x.tolist(),br=br,res=float(nr),nodes=[[float(x) for x in i['nodes']] for i in (i1,i2)],ka=[[float(x) for x in i['ka']] for i in (i1,i2)],sv=sv.tolist()))+'\n'); out.flush()
        print(n,'%.1e'%nr,'th,xi',s.x[[0,1,7,8]].round(3),'nodes',np.round(i1['nodes'],3),np.round(i2['nodes'],3),'ka',np.round(i1['ka'],3),np.round(i2['ka'],3),'sv',np.array2string(sv,precision=1),flush=True)
print('starts',n,'bad',bad,'best',np.sort(res)[:8])
