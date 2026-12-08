"""Reduced linear system of branch W: 8 equations, 11 unknowns. usage: search_W2.py SEED SECONDS OUT"""
import sys,time
from leftW import *
from scipy.optimize import least_squares
rng=np.random.default_rng(int(sys.argv[1])); tmax=float(sys.argv[2]); out=open(sys.argv[3],'a')
def rp(): return np.array([rng.normal(0,2),rng.uniform(.1,1),rng.normal(0,.3),rng.uniform(-.2,1.2),rng.normal(0,.3),rng.uniform(-.2,1.2),rng.normal(0,.3)])
t0=time.time(); n=bad=0; rs=[]
while time.time()-t0<tmax:
    q=np.concatenate([[rng.uniform(.1,1),rng.uniform(-.2,1.2),rng.uniform(-.2,1.2),rng.normal(0,.3)],rp()])
    br=((int(rng.integers(2)),int(rng.integers(3))),(int(rng.integers(2)),int(rng.integers(2)),int(rng.integers(3))))
    try: resW(q,br)
    except (Bad,np.linalg.LinAlgError): bad+=1; continue
    n+=1
    def f(q):
        try: return resW(q,br)
        except (Bad,np.linalg.LinAlgError): return np.full(84,1.)
    try: s=least_squares(f,q,method='lm',max_nfev=1500,xtol=1e-15,ftol=1e-15,gtol=1e-15)
    except ValueError: bad+=1; continue
    nr=np.linalg.norm(s.fun); rs.append(nr)
    if nr<1e-8:
        i1={};i2={}; leftW(*s.x[:4],br=br[0],info=i1); half(*s.x[4:],br=br[1],info=i2); sv=np.linalg.svd(s.jac)[1]; g=sep(i1,i2)
        out.write(repr(dict(q=s.x.tolist(),br=br,res=float(nr),sep=[float(x) for x in g],nodes=[[float(x) for x in i['nodes']] for i in (i1,i2)],ka=[[float(x) for x in i['ka']] for i in (i1,i2)],sv=sv.tolist()))+'\n'); out.flush()
        print(n,'%.0e'%nr,'sep %.1e %.1e %.1e'%g,np.round(i1['nodes'],3),np.round(i1['ka'],3),'|',np.round(i2['nodes'],3),np.round(i2['ka'],3),'sv',np.array2string(sv[5:],precision=1),flush=True)
    if n%50==0: print('  starts',n,'bad',bad,'best',np.array2string(np.sort(rs)[:4],precision=1),flush=True)
print('starts',n,'bad',bad,'best',np.sort(rs)[:8])
