"""Branch W: F_6 = K^Z + <t>, Z = {2,3,4,6}. Linear conditions of order 14 for two halves (half.py) with, on the left half,
th = 0 (stage 5 is an evaluation), functional of stage 7 in <delta_a, delta_x7>, functional of stage 8 in <delta_a, delta_x7, delta_x8>.
usage: search_W.py SEED SECONDS OUT"""
import sys,time
from half import *
from scipy.optimize import least_squares
def ev(y,n=6): return np.array([y**(i+1) for i in range(N)])@M*(np.arange(N)<n)
def dist(v,S):
    Q=np.linalg.qr(np.array([s/np.linalg.norm(s) for s in S]).T)[0]; v=v/np.linalg.norm(v); return v-Q@(Q.T@v)
def full(q): return np.concatenate([[0.],q])
def res(q,br):
    p=full(q); i1={}; a=half(*p[:7],br=br[0],info=i1); b=half(*p[7:],br=br[1])
    R1=(b[0]@b[0].T)@D@(a[1]@a[1].T); R2=(a[0]@a[0].T)@D@(b[1]@b[1].T)
    x=i1['nodes']; nu=i1['nu']
    d1=dist(nu[2],[ev(x[0]),ev(x[2])])[:6]; d2=dist(nu[3],[ev(x[0]),ev(x[2]),ev(x[3])])[:6]
    return np.concatenate([R1[:6,:7].ravel(),R2[:6,:7].ravel(),d1,d2])
def sep(i1,i2):
    v=[0.]+list(i1['nodes']); w=[0.]+list(i2['nodes']); g=lambda v:min(abs(v[i]-v[j]) for i in range(len(v)) for j in range(i))
    return g(v),g(w),min(abs(a-1+b) for a in v for b in w)
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1])); tmax=float(sys.argv[2]); out=open(sys.argv[3],'a')
    def rp(): return np.array([rng.normal(0,2),rng.uniform(.1,1),rng.normal(0,.3),rng.uniform(-.2,1.2),rng.normal(0,.3),rng.uniform(-.2,1.2),rng.normal(0,.3)])
    def rb(): return (int(rng.integers(2)),int(rng.integers(2)),int(rng.integers(3)))
    t0=time.time(); n=bad=0; rs=[]
    while time.time()-t0<tmax:
        q=np.concatenate([rp()[1:],rp()]); br=(rb(),rb())
        try: res(q,br)
        except (Bad,np.linalg.LinAlgError): bad+=1; continue
        n+=1
        def f(q):
            try: return res(q,br)
            except (Bad,np.linalg.LinAlgError): return np.full(96,1.)
        try: s=least_squares(f,q,method='lm',max_nfev=1500,xtol=1e-15,ftol=1e-15,gtol=1e-15)
        except ValueError: bad+=1; continue
        nr=np.linalg.norm(s.fun); rs.append(nr)
        if nr<1e-8:
            i1={};i2={}; p=full(s.x); half(*p[:7],br=br[0],info=i1); half(*p[7:],br=br[1],info=i2); sv=np.linalg.svd(s.jac)[1]; g=sep(i1,i2)
            out.write(repr(dict(p=p.tolist(),br=br,res=float(nr),sep=[float(x) for x in g],nodes=[[float(x) for x in i['nodes']] for i in (i1,i2)],ka=[[float(x) for x in i['ka']] for i in (i1,i2)],sv=sv.tolist()))+'\n'); out.flush()
            print(n,'%.0e'%nr,'sep %.1e %.1e %.1e'%g,np.round(i1['nodes'],3),np.round(i1['ka'],3),'|',np.round(i2['nodes'],3),np.round(i2['ka'],3),'sv',np.array2string(sv[6:],precision=1),flush=True)
        if n%50==0: print('  starts',n,'bad',bad,'best',np.array2string(np.sort(rs)[:4],precision=1),flush=True)
    print('starts',n,'bad',bad,'best',np.sort(rs)[:8])
