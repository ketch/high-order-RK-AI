"""Calibration: order 13 with 18 stages (attained, Zhang [Q]), linear problems. Halves with 1+8 stages: the first 8 moves of half.py (a subfamily:
stage 9 explicit with useful orders 5,6,7). Then U(5)=0, dim U(6)=3 and the joining condition is <W(6),U(6)>=0: 9 equations, 12 parameters.
usage: calib13.py SEED SECONDS"""
import sys,time
from half import *
from scipy.optimize import least_squares
h8=lambda p,br: half(*p,0.,br=br+(0,),stop=True)
def res(p,br): a=h8(p[:6],br[0]); b=h8(p[6:],br[1]); return ((b@b.T)@D@(a@a.T))[:6,:6].ravel()
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); n=ok=0
    rp=lambda: np.array([rng.normal(0,2),rng.uniform(.1,1),rng.normal(0,.3),rng.uniform(-.2,1.2),rng.normal(0,.3),rng.uniform(-.2,1.2)])
    while time.time()-t0<float(sys.argv[2]):
        p=np.concatenate([rp(),rp()]); br=tuple((int(rng.integers(2)),int(rng.integers(2))) for _ in range(2))
        try: res(p,br)
        except Bad: continue
        n+=1
        def f(q):
            try: return res(q,br)
            except (Bad,np.linalg.LinAlgError): return np.full(36,1.)
        s=least_squares(f,p,method='lm',max_nfev=1000,xtol=1e-15,ftol=1e-15,gtol=1e-15); r=np.linalg.norm(s.fun)
        if r<1e-9:
            ok+=1; sv=np.linalg.svd(s.jac)[1]
            if ok<=3: print('zero, residual %.0e, singular values'%r,np.array2string(sv,precision=1,max_line_width=200))
    print('starts',n,'zeros',ok)
