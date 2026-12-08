"""Reduced join equations: 3 equations, 6 unknowns L = (p,q,a,r10,r11,s11), branch C (root of a cubic). usage: red.py SEED SECONDS"""
import sys,time,warnings
from fun import *
warnings.filterwarnings('ignore')
def gn(L,C,it=50,tol=1e-12,maxstep=.2):
    r,x,_=red(L,C,True); C=x[0].real; lam=1e-3
    for _ in range(it):
        J=jac(lambda Y:red(Y,C),L); D=1+np.abs(L)
        for _ in range(10):
            J1=J*D; d=-D*(J1.T@solve(J1@J1.T+lam*np.diag(np.diag(J1@J1.T)),r)); n=(np.abs(d)/D).max(); d*=min(1,maxstep/n); rn,xn,_=red(L+d,C,True)
            if np.isfinite(rn).all() and np.linalg.norm(rn)<np.linalg.norm(r): L=L+d;r=rn;C=xn[0];lam*=.1;break
            lam=max(lam,1e-12)*10
        else: break
        if np.linalg.norm(r)<tol: break
    return np.linalg.norm(r),L,C
def rnd(rng): return np.array([*rng.uniform(-.6,2.5,2),rng.uniform(.1,.9),*rng.uniform(-.3,1.3,2),rng.uniform(0,np.pi)])
def start(rng):
    L=rnd(rng); L[3:5]/=L[2]; return L
if __name__=='__main__':
    np.set_printoptions(linewidth=200,precision=4,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); R=[]; n=0
    while time.time()-t0<float(sys.argv[2]):
        try:
            L=start(rng)
            for C in Croots(L): n+=1; R.append(gn(L,C))
        except np.linalg.LinAlgError: continue
    R.sort(key=lambda r:r[0]); print(n,len(R),[float('%.1e'%r[0]) for r in R[::max(1,len(R)//20)]])
    for r,L,C in R[:40]:
        if r<1e-10: e=red(L,C,True); D=e[2]; print('%.0e'%r,L,'C,k1,v1',e[1],'nodes',L[2]*D['nod'],'MJ %.1e'%np.linalg.norm(D['MJ']),'sv',np.linalg.svd(jac(lambda Y:red(Y,C),L))[1])
