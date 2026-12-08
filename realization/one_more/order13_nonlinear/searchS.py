"""usage: searchS.py SEED SECONDS OUT N TOP"""
import sys,time
from special import *
from ezeros import joinpoint
import search as S
def oks(x,b,sep=1.5e-3,bm=400.,bn=1e-7):
    x=np.delete(x,[8,11]); b=np.delete(b,8); return np.isfinite(x).all() and np.isfinite(b).all() and np.diff(np.sort(x)).min()>sep and b.max()<bm and b.min()>bn and x.max()<5 and x.min()<5
def lms(y,C,it=200,tol=1e-11):
    """Levenberg-Marquardt on the join manifold: 6 free directions, 7 equations of rank 6"""
    lam=1e-2; hist=[]; o=residual_s(full11(y+0j),C+0j)
    if not oks(o[2],o[3]): return None
    for q in range(it):
        r,JJ=rs_jac(y,C+0j); S1=1+np.abs(y); nr=np.linalg.norm(r[3:]); T=np.linalg.svd(JJ[:3,:6]*S1[:6])[2][3:]; B=np.zeros((9,6)); B[:6,:3]=S1[:6,None]*T.T; B[6:,3:]=np.diag(S1[6:]); J1=JJ[3:]@B; H=J1.T@J1; g=J1.T@r[3:]; acc=False
        for _ in range(12):
            u=-np.linalg.solve(H+lam*np.diag(np.diag(H)+1e-10),g); u*=min(1,.2/np.abs(u).max()); yn=y+B@u
            try: L,Cn,n=retract(yn[:6],C); yn[:6]=L; o=residual_s(full11(yn+0j),Cn+0j)
            except Exception: lam=max(lam,1e-14)*6; continue
            nn=np.linalg.norm(o[0].real[3:10])
            if n<1e-10 and np.isfinite(nn) and nn<nr*(1-1e-7) and oks(o[2],o[3]): y=yn;C=Cn;lam*=.2;acc=True;nr=nn;break
            lam=max(lam,1e-14)*6
        hist.append(nr)
        if not acc or nr<tol: break
        if q>50 and nr>.9*hist[-25] and nr>1e-6: break
    return nr,y,C,residual_s(full11(y+0j),C+0j)
if __name__=='__main__':
    np.set_printoptions(linewidth=250,precision=5,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=tp=time.time(); N=int(sys.argv[4]); top=int(sys.argv[5]); R=[]; nj=nz=0; out=open(sys.argv[3],'a')
    for L,C in joinpoint(rng):
        if time.time()-t0>float(sys.argv[2]): break
        try:
            nj+=1; b,ng=sample_s(L,C,N,int(rng.integers(1<<30)),top)
            for q in b:
                if not np.isfinite(q[3]): break
                s=lms(np.concatenate([L,q[:3]]),C)
                if s is None: continue
                R.append((s[0],s[1],s[2],s[3][2],s[3][3]))
                if s[0]<1e-7: nz+=1; print('ZERO %.1e'%s[0],repr(list(map(float,s[1]))),float(s[2]),'\n  c',s[3][2],'\n  |b|',s[3][3],flush=True); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        if time.time()-tp>240: tp=time.time(); R.sort(key=lambda r:r[0]); R=R[:1000]; print('t %d join points %d zeros %d'%(tp-t0,nj,nz),['%.1e'%r[0] for r in R[:12]],flush=True)
    R.sort(key=lambda r:r[0]); print('join points',nj,'polished',len(R),'zeros',nz,['%.1e'%r[0] for r in R[:12]])
    for r in R[:4]: print('  %.1e'%r[0],r[1],r[2],'\n     c',r[3],'\n     b',r[4])
