"""Sampling + Levenberg-Marquardt.  For each join point L: N random right parameter sets, the best TOP are polished with all 8 free directions (lm of search.py).
usage: search3.py SEED SECONDS OUT N TOP [planted]   (planted: control, the equations are shifted so that a random point is a solution)"""
import sys
import search as S3
from search import *
LIM.update(sep=2e-3,bmax=300.,bmin=1e-8,lo=-3,hi=4)
def lmG(Y,C,G,it=150,tol=1e-11,maxstep=.2):
    L,C,n=retract(Y[:6],C)
    if n>1e-10: return None
    Y=np.concatenate([L,Y[6:]]); o=residual(Y+0j,C+0j); lam=1e-2; hist=[]; nr=1.
    if not ok(o[2],o[3]): return None
    for q in range(it):
        r,JJ=resjac(Y,C+0j); r=r-G; S=1+np.abs(Y); nr=np.linalg.norm(r[3:])
        T=np.linalg.svd(JJ[:3,:6]*S[:6])[2][3:]; B=np.zeros((11,8)); B[:6,:3]=S[:6,None]*T.T; B[6:,3:]=np.diag(S[6:]); J1=JJ[3:]@B; H=J1.T@J1; g=J1.T@r[3:]; acc=False
        for _ in range(12):
            u=-np.linalg.solve(H+lam*np.diag(np.diag(H)+1e-9),g); u*=min(1,maxstep/np.abs(u).max()); Yn=Y+B@u
            try: L,Cn,n=retract(Yn[:6],C); Yn[:6]=L; o=residual(Yn+0j,Cn+0j)
            except Exception: lam=max(lam,1e-14)*6; continue
            nn=np.linalg.norm((o[0].real-G)[3:])
            if n<1e-10 and np.isfinite(nn) and nn<nr*(1-1e-7) and ok(o[2],o[3]): Y=Yn;C=Cn;lam*=.2;acc=True;nr=nn;break
            lam=max(lam,1e-14)*6
        hist.append(nr)
        if not acc or nr<tol: break
        if q>40 and nr>.9*hist[-20] and nr>1e-5: break
    o=residual(Y+0j,C+0j); return nr,Y,C,o
if __name__=='__main__':
    np.set_printoptions(linewidth=250,precision=5,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=tp=time.time(); N=int(sys.argv[4]); top=int(sys.argv[5]); pl=len(sys.argv)>6; R=[]; nj=ns=0; out=open(sys.argv[3],'a')
    while time.time()-t0<float(sys.argv[2]):
        try:
            L=start(rng)
            for C in Croots(L):
                r,L1,C1=gn(L,C)
                if r>1e-9: continue
                L1,C1,nr=retract(L1,C1); G=np.zeros(11)
                if nr>1e-10: continue
                Q,v=sample(L1,C1,400,int(rng.integers(1<<30)),G,8)
                if np.isfinite(v).mean()<.02: continue
                if pl: i=np.argsort(v)[3]; G=residual(np.concatenate([L1,Q[i]])+0j,C1+0j)[0].real; G[:3]=0
                nj+=1; Q,v=sample(L1,C1,N,int(rng.integers(1<<30)),G,8); z=0
                for i in np.argsort(v)[:top]:
                    s=lmG(np.concatenate([L1,Q[i]]),C1,G) if np.isfinite(v[i]) else None
                    if s is None: continue
                    R.append((s[0],s[1],s[2],s[3][2],s[3][3]))
                    if s[0]<1e-8:
                        z+=1
                        if not pl: print('ZERO %.1e'%s[0],repr(list(map(float,s[1]))),float(s[2]),'\n  c',s[3][2],'\n  |b|',s[3][3],flush=True); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
                ns+=z>0
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        if time.time()-tp>240 or time.time()-t0>float(sys.argv[2]):
            tp=time.time(); R.sort(key=lambda r:r[0]); print('t %d join points %d with zero %d polished %d best'%(tp-t0,nj,ns,len(R)),['%.1e'%r[0] for r in R[:12]],flush=True)
            for r in R[:3]: x=np.sort(np.delete(r[3],PAIR)); print('    %.1e'%r[0],r[1],r[2],'sep %.1e b %.1e %.1e'%(np.diff(x).min(),r[4].min(),r[4].max()),flush=True)
