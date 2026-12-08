"""Search for zeros of all equations (fast.py): 11 unknowns Y = (p,q,a,r10,r11,s11 | c6',c9',r2,r3,rs), 3 + 8 equations (rank 10).
usage: search.py SEED SECONDS OUT"""
import sys,time,warnings
from fast import *
warnings.filterwarnings('ignore')
PAIR=11                  # index of stage 5' in (7 left, 11 right): equal node with 4'
LIM=dict(sep=3e-3,bmax=60.,bmin=1e-6,lo=-1.5,hi=2.5)
def ok(x,b,k=1.):
    if not (np.isfinite(x).all() and np.isfinite(b).all()): return False
    s=np.sort(np.delete(x,PAIR)); return np.diff(s).min()>LIM['sep']*k and b.max()<LIM['bmax']/k and b.min()>LIM['bmin']*k and s[-1]<LIM['hi'] and s[0]>LIM['lo'] 
def Croots(L):
    nod,t,Z,R=leftf(*(L[[0,1,3,4,5]]+0j)); co=cub(Vf(Z,L[2]+0j)).real; r=np.roots(co[::-1]); return np.sort(r[np.abs(r.imag)<1e-9*(1+np.abs(r))].real)
def gn(L,C,it=30,tol=1e-12,maxstep=.2):
    lam=1e-3
    for _ in range(it):
        r,JJ=redjac(L,C+0j); D=1+np.abs(L); J1=JJ*D; G=J1@J1.T; acc=False
        for _ in range(8):
            d=-D*(J1.T@np.linalg.solve(G+lam*np.diag(np.diag(G)),r)); d*=min(1,maxstep/(np.abs(d)/D).max()); o=redf(L+d+0j,C+0j); rn=o[0].real
            if np.isfinite(rn).all() and np.linalg.norm(rn)<np.linalg.norm(r): L=L+d; C=o[1].real; lam*=.1; acc=True; break
            lam=max(lam,1e-12)*10
        if not acc or np.linalg.norm(rn)<tol: break
    return np.linalg.norm(redf(L+0j,C+0j)[0].real),L,C
def lm(Y,C,it=200,tol=1e-12,maxstep=.2,k=1.,info=None):
    """Levenberg-Marquardt for the 8 tree equations (rank 7) on the join manifold (tangent steps, then retraction)"""
    L,C,n=retract(Y[:6],C)
    if n>1e-10: return None
    Y=np.concatenate([L,Y[6:]]); o=residual(Y+0j,C+0j)
    if not ok(o[2],o[3],k): return None
    lam=1e-2; hist=[]; why='it'
    for q in range(it):
        r,JJ=resjac(Y,C+0j); S=1+np.abs(Y); nr=np.linalg.norm(r[3:])
        T=np.linalg.svd(JJ[:3,:6]*S[:6])[2][3:]; B=np.zeros((11,8)); B[:6,:3]=S[:6,None]*T.T; B[6:,3:]=np.diag(S[6:]); J1=JJ[3:]@B; H=J1.T@J1; g=J1.T@r[3:]; acc=False
        for _ in range(12):
            u=-np.linalg.solve(H+lam*np.diag(np.diag(H)+1e-9),g); u*=min(1,maxstep/np.abs(u).max()); Yn=Y+B@u
            try: L,Cn,n=retract(Yn[:6],C); Yn[:6]=L; o=residual(Yn+0j,Cn+0j)
            except Exception: lam=max(lam,1e-14)*6; continue
            nn=np.linalg.norm(o[0].real[3:])
            if n<1e-10 and np.isfinite(nn) and nn<nr*(1-1e-7) and ok(o[2],o[3],k): Y=Yn;C=Cn;lam*=.2;acc=True;nr=nn;break
            lam=max(lam,1e-14)*6
        hist.append(nr)
        if not acc: why='no step'; break
        if nr<tol: why='zero'; break
        if q>50 and nr>.9*hist[-25] and nr>1e-4: why='slow'; break
    if info is not None: info.append((why,q))
    o=residual(Y+0j,C+0j); return np.linalg.norm(o[0].real),Y,C,o
def start(rng):
    L=np.array([*rng.uniform(-.8,3,2),rng.uniform(.08,1.),*rng.uniform(-.3,1.3,2),rng.uniform(0,np.pi)]); L[3:5]/=L[2]; return L
if __name__=='__main__':
    np.set_printoptions(linewidth=250,precision=5,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); R=[]; n=nj=ng=0; out=open(sys.argv[3],'a'); tp=t0
    while time.time()-t0<float(sys.argv[2]):
        try:
            L=start(rng)
            for C in Croots(L):
                r,L1,C1=gn(L,C)
                if r>1e-9: continue
                nj+=1; S=[]
                for i in range(200):
                    if i==40 and not S: break
                    Y=np.concatenate([L1,rng.uniform(-.4,1.4,2),rng.uniform(.05,1.6,2),rng.uniform(-1,2,1)])
                    try: o=residual(Y+0j,C1+0j)
                    except Exception: continue
                    if ok(o[2],o[3]): S.append((np.linalg.norm(o[0].real),Y))
                ng+=bool(S); S.sort(key=lambda s:s[0])
                for _,Y in S[:5]:
                    s=lm(Y,C1)
                    if s is None: continue
                    n+=1; R.append((s[0],s[1],s[2],ok(s[3][2],s[3][3],1.1)))
                    if s[0]<1e-7: print('ZERO %.1e'%s[0],s[1],s[2],'c',s[3][2],'|b|',s[3][3],flush=True); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
        except Exception as e:
            if not isinstance(e,(np.linalg.LinAlgError,ValueError,ZeroDivisionError)): raise
            continue
        if time.time()-tp>300:
            tp=time.time(); R.sort(key=lambda r:r[0]); R=R[:3000]; print('t %d join %d good %d runs %d'%(tp-t0,nj,ng,n),[float('%.1e'%r[0]) for r in R[:n//2:max(1,len(R)//20)]],'inside',['%.1e'%r[0] for r in R if r[3]][:6],flush=True)
    R.sort(key=lambda r:r[0]); print('join',nj,'good',ng,'runs',n,[float('%.1e'%r[0]) for r in R[::max(1,len(R)//20)]])
    print('best inside the bounds:'); [print('  %.2e'%s[0],s[1],s[2]) for s in [s for s in R if s[3]][:8]]; print('best:'); [print('  %.2e'%s[0],s[1],s[2]) for s in R[:6]]
