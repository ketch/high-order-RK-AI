"""All equations: 3 (join) + 8 (trees, rank 7), 11 unknowns, with bounds.  usage: full2.py SEED SECONDS OUT"""
import sys
from red import *
PAIR=7+4
def mind_(v): v=np.sort(v); return np.diff(v).min()
def ok(D,k=1.):
    x=np.concatenate([D['cL'],D['y']]).real; b=np.abs(np.concatenate([D['b1'],D['z2']])); 
    return np.isfinite(x).all() and mind_(np.delete(x,PAIR))>5e-3*k and abs(D['C'])>5e-3 and b.max()<40/k and b.min()>1e-5*k and x.max()<2.5/k and x.min()>-1.5/k
def ev(Y,C): D=alldata(Y,C); return np.concatenate([D['r'],treesC(D)]),D
def solve_full(Y,C,it=120,tol=1e-11,maxstep=.15,k=1.):
    r,D=ev(Y,C); C=D['C']; lam=1e-2
    if not ok(D,k): return None
    hist=[]
    for q in range(it):
        J=jac(lambda Z:ev(Z,C)[0],Y); S=1+np.abs(Y); J1=J*S; H=J1.T@J1; g=J1.T@r; acc=False
        for _ in range(9):
            d=-S*solve(H+lam*np.diag(np.diag(H)+1e-9),g); n=(np.abs(d)/S).max(); d*=min(1,maxstep/n)
            try: rn,Dn=ev(Y+d,C)
            except np.linalg.LinAlgError: lam=max(lam,1e-14)*8; continue
            if np.isfinite(rn).all() and np.linalg.norm(rn)<np.linalg.norm(r)*(1-1e-6) and ok(Dn,k): Y=Y+d;r=rn;D=Dn;C=D['C'];lam*=.15;acc=True;break
            lam=max(lam,1e-14)*8
        nr=np.linalg.norm(r); hist.append(nr)
        if not acc or nr<tol: break
        if q>30 and nr>.8*hist[-25] and nr>1e-3: break
    return np.linalg.norm(r),Y,C,D,r
if __name__=='__main__':
    np.set_printoptions(linewidth=220,precision=4,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); R=[]; n=0; nj=0; out=open(sys.argv[3],'a')
    while time.time()-t0<float(sys.argv[2]):
        try:
            L=start(rng)
            for C in Croots(L):
                r,L1,C1=gn(L,C,it=25)
                if r>1e-8: continue
                nj+=1; S=[]
                for _ in range(150):
                    Y=np.concatenate([L1,rng.uniform(-.3,1.3,2),rng.uniform(.1,1.4,2),rng.uniform(-.5,1.5,1)])
                    try: e,D=ev(Y,C1)
                    except np.linalg.LinAlgError: continue
                    if np.isfinite(e).all() and ok(D): S.append((np.linalg.norm(e),Y))
                S.sort(key=lambda s:s[0])
                for _,Y in S[:4]:
                    s=solve_full(Y,C1)
                    if s is None: continue
                    n+=1; R.append((s[0],s[1],s[2],ok(s[3],1.05)))
                    if s[0]<1e-8: D=s[3]; print('ZERO %.1e'%s[0],s[1],s[2],'b',D['b1'],D['z2'],'c',D['cL'],D['y'],flush=True); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
        except (np.linalg.LinAlgError,ValueError): continue
    R.sort(key=lambda r:r[0]); print('join',nj,'runs',n,[float('%.1e'%r[0]) for r in R[::max(1,len(R)//20)]])
    print('best inside the bounds:'); [print('  %.2e'%s[0],s[1],s[2]) for s in [s for s in R if s[3]][:8]]; print('best:'); [print('  %.2e'%s[0],s[1],s[2]) for s in R[:4]]
