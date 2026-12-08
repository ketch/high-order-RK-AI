"""All equations: 3 (join) + 7 (trees), 11 unknowns.  usage: full.py SEED SECONDS OUT"""
import sys
from red import *
def allnodes(D): return np.concatenate([D['cL'],D['y']]).real
def sep(D):
    """smallest distance of two nodes, without the pair 4',5' """
    x=np.delete(allnodes(D),7+4); return mind_(x)
def mind_(v): v=np.sort(v); return np.diff(v).min()
BMAX=300.
def mb(D): return max(np.abs(D['b1']).max(),np.abs(D['z2']).max())
def ev(Y,C):
    D=alldata(Y,C); return np.concatenate([D['r'],treesB(D)]),D
def solve_full(Y,C,it=150,tol=1e-11,dmin=4e-3,maxstep=.15):
    r,D=ev(Y,C); C=D['C']; lam=1e-2
    if sep(D)<dmin or mb(D)>BMAX: return None
    for k in range(it):
        J=jac(lambda Z:ev(Z,C)[0],Y); S=1+np.abs(Y); J1=J*S; H=J1.T@J1; g=J1.T@r; acc=False
        for _ in range(9):
            d=-S*solve(H+lam*np.diag(np.diag(H)+1e-9),g); n=(np.abs(d)/S).max(); d*=min(1,maxstep/n)
            try: rn,Dn=ev(Y+d,C)
            except np.linalg.LinAlgError: lam=max(lam,1e-13)*8; continue
            if np.isfinite(rn).all() and np.linalg.norm(rn)<np.linalg.norm(r)*(1-1e-6) and sep(Dn)>dmin and mb(Dn)<BMAX: Y=Y+d;r=rn;D=Dn;C=D['C'];lam*=.15;acc=True;break
            lam=max(lam,1e-13)*8
        if not acc or np.linalg.norm(r)<tol: break
    return np.linalg.norm(r),Y,C,D,r
if __name__=='__main__':
    np.set_printoptions(linewidth=220,precision=4,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); R=[]; n=0; out=open(sys.argv[3],'a')
    while time.time()-t0<float(sys.argv[2]):
        try:
            L=start(rng)
            for C in Croots(L):
                r,L1,C1=gn(L,C)
                if r>1e-8: continue
                for _ in range(6):
                    Y=np.concatenate([L1,rng.uniform(-.3,1.3,2),rng.uniform(.1,1.4,2),rng.uniform(-.5,1.5,1)]); s=solve_full(Y,C1)
                    if s is None: continue
                    n+=1; R.append(s)
                    if s[0]<1e-9 : print('ZERO %.1e'%s[0],'sep %.1e maxb %.1e'%(sep(s[3]),max(np.abs(s[3]['b1']).max(),np.abs(s[3]['z2']).max())),s[1],s[2],flush=True); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
        except (np.linalg.LinAlgError,ValueError): continue
    R.sort(key=lambda r:r[0]); print(n,[float('%.1e'%r[0]) for r in R[::max(1,len(R)//20)]])
    for s in R[:8]: print('%.1e'%s[0],'sep %.1e maxb %.1e'%(sep(s[3]),np.abs(s[3]['z2']).max()),s[1],'\n   ',s[4])
