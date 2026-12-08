"""Order 13: staged search (join points, then (E), then (H), (M)) of ../order13_nonlinear, with join points sampled by a Metropolis walk that prefers
nodes in [0,1] and left halves with small entries.   search13.py FOLDER SEED SECONDS OUT [WALK_ONLY]        FOLDER: copy of ../order13_nonlinear"""
import sys,os
F=os.path.abspath(sys.argv[1]); seed=int(sys.argv[2]); TMAX=float(sys.argv[3]); OUT=os.path.abspath(sys.argv[4]); WO=len(sys.argv)>5; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,F); sys.argv=['x','1','1','/dev/null']
from norm import norm,line,ld
from efast import *
import hp13
from hp13 import mp,mpf
def leftsize(L):
    mp.dps=20; H=hp13.left([mpf(float(v)) for v in L]+[mpf(0)]*5)[0]; return float(max(abs(v) for v in H.A.ravel()))
def jnodes(L,C):
    pre=prep(L,C,np.array([.3,.4])); return np.concatenate([pre[7],1-np.array([0,pre[0],pre[5],pre[6]])])
def energy(L,C):
    """4 x (distance of the nodes from [0,1], summed) + log10 of the largest left entry above 10; inf if nodes nearly coincide"""
    x=jnodes(L,C)
    if not np.all(np.isfinite(x)) or np.diff(np.sort(x)).min()<3e-3: return np.inf,0,x
    o=np.maximum(0,x-1.02).sum()+np.maximum(0,-x-.02).sum()
    if o>4: return 4*o+3,0,x
    s=leftsize(L); return 4*o+max(0,np.log10(s/10)),s,x
def step13(L,C,U,rng,T):
    """one proposal; returns the new point (or the old one)"""
    try:
        J=redjac(L,C+0j)[1]; S=1+np.abs(L); B=np.linalg.svd(J*S)[2][3:]; u=rng.normal(size=3)*rng.choice([.01,.03,.1,.3]); Ln,Cn,n=retract(L+S*(B.T@u),C)
        if n>1e-10: return L,C,U,False
        Un=energy(Ln,Cn)
    except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): return L,C,U,False
    if np.isfinite(Un[0]) and rng.uniform()<np.exp(min(0,(U[0]-Un[0])/T)): return Ln,Cn,Un,True
    return L,C,U,False
def tab13(Y,C,c2r=1/3):
    mp.dps=32; A,b,c=hp13.tableau(hp13.evaluate([mpf(float(v)) for v in Y],mpf(float(C)),mpf(float(c2r)))); f=lambda v: ld(mp.nstr(v,25)); return np.array([[f(v) for v in r] for r in A]),np.array([f(v) for v in b])
if __name__=='__main__':
    np.set_printoptions(linewidth=230,precision=4,suppress=True); rng=np.random.default_rng(seed); t0=tp=time.time(); wide=dict(sep=2e-4,bmax=3000.,bmin=1e-11,lo=-4,hi=5); narrow=dict(sep=1e-3,bmax=400.,bmin=1e-8,lo=-1.,hi=2.); LIM.update(narrow); n=ne=nz=nch=0; out=open(OUT,'a')
    for L,C in joinpoint(rng):
        if time.time()-t0>TMAX: break
        try: U=energy(L,C)
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        if not np.isfinite(U[0]): continue
        for k in range(250): L,C,U,_=step13(L,C,U,rng,.5*.98**k+.02)
        nch+=1; print('chain %d: energy %.2f left %.3g'%(nch,U[0],U[1]),'nodes',U[2],'C %.4f L'%C,' '.join('%.10g'%v for v in L),flush=True)
        if WO or U[0]>2.5: continue
        bad=0; kz=0
        for k in range(60):
            if time.time()-t0>TMAX: break
            for _ in range(6): L,C,U,_a=step13(L,C,U,rng,.3)
            try: z,m,b=ez(L,C,rng)
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
            n+=1
            for y in z:
                ne+=1; LIM.update(wide)
                try:
                    s=lm2(y,C,it=400)
                    if s[0]>1e-5: out.write(repr(('E',float(s[0]),list(map(float,y)),float(C)))+'\n'); out.flush(); continue
                    A,b=tab13(s[1],s[2]); nz+=1; print('ZERO %.1e'%s[0],line(A,b,13),'Y',' '.join(repr(float(v)) for v in s[1]),'C',float(s[2]),flush=True); out.write(repr(('Z',float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
                except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
                finally: LIM.update(narrow)
        print('t %d chains %d join points %d E-zeros %d zeros %d'%(time.time()-t0,nch,n,ne,nz),flush=True)
