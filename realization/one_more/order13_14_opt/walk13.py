"""Order 13: Metropolis walks on the 3-dimensional set (join, E) = 0, from the zeros of (E) found by search13.py, with an energy that prefers nodes in [0,1],
moderate weights and left halves; from many points of the walk (H) = (M) = 0 is solved (lm2, then Newton's method).
walk13.py FOLDER SEED SECONDS OUT FILE...     (the files are read again after every walk, so search13.py can run at the same time)"""
import sys,os
args=sys.argv[:]; sys.argv=[args[0],args[1],args[2],args[3],args[4]]
from search13 import *
sys.argv=['x','1','1','/dev/null']+['0']*9
from family import newt
from ast import literal_eval
wide=dict(sep=2e-4,bmax=3000.,bmin=1e-11,lo=-6,hi=7)
def en(Y,C):
    r,_,x,b=residual(Y+0j,C+0j)
    if not np.all(np.isfinite(x)) or not ok(x,b): return np.inf,None
    o=np.maximum(0,x-1.02).sum()+np.maximum(0,-x-.02).sum(); u=4*min(o,6)+1.5*max(0,np.log10(b.sum()/3)); hm=np.hypot(*r.real[9:11])
    if u>8: return u+3+hm,(o,b.sum(),0,hm)
    s=leftsize(Y[:6]); return u+max(0,np.log10(s/20))+2*hm,(o,b.sum(),s,hm)
def prop(Y,C,rng):
    r,JJ=resjac(Y,C+0j); S=1+np.abs(Y); W=1/np.maximum(np.linalg.norm(JJ[:9]*S,axis=1),1e-3); V=np.linalg.svd(W[:,None]*JJ[:9]*S)[2][8:]; u=rng.normal(size=3)*rng.choice([.003,.01,.03,.1,.2]); Yn,Cn,n=retr(Y+S*(V.T@u),C); return Yn,Cn,n
if __name__=='__main__':
    ERR=(np.linalg.LinAlgError,ValueError,ZeroDivisionError,OverflowError); rng=np.random.default_rng(seed); t0=time.time(); LIM.update(wide); out=open(OUT,'a'); used=[]; nz=0; seen=[]; w=0
    while time.time()-t0<TMAX:
        P=[]
        for f in args[5:]:
            for l in (open(f) if os.path.exists(f) else []):
                try: s=literal_eval(l); P.append((np.array(s[2]),s[3]))
                except (SyntaxError,ValueError): pass
        if not P: time.sleep(20); continue
        cnt=[sum(1 for u in used if u==float(p[0][0])) for p in P]; i=min(range(len(P)),key=lambda i:(cnt[i],rng.uniform())); Y,C=P[i]; used.append(float(Y[0])); w+=1; acc=tr=0
        try: U=en(Y,C)
        except ERR: continue
        if not np.isfinite(U[0]): continue
        for k in range(400):
            if time.time()-t0>TMAX: break
            try: Yn,Cn,n=prop(Y,C,rng); Un=en(Yn,Cn) if n<TOL else (np.inf,None)
            except ERR: continue
            tr+=1; T=.6*.99**k+.15
            if np.isfinite(Un[0]) and rng.uniform()<np.exp(min(0,(U[0]-Un[0])/T)): Y,C,U=Yn,Cn,Un; acc+=1
            if k%25==24 and U[0]<9:
                try:
                    s=lm2(Y,C,it=150)
                    if s[0]>1e-2: continue
                    y,c,r,v,S=newt(s[1],s[2])
                    if r>1e-6 or any(np.abs((y-q)/(1+abs(q))).max()<1e-3 for q in seen): continue
                    A,b=tab13(y,c); C14=norm(A,b,13)
                    if C14[1]>1e-4: continue
                    seen.append(y); nz+=1; print('ZERO %.1e'%r,line(A,b,13),'Y',' '.join(repr(float(v)) for v in y),'C',float(c),flush=True); out.write(repr(('Z',float(r),list(map(float,y)),float(c)))+'\n'); out.flush()
                except ERR: continue
        print('t %d walk %d start %d of %d accepted %d of %d energy %.2f (out, sum|b|, left, HM) %s zeros %d'%(time.time()-t0,w,i,len(P),acc,tr,U[0],np.round(U[1],3),nz),flush=True)
