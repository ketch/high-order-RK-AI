"""Newton homotopy over the reals: g(Y) = lam g(Y0) for the 7 independent tree equations, join equations exact, one of the 11 unknowns fixed.
Curve followed by arclength from lam = 1 in the direction of decreasing lam, through folds, until lam = 0 or a bound is violated.  usage: homot.py SEED SECONDS OUT"""
import sys
from search import *
from collections import Counter
def track(Y,C,fix,smax=600,ds=.02,lim=1.,both=False):
    DROP=3+int(np.argmax(np.abs(relation(Y,C)))); IDX=[0,1,2]+[k for k in range(3,11) if k!=DROP]; r,JJ=resjac(Y,C+0j); g0=r[IDX].copy(); g0[:3]=0; free=[j for j in range(11) if j!=fix]; lam=1.; old=None; traj=[lam]
    for n in range(smax):
        S=1+np.abs(Y[free]); A=np.concatenate([JJ[IDX][:,free]*S,-g0[:,None]],1); v=np.linalg.svd(A)[2][-1]
        if old is None: v=v if v[-1]<0 else -v
        elif v@old<0: v=-v
        good=False
        while ds>1e-7:
            Yn=Y.copy(); Yn[free]+=ds*S*v[:-1]; ln=lam+ds*v[-1]; Cn=C; conv=False; e0=None
            try:
                for k in range(5):
                    rn,Jn=resjac(Yn,Cn+0j); e=np.append(rn[IDX]-ln*g0,0); ne=np.linalg.norm(e)
                    if not np.isfinite(ne) or (e0 is not None and ne>.6*e0 and ne>1e-9): break
                    if ne<1e-9: conv=True; break
                    e0=ne; M=np.concatenate([np.concatenate([Jn[IDX][:,free]*S,-g0[:,None]],1),v[None]]); d=-np.linalg.solve(M,e)
                    if np.abs(d).max()>.5*ds+1e-6 and k==0 and np.abs(d).max()>.3*ds: break
                    Yn[free]+=S*d[:-1]; ln+=d[-1]; Cn=redf(Yn[:6]+0j,Cn+0j)[1].real
            except (np.linalg.LinAlgError,ZeroDivisionError,ValueError): conv=False
            if conv: good=True; break
            ds*=.4
        if not good: return 'small step',Y,C,lam,n
        o=residual(Yn+0j,Cn+0j)
        if ln<=0:
            s=newton(Yn,Cn); return ('zero' if s[0]<1e-9 else 'near'),s[1],s[2],ln,n
        if not ok(o[2],o[3],lim): return 'bound',Yn,Cn,ln,n
        if ln>30: return 'lam large',Yn,Cn,ln,n
        old=v; Y,C,lam,JJ=Yn,Cn,ln,Jn; traj.append(lam); ds=min(ds*(1.6 if k<=2 else 1),.15)
    return 'long',Y,C,lam,n
def newton(Y,C,it=30):
    for _ in range(it):
        r,JJ=resjac(Y,C+0j); S=1+np.abs(Y); d=-S*np.linalg.lstsq(JJ*S,r,rcond=1e-13)[0]; m=(np.abs(d)/S).max(); Y=Y+d*min(1,.1/m); C=redf(Y[:6]+0j,C+0j)[1].real
        if m<1e-14: break
    return np.linalg.norm(residual(Y+0j,C+0j)[0].real),Y,C
if __name__=='__main__':
    np.set_printoptions(linewidth=250,precision=5,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=tp=time.time(); cn=Counter(); ml=[]; st=0; out=open(sys.argv[3],'a')
    LIM.update(sep=2e-4,bmax=1000.,bmin=1e-9,lo=-4,hi=5)
    while time.time()-t0<float(sys.argv[2]):
        try:
            L=start(rng)
            for C in Croots(L):
                r,L1,C1=gn(L,C)
                if r>1e-9: continue
                L1,C1,nr=retract(L1,C1)
                S=[]
                for i in range(80):
                    if i==30 and not S: break
                    Y=np.concatenate([L1,rng.uniform(-.4,1.4,2),rng.uniform(.05,1.6,2),rng.uniform(-1,2,1)]); o=residual(Y+0j,C1+0j)
                    if ok(o[2],o[3],10.): S.append((np.linalg.norm(o[0].real),i,Y))
                S.sort()
                for _,_,Y in S[:4]:
                    for fix in rng.choice([0,1,2,6,7,8,9],2,replace=False):
                        t=track(Y,C1,int(fix)); cn[t[0]]+=1; st+=t[4]; ml.append(t[3])
                        if t[0] in('zero',): o=residual(t[1]+0j,t[2]+0j); print('ZERO',repr(list(map(float,t[1]))),float(t[2]),'\n   c',o[2],'|b|',o[3],flush=True); out.write(repr((list(map(float,t[1])),float(t[2])))+'\n'); out.flush()
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        if time.time()-tp>300: tp=time.time(); print('t %d'%(tp-t0),dict(cn),'steps',st,flush=True)
    print(dict(cn),'steps',st,'lam at end',np.sort(ml)[:20])
