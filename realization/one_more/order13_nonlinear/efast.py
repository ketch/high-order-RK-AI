"""Fast generation of zeros of (E): random walk on the join manifold, grid sampling, polishing; then lm2 for (H), (M).  usage: efast.py SEED SECONDS OUT"""
from branch import *
from grid import outer2
bufe=np.zeros((8,5))
def Lwalk(rng,per=40):
    """join points: random walk of length `per` from each new join point"""
    for L,C in joinpoint(rng):
        yield L,C
        for _ in range(per):
            try:
                J=redjac(L,C+0j)[1]; S=1+np.abs(L); B=np.linalg.svd(J*S)[2][3:]; u=rng.normal(size=3)*rng.choice([.03,.1,.3]); Ln,Cn,n=retract(L+S*(B.T@u),C)
                if n>1e-10: continue
                pre=prep(Ln,Cn,np.array([.3,.4])); x=np.concatenate([pre[7],1-np.array([0,pre[0],pre[5],pre[6]])])
                if not (np.diff(np.sort(x)).min()>4e-3 and x.max()<3 and x.min()>-2): continue
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
            L,C=Ln,Cn; yield L,C
def ez(L,C,rng,NO=60,top=15,thr=.3):
    X=np.sort(np.concatenate([1-rng.uniform(-.8,1.8,90),rng.uniform(.02,C,40) if C>0 else 1-rng.uniform(0,1,40)])); X=X[np.abs(X)>.01]; pre=prep(L,C,X); GG=Rgrid(X,pre[7],pre[9],pre[10]); S=[]; z=[]
    for _ in range(NO):
        c6,c9=1-rng.uniform(-.8,1.8,2); k=outer2(pre,c6,c9,X,GG,thr,3,bufe); S+=[(bufe[i,3],c6,c9,bufe[i,0]/C,bufe[i,1]/C,bufe[i,2]) for i in range(k)]
    S=[(stepE(np.concatenate([L,q[1:]]),C),)+q for q in S]; S.sort()
    for q in S[:top]:
        s=lmE(np.concatenate([L,q[2:]]),C,it=50)
        if s[0]<1e-7 and not any(min(np.abs(s[1][6:]-x[6:]).max(),np.abs(s[1][[6,7,9,8]]-x[6:10]).max())<1e-4 for x in z): z.append(s[1])
    return z,len(S),(S[0][0]**.5 if S else 9)
if __name__=='__main__':
    np.set_printoptions(linewidth=230,precision=5,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=tp=time.time(); LIM.update(sep=1e-3,bmax=400.,bmin=1e-8,lo=-4,hi=5); out=open(sys.argv[3],'a'); n=ne=nz=0; HM=[]; best=[]
    for L,C in Lwalk(rng):
        if time.time()-t0>float(sys.argv[2]): break
        try: z,k,b=ez(L,C,rng)
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        n+=1
        for y in z:
            ne+=1; r0=residual(y+0j,C+0j)[0].real[9:]; HM.append(r0); LIM.update(sep=2e-4,bmax=3000.,bmin=1e-11,lo=-8,hi=8)
            try: s=lm2(y,C,it=400)
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
            finally: LIM.update(sep=1e-3,bmax=400.,bmin=1e-8,lo=-4,hi=5)
            best.append((s[0],tuple(s[1]),s[2])); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2]),[float(v) for v in r0],list(map(float,y))))+'\n'); out.flush()
            if s[0]<1e-5: nz+=1; print('ZERO %.1e'%s[0],repr(list(map(float,s[1]))),float(s[2]),'\n  c',s[3][2],'\n  |b|',s[3][3],flush=True)
        if time.time()-tp>120 or time.time()-t0>float(sys.argv[2])-1:
            tp=time.time(); H=np.array(HM) if HM else np.zeros((1,2)); best.sort(); best=best[:500]; print('t %d join points %d E-zeros %d zeros %d; signs (H,M) ++ %d +- %d -+ %d -- %d; best'%(tp-t0,n,ne,nz,((H[:,0]>0)&(H[:,1]>0)).sum(),((H[:,0]>0)&(H[:,1]<0)).sum(),((H[:,0]<0)&(H[:,1]>0)).sum(),((H[:,0]<0)&(H[:,1]<0)).sum()),['%.1e'%b[0] for b in best[:8]],flush=True)
