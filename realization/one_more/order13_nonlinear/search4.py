"""Grid sampling (grid.py) + Levenberg-Marquardt on the join manifold.  usage: search4.py SEED SECONDS OUT NOUTER POLISH THR"""
import sys
from grid import *
from search3 import *
if __name__=='__main__':
    np.set_printoptions(linewidth=250,precision=5,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=tp=time.time(); NO=int(sys.argv[4]); top=int(sys.argv[5]); thr=float(sys.argv[6]); R=[]; nj=no=npol=nz=0; out=open(sys.argv[3],'a'); buf=np.zeros((3000,5)); tmp=np.zeros((8,6)); G0=np.zeros(11); allv=[]
    LIM.update(sep=1.5e-3,bmax=400.,bmin=1e-8,lo=-4,hi=5)
    while time.time()-t0<float(sys.argv[2]):
        try:
            L=start(rng)
            for C in Croots(L):
                r,L1,C1=gn(L,C)
                if r>1e-9: continue
                L1,C1,nr=retract(L1,C1)
                if nr>1e-10: continue
                X=np.sort(np.concatenate([1-rng.uniform(-.6,1.6,90),rng.uniform(.02,C1,50) if C1>0 else 1-rng.uniform(0,1,50)])); X=X[np.abs(X)>.01]; pre=prep(L1,C1,X); 
                if np.diff(np.sort(1-np.concatenate([1-pre[7],[0,pre[0],pre[5],pre[6]]]))).min()<4e-3: continue
                GG=Rgrid(X,pre[7],pre[9],pre[10]); nj+=1; S=[]
                for _ in range(NO):
                    c6,c9=1-rng.uniform(-.6,1.6,2); k=outer(pre,c6,c9,X,GG,thr,3000,buf); no+=1; m=best(L1,C1,c6,c9,buf,k,G0,4,tmp); S+=[(tmp[i,5],tuple(tmp[i,:5])) for i in range(min(m,2))]
                S.sort(); allv+=[s[0] for s in S[:1]]
                for v,q in S[:top]:
                    s=lmG(np.concatenate([L1,q]),C1,G0); npol+=1
                    if s is None: continue
                    R.append((s[0],s[1],s[2],s[3][2],s[3][3]))
                    if s[0]<1e-7:
                        nz+=1; print('ZERO %.1e'%s[0],repr(list(map(float,s[1]))),float(s[2]),'\n  c',s[3][2],'\n  |b|',s[3][3],flush=True); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        if time.time()-tp>240 or time.time()-t0>float(sys.argv[2]):
            tp=time.time(); R.sort(key=lambda r:r[0]); R=R[:2000]; print('t %d join points %d outer %d polished %d zeros %d; best start median %.2f min %.2f; end'%(tp-t0,nj,no,npol,nz,np.median(allv),min(allv)),['%.1e'%r[0] for r in R[:12]],flush=True)
            for r in R[:3]: x=np.sort(np.delete(r[3],PAIR)); print('    %.1e'%r[0],r[1],r[2],'sep %.1e b %.1e %.1e'%(np.diff(x).min(),r[4].min(),r[4].max()),flush=True)
