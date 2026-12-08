"""Zeros of (E) alone (5 independent equations) in the 5 right parameters for a fixed join point L."""
from search4 import *
buf=np.zeros((3000,5)); tmpb=np.zeros((8,6)); G0=np.zeros(11)
def lmE(Y,C,it=80,tol=1e-12):
    fr=list(range(6,11)); lam=1e-3; o=residual(Y+0j,C+0j); nr=np.linalg.norm(o[0].real[3:9]); hist=[]
    for q in range(it):
        r,JJ=resjac(Y,C+0j); S=1+np.abs(Y[fr]); J1=JJ[3:9][:,fr]*S; H=J1.T@J1; g=J1.T@r[3:9]; acc=False
        for _ in range(9):
            d=-S*np.linalg.solve(H+lam*np.diag(np.diag(H)+1e-12),g); d*=min(1,.2/(np.abs(d)/S).max()); Z=Y.copy(); Z[fr]+=d; o=residual(Z+0j,C+0j); n=np.linalg.norm(o[0].real[3:9])
            if np.isfinite(n) and n<nr*(1-1e-7) and ok(o[2],o[3]): Y=Z; nr=n; lam*=.1; acc=True; break
            lam=max(lam,1e-15)*8
        hist.append(nr)
        if not acc or nr<tol or (q>20 and nr>.9*hist[-12] and nr>1e-6): break
    return nr,Y
def ezeros(L1,C1,rng,NO=200,top=40,thr=.12):
    X=np.sort(np.concatenate([1-rng.uniform(-.6,1.6,90),rng.uniform(.02,C1,50) if C1>0 else 1-rng.uniform(0,1,50)])); X=X[np.abs(X)>.01]; pre=prep(L1,C1,X)
    GG=Rgrid(X,pre[7],pre[9],pre[10]); S=[]; z=[]
    for _ in range(NO):
        c6,c9=1-rng.uniform(-.6,1.6,2); k=outer(pre,c6,c9,X,GG,thr,3000,buf); m=best(L1,C1,c6,c9,buf,k,G0,4,tmpb,9); S+=[(tmpb[i,5],tuple(tmpb[i,:5])) for i in range(min(m,3))]
    S.sort()
    for v,q in S[:top]:
        s=lmE(np.concatenate([L1,q]),C1)
        if s[0]<1e-7:
            y=s[1].copy()
            if not any(min(np.abs(y[6:]-x[6:]).max(),np.abs(y[[6,7,9,8]]-x[6:10]).max())<1e-5 for x in z): z.append(y)
    return z,S[0][0] if S else np.inf
def joinpoint(rng):
    while 1:
        try:
            L=start(rng)
            for C in Croots(L):
                r,L1,C1=gn(L,C)
                if r>1e-9: continue
                L1,C1,nr=retract(L1,C1)
                if nr>1e-10: continue
                pre=prep(L1,C1,np.array([.3,.4])); x=np.concatenate([pre[7],1-np.array([0,pre[0],pre[5],pre[6]])])
                if np.diff(np.sort(x)).min()<4e-3 or x.max()>3 or x.min()<-2: continue
                yield L1,C1
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
if __name__=='__main__':
    np.set_printoptions(linewidth=230,precision=4,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); n=tot=0; LIM.update(sep=1e-3,bmax=400.,bmin=1e-8,lo=-4,hi=5)
    for L,C in joinpoint(rng):
        if time.time()-t0>float(sys.argv[2]): break
        try: z,b=ezeros(L,C,rng)
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        n+=1; tot+=len(z)>0
        for y in z: o=residual(y+0j,C+0j); print('L',L,'zero',y[6:],'H,M',o[0].real[9:],'c',o[2],'b %.1e %.1e'%(o[3].min(),o[3].max()))
    print('join points',n,'with zeros of (E)',tot)
