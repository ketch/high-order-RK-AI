"""From a zero of (E): straight walks in random directions on the 3-dimensional set join = E = 0, recording (H, M); reports sign changes and starts lm2 from the best points."""
from branch import *
def walk(Y,C,rng,nstep=400,h=.02):
    """returns list of (Y,C,H,M)"""
    r,JJ=resjac(Y,C+0j); S=1+np.abs(Y); d=None; out=[(Y,C,r[9],r[10])]
    for k in range(nstep):
        r,JJ=resjac(Y,C+0j); S=1+np.abs(Y); W=1/np.maximum(np.linalg.norm(JJ[:9]*S,axis=1),1e-3); V=np.linalg.svd(W[:,None]*JJ[:9]*S)[2][8:]
        if d is None: d=rng.normal(size=11)
        d=V.T@(V@(d/S*S)) ; d/=np.linalg.norm(d); good=False
        while h>1e-6:
            try: Yn,Cn,n=retr(Y+h*S*d,C); o=residual(Yn+0j,Cn+0j)
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): h*=.3; continue
            if n<TOL and np.linalg.norm((Yn-Y)/S)<2*h: good=True; break
            h*=.3
        if not good or not ok(o[2],o[3]): break
        d=(Yn-Y)/S; Y,C=Yn,Cn; h=min(h*1.6,.08); out.append((Y,C,o[0].real[9],o[0].real[10]))
    return out
def zerosE(rng,tmax):
    t0=time.time(); n=0
    for L,C in joinpoint(rng):
        if time.time()-t0>tmax: return
        try: z,b=ezeros(L,C,rng)
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        n+=1
        for y in z: yield n,y,C
if __name__=='__main__':
    np.set_printoptions(linewidth=230,precision=5,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); LIM.update(sep=2e-4,bmax=3000.,bmin=1e-11,lo=-8,hi=8); out=open(sys.argv[3],'a'); T=float(sys.argv[2]); HM=[]
    for n,y,C in zerosE(rng,T):
        P=[]; r0=residual(y+0j,C+0j)[0].real[9:]
        for _ in range(12):
            try: P+=walk(y,C,rng)
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): pass
        H=np.array([p[2] for p in P]); M=np.array([p[3] for p in P]); HM.append((r0[0],r0[1])); print('t %d join %d E-zero H,M'%(time.time()-t0,n),r0,'walk points',len(P),'H in [%.3f,%.3f] M in [%.3f,%.3f]'%(H.min(),H.max(),M.min(),M.max()),'quadrants',[int(((H>0)==a)[(M>0)==b].sum()) for a in (1,0) for b in (1,0)],flush=True)
        idx=np.argsort(np.hypot(H,M)); done=[]
        for i in idx:
            if len(done)>=5: break
            if any(np.abs(P[i][0]-x).max()<.05 for x in done): continue
            done.append(P[i][0])
            try: s=lm2(P[i][0],P[i][1],it=1000)
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
            print('    from %.1e to %.1e'%(np.hypot(H[i],M[i]),s[0]),s[3][0].real[9:],'b %.1e %.1e'%(s[3][3].min(),s[3][3].max()),flush=True)
            if s[0]<1e-5: print('ZERO',repr(list(map(float,s[1]))),float(s[2]),'\n  c',s[3][2],'\n  |b|',s[3][3],flush=True); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
