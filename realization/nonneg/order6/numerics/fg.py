# o>3: NM on LP then bounded least squares on the full tableau (pattern only, all 37 conditions)
from cg2 import *
from cu3 import focus
from full import *
T=float(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); end=time.time()+T
ORD=[(O,Rr,Pp,Q_,S),(O,Rr,Pp,S,Q_),(O,Rr,S,Pp,Q_),(Pp,O,Rr,Q_,S),(Pp,O,Rr,S,Q_)]   # patterns IIa, IIb, IIc, IIIa, IIIb
def build(o,perm,z):
    pl=list(perm); Q=b3(z[0]); x=Q[0][pl]; w=Q[1][1:][pl]; L=lpG(o,x,w,z[1:4],z[4],z[5],z[6],z[7],full=True)
    if not isinstance(L,tuple): return None
    sol,beta,u,y,U=L; g,rho=z[4],z[7]; stage=[F]+list(o)+[Ll]; idx={k:2+i for i,k in enumerate(stage)}; A=np.zeros((9,9)); b=np.zeros(9); b[0]=Q[1][0]; n=dict(zip((F,Rr,S,Pp,Q_,Ll,O),np.r_[z[1:4],x,g]))
    for j,k in enumerate((Pp,Q_,Ll)): b[idx[k]]=w[j]
    cidx=lambda k: 1 if k==-2 else (idx[O] if k==-1 else idx[k]); A[idx[F],1]=n[F]**2/2/g; go=0
    for (a,k),v in zip(U,sol.x):
        if a==O: continue
        ww=beta[a] if a in(Rr,S) else w[a-3]; A[idx[a],cidx(k)]=v/ww
    be=b@A; go=sum(be[i]*A[i,idx[O]] for i in range(9))
    for (a,k),v in zip(U,sol.x):
        if a==O: A[idx[O],cidx(k)]=v/max(go,1e-9)
    A[1,0]=g
    for k in stage: A[idx[k],0]=max(0,n[k]-A[idx[k],1:].sum())
    M=np.zeros((9,9),bool); M[1:,0]=True
    for a in stage:
        for k in [-2]+stage:
            c=1 if k==-2 else idx[k]; kS=k in(-2,O)
            if c<idx[a] and k!=Ll and not(kS and a in(Pp,Q_,Ll)): M[idx[a],c]=True
    mb=np.zeros(9,bool); mb[[0]+[idx[k] for k in(Pp,Q_,Ll)]]=True; return A,b,M,mb
if __name__=='__main__':
    res=[]; done=False
    while time.time()<end and not done:
        perm=((0,1,2),(0,2,1),(1,0,2))[rng.integers(3)]; d=focus(perm,40000,rng); pl=list(perm)
        for i in range(min(len(d['s']),3)):
            if time.time()>end: break
            o=ORD[rng.integers(len(ORD))]
            if o[0]==Pp and perm[0]!=0: continue
            e=d['e'][i]; g=e[0]*(1+.8*rng.random()); z0=np.r_[d['s'][i],e,g,d['beta'][i][2],d['phi'][i],g*g*.4*rng.random()]
            def f(z):
                if min(z[1:6])<=0 or z[7]<=0: return 9
                Q=b3(z[0]); return 9 if Q is None else lpG(o,Q[0][pl],Q[1][1:][pl],z[1:4],z[4],z[5],z[6],z[7])
            sim=np.vstack([z0]+[z0+np.eye(8)[k]*.06*(abs(z0[k])+.02) for k in range(8)])
            R=minimize(f,z0,method='Nelder-Mead',options=dict(maxfev=500,adaptive=True,initial_simplex=sim))
            if R.fun>.2: continue
            q=build(o,perm,R.x)
            if q is None: continue
            r,AA,bb=refine(*q,nfev=1500); res.append((r,R.fun,o,perm,AA,bb))
            if r<1e-9: print('FOUND',r,o,perm,flush=True); np.savez('found9_%s.npz'%sys.argv[2],A=AA,b=bb); done=True; break
    res.sort(key=lambda t:t[0]); print(len(res))
    best={}
    for r in res: best.setdefault(r[2],[]).append(r[0])
    for o in ORD: print(o,len(best.get(o,[])),['%.2e'%t for t in best.get(o,[])[:4]])
    for r in res[:4]: print('%.3e LP %.4f'%r[:2],r[2],r[3],'c',r[4].sum(axis=1).round(4),'b',r[5].round(4),flush=True)
