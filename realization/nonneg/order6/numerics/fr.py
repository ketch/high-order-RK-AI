# o=3, order f,p,... : NM on LP, then refinement of the full tableau with the pattern
from cf2 import *
from full import *
from cu3 import focus
import sys
T=float(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); o=orders[int(sys.argv[3])]; end=time.time()+T
stage=[F]+list(o)+[Ll]; idx={k:3+i for i,k in enumerate(stage)}   # 0-based index: 0=stage1,1,2=S1
maskA=np.zeros((9,9),bool); maskA[:,0]=True; maskA[0,0]=False; maskA[2,1]=True
for a in stage:
    for k in stage:
        if idx[k]<idx[a] and k!=Ll and not(a==F): maskA[idx[a],idx[k]]=True
    if a in (F,Rr,S): maskA[idx[a],1]=maskA[idx[a],2]=True
maskA&=np.tril(np.ones((9,9),bool),-1); maskb=np.zeros(9,bool); maskb[[0]+[idx[k] for k in (Pp,Q_,Ll)]]=True
res=[]
while time.time()<end:
    perm=((0,1,2),(0,2,1),(1,0,2))[rng.integers(2 if o[0]==Pp else 3)]; pl=list(perm); lab=((0,1,2),(0,2,1))[rng.integers(2)]
    d=focus(perm,30000,rng)
    for i in range(min(len(d['s']),2)):
        e=d['e'][i][list(lab)]; g=e[0]*(.5+.5*rng.random()); z0=np.r_[d['s'][i],e,g,d['beta'][i][lab[2]],d['phi'][i]]
        def f(z):
            if min(z[1:6])<=0: return 9
            Q=b3(z[0]); return 9 if Q is None else lpF(o,Q[0][pl],Q[1][1:][pl],z[1:4],z[4],z[5],z[6])
        sim=np.vstack([z0]+[z0+np.eye(7)[k]*.05*(abs(z0[k])+.02) for k in range(7)])
        R=minimize(f,z0,method='Nelder-Mead',options=dict(maxfev=250,adaptive=True,initial_simplex=sim)); z=R.x; Q=b3(z[0]); x=Q[0][pl]; w=Q[1][1:][pl]
        L=lpF(o,x,w,z[1:4],z[4],z[5],z[6],full=True)
        if not isinstance(L,tuple): continue
        sol,beta,u,y,U=L; g=z[4]; A=np.zeros((9,9)); b=np.zeros(9); b[0]=Q[1][0]; n=np.r_[z[1:4],x]
        for j,k in enumerate((Pp,Q_,Ll)): b[idx[k]]=w[j]
        A[1,0]=g; A[2,1]=.95*g; A[2,0]=.05*g; zz=np.array([-g*g/2,.95*g*g-g*g/2])
        def put(i,sig,yy):
            a3=(yy+sig*g*g/2)/(zz[1]+g*g/2); a3=min(max(a3,0),sig); A[i,1]=sig-a3; A[i,2]=a3
        put(idx[F],n[0]**2/2/g,y[0])
        for (a,k),v in zip(U,sol.x):
            ww=beta[a] if a in(Rr,S) else w[a-3]
            if k==-1: put(idx[a],v/ww,y[a])
            else: A[idx[a],idx[k]]=v/ww
        for k in stage: A[idx[k],0]=max(0,n[k]-A[idx[k],1:].sum())
        r,AA,bb=refine(A,b,maskA,maskb,400); res.append((r,R.fun,perm,lab,AA,bb))
        if r<1e-9: print('FOUND',r); np.savez('found9.npz',A=AA,b=bb); end=0; break
res.sort(key=lambda t:t[0]); print(o,len(res))
for r in res[:8]: print('%.3e LP %.3f'%r[:2],r[2],r[3],'c',r[4].sum(axis=1).round(4),'b',r[5].round(4))
