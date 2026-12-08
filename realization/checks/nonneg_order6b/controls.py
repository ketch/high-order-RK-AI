"""Controls.  usage: python3 controls.py signed | ten | planted | relaxed"""
import sys,os,subprocess,itertools,numpy as np
from functools import lru_cache
from scipy.optimize import least_squares,linprog,minimize
import model as M, own_search as O
rng=np.random.default_rng(11)
def solve(A,h,neq,hard=True):
    """smallest t with: equations exact, inequality, variables (scaled by the largest entry of their column) >= -t;  returns t, variables"""
    n=A.shape[0]; s=abs(A).max(1); B=A/s[:,None]; r=abs(B).max(0); r[r==0]=1; B=B/r; k=h/r; q=A.shape[1]
    R=linprog(np.r_[np.zeros(n),1],A_eq=np.c_[B[:,neq].T,np.zeros(len(neq))],b_eq=k[neq],A_ub=np.r_[np.c_[B[:,q-1:].T,np.zeros((1,1))],np.c_[-np.eye(n),-np.ones(n)]],b_ub=np.r_[k[q-1:],np.zeros(n)],bounds=[(None,None)]*n+[(-1,None)],method='highs')
    return (R.fun,R.x[:n]/s) if R.status==0 else (np.inf,None)
# ---- order conditions from rooted trees
@lru_cache(None)
def trees(n):
    if n==1: return [()]
    out=set()
    def rec(m,mx,acc):
        if m==0: out.add(tuple(sorted(acc))); return
        for k in range(min(m,mx),0,-1):
            for t in trees(k): rec(m-k,k,acc+(t,))
    rec(n-1,n-1,()); return sorted(out)
def size(t): return 1+sum(map(size,t))
def gam(t): return size(t)*np.prod([gam(s) for s in t]) if t else 1
TR=[t for n in range(1,7) for t in trees(n)]; assert len(TR)==37
def phi(t,A): 
    v=np.ones(len(A))
    for s in t: v=v*(A@phi(s,A))
    return v
def residual(A,b): return np.array([gam(t)*(b@phi(t,A))-1 for t in TR])
def model_of(A,b,names,U0,order,ref=.5):
    """columns, right-hand side and the variables computed from a method. names: stage names for indices 1..; '2','o' -> S"""
    c=A.sum(1); be=b@A; ix={n:i+1 for i,n in enumerate(names)}; W=[n for n in order if n!='S']; u=A@c**2-c**3/3; v=A@c**3-c**4/4; f=np.array
    cd={n:f(c[ix[n]]) for n in W}; cd['S']=f(c[ix['2']]); d=lambda a:{n:f(a[ix[n]]) for n in U0}
    C,h,nm=M.build(order,U0,cd,d(b),d(u),d(v),ref); x=[]
    for i,k in nm: w=b if i in U0 else be; a=A[ix[i],ix['2']]+A[ix[i],ix['o']] if k=='S' else A[ix[i],ix[k]]; x.append(w[ix[i]]*a*cd[k])
    return C,h,nm,np.array(x),c,be
PAT={'a':['2','f','p','o','mu','x2','nu','x3'],'b':['2','f','p','o','mu','nu','x2','x3']}
def signed():
    for case in('a','b2','b3'):
        names=list(PAT['a' if case=='a' else 'b']); 
        if case=='b3': names[-2:]=['x3','x2']
        U0=['p','x2','x3']; pos=[]; other=0
        for i,n in enumerate(names):
            for j in range(i+1):
                if j and n in U0 and names[j-1] in('2','o'): continue
                pos.append((i+1,j))
        pb=[0]+[names.index(n)+1 for n in U0]; Wi=[i+1 for i,n in enumerate(names) if n not in('2','o')]; good=0; tries=0
        def unpack(z): A=np.zeros((9,9)); A[tuple(np.array(pos).T)]=z[:len(pos)]; b=np.zeros(9); b[pb]=z[len(pos):]; return A,b
        P=np.array(pos).T; nz=len(pos)+4
        def G(Z):            # rows of Z: several points, complex allowed (complex-step derivatives)
            A=np.zeros((len(Z),9,9),Z.dtype); b=np.zeros((len(Z),9),Z.dtype); A[:,P[0],P[1]]=Z[:,:len(pos)]; b[:,pb]=Z[:,len(pos):]; c=A.sum(2); mem={}
            def ph(t):
                if t not in mem:
                    v=np.ones_like(b)
                    for q in t: v=v*np.einsum('mij,mj->mi',A,ph(q))
                    mem[t]=v
                return mem[t]
            return np.c_[np.stack([gam(t)*(b*ph(t)).sum(1)-1 for t in TR],1),(np.einsum('mij,mj->mi',A,c)-c*c/2)[:,Wi]]
        F=lambda z:G(z[None])[0]; DF=lambda z:G(z[None]+1e-30j*np.eye(nz)).imag.T/1e-30
        while good<4 and tries<3000:
            tries+=1; z=rng.uniform(-.3,.7,len(pos)+4); R=least_squares(F,z,DF,method='lm',max_nfev=400,xtol=1e-15,ftol=1e-15,gtol=1e-15)
            if abs(R.fun).max()>1e-12 or abs(R.x).max()>30: continue
            A,b=unpack(R.x); c=A.sum(1); X=[c[names.index(n)+1] for n in U0]
            if min(abs(b[pb[1:]]))<1e-4 or min(abs(np.subtract.outer(X,X))[np.triu_indices(3,1)])<1e-3: continue
            if abs(c[1]-c[names.index('o')+1])>1e-8: other+=1; continue      # c_2 = c_o follows from the signs (Theorem 3 of the notes), not from the order conditions alone
            C,h,nm,x,c,be=model_of(A,b,names,U0,M.ORD[case].split()); res=x@C-h; i={n:k+1 for k,n in enumerate(names)}
            # nodes and weights as functions of the nodes: the model used for the certificates
            C3,h3,_=M.three(case,*(np.array(c[i[n]]) for n in('p','x2','x3','mu','nu','2'))); r3=x@C3-h3
            y=A@(A@c-c*c/2); ine=be[i['nu']]*y[i['nu']]*(c[i['nu']]-c[i['mu']])+(c[i['mu']]-c[i['f']])*be[i['f']]*abs(y[i['f']])*np.sign(-y[i['f']])
            good+=1; print(case,'order conditions %.0e'%abs(R.fun).max(),'p-3eps/2 %.0e'%(c[i['p']]-1.5*c[i['f']]),'c_2-c_o %.0e'%(c[i['2']]-c[i['o']]),'12 equations: general %.0e, certificate model %.0e'%(abs(res[:-1]).max(),abs(r3[:-1]).max()),'largest variable %.2g, smallest %.2g'%(abs(x).max(),x.min()),'y relation %.0e'%abs(ine),flush=True)
        print(case,good,'methods from',tries,'starts;',other,'further methods with c_2 != c_o not used')
def ten():
    A=np.zeros((10,10)); b=np.zeros(10)
    for l in open('../../nonneg/construct/methods/s10_p6_certified.txt'):
        t=l.split()
        if t and t[0]=='a': A[int(t[1])-1,int(t[2])-1]=float(t[3])
        if t and t[0]=='b': b[int(t[1])-1]=float(t[2])
    names=['2','f','p','o','mu','q','nu','r','l']; U0=['p','q','r','l']; order=['f','p','S','mu','q','nu','r','l']
    print('order conditions %.1e, smallest coefficient %.1e'%(abs(residual(A,b)).max(),min(A.min(),b.min())))
    C,h,nm,x,c,be=model_of(A,b,names,U0,order); res=x@C-h; nq=list(range(len(h)-1)); print('equations %.1e, inequality (<= 0) %.1e, smallest variable %.1e, p-3eps/2 %.1e'%(abs(res[:-1]).max(),res[-1],x.min(),c[3]-1.5*c[2]))
    print('smallest t of the linear program at the method: %.4f'%solve(C,h,nq)[0])
    # parameters: mu, nu, g and the node q; b from the order conditions (b c^k = 1/(k+1), k=1..4 with b_1 free); u, v on U_0 kept as b u, b v of the method corrected to keep b C^j u = 0 (j <= 2), b C^j v = 0 (j <= 1)
    i={n:k+1 for k,n in enumerate(names)}; u0=A@c**2-c**3/3; v0=A@c**3-c**4/4; base=np.array([c[i['mu']],c[i['nu']],c[i['2']],c[i['q']]]); X0=np.array([c[i[n]] for n in U0])
    def mat(P):
        P=np.atleast_2d(P); out=[]
        for mu,nu,g,q in P:
            X=np.array([X0[0],q,X0[2],X0[3]]); V=np.vander(X,4,increasing=True).T; bb=np.linalg.solve(V*X,1/np.arange(2,6)); lam=u0[i['p']]*b[i['p']]*np.prod(X0[0]-X0[1:]); pi=np.array([np.prod([X[k]-X[j] for j in range(4) if j!=k]) for k in range(4)]); bu=lam/pi
            bv0=np.array([b[i[n]]*v0[i[n]] for n in U0]); K=np.vander(X,2,increasing=True); bv=bv0-K@np.linalg.solve(K.T@K,K.T@bv0); D=lambda a:{n:np.array(a[k]) for k,n in enumerate(U0)}
            C,h,_=M.build(order,U0,dict(D(X),f=np.array(c[i['f']]),mu=np.array(mu),nu=np.array(nu),S=np.array(g)),D(bb),D(bu/bb),D(bv/bb),.5); out.append((C,h))
        return np.stack([o[0] for o in out]),np.stack([o[1] for o in out])
    C1,h1=mat(base); print('slice through the method: distance of the model %.1e'%max(abs(C1[0]-C).max(),abs(h1[0]-h).max()))
    bad=[]; n=0; wid=base*.25; ex=0; inf=0
    for s in (1,.3,.1,.03,.01,.003,.001):
        for _ in range(30):
            o=rng.uniform(-1,1,4)*.95; tau,L=O.dual(*mat(base+wid*s*(O.PT/O.INFL-o))); n+=1
            if tau>1e-9: C2,h2=mat(base); bad.append((s,min((C2[0]@L/abs(C2[0]).max(1)).min(),-h2[0]@L)))
    print('boxes that contain the method:',n,'; vector for the 17 test points found in',len(bad),'(size of the box, smallest form at the method, must be < 0):',[(s,'%.1e'%z) for s,z in bad])
    feas=0; wrong=0
    for _ in range(300):
        p=base*(1+rng.uniform(-1,1,4)*rng.choice([.003,.02,.1])); C,h=mat(p); t=solve(C[0],h[0],nq)[0]; tau=O.dual(C,h)[0]; feas+=t<=0; inf+=t>0; ex+=(t>1e-7 and tau>0); wrong+=(t<=0 and tau>1e-9)
    print('300 points near the method: with a solution',feas,'(of these excluded:',wrong,'), without',inf,'(excluded:',ex,')')
def find_leaf(case,q,f):
    for l in open(f):
        a=np.array(l.split()[:8],float)
        if np.all(a[:4]<=q) and np.all(q<=a[4:]): return l
def planted():
    n=0; kept=0; lost=0; excl=0; rel=[]; sr=pl=0
    for case in('a','b2','b3'):
        for _ in range(25):
            q=O.LO+rng.random(4)*(O.HI-O.LO)
            if case!='a': q[1:3]=np.sort(q[1:3])[::-1]
            A,h=M.matrix(case,q); r=np.abs(A).max(0); r[:6]=abs(h[:6]); r[6]=1/30
            nv=A.shape[0]; R=linprog(np.r_[np.zeros(nv),1],A_ub=np.r_[np.c_[(A[:,:12]/r[:12]).T,-np.ones(12)],np.c_[-(A[:,:12]/r[:12]).T,-np.ones(12)],np.c_[A[:,12:].T,0]],b_ub=np.r_[h[:12]/r[:12],-h[:12]/r[:12],h[12]],bounds=[(0,None)]*(nv+1),method='highs'); x=R.x[:nv]
            sh=x@A-h; sh[12]=max(sh[12],0)+1e-9; sh[:12]*=1; rel.append(R.fun); leaf=find_leaf(case,q,'tmp/own_%s.txt'%case); open('tmp/plant.txt','w').write(leaf); n+=1
            run=lambda env:subprocess.run(['tmp/tmv','own',case,'tmp/plant.txt','12'],capture_output=True,text=True,env=dict(os.environ,**env)).returncode
            excl+=run({})==0; k=run({'SHIFT':' '.join('%.17g'%s for s in sh)}); kept+=k==2; lost+=k==0
            with open('tmp/plant.txt','w') as f: left=O.run(case,f,1e-7,shift=sh,point=q,wmin=3e-3)[0].startswith('point left')
            pl+=left; sr+= left or run({'SHIFT':' '.join('%.17g'%s for s in sh)})==2      # the search tests 17 points of a box only; a vector it accepts must be rejected by tmverify
    print('planted solutions',n,': tmverify excludes the leaf without the shift',excl,', keeps it with the shift',kept,', lost',lost,'; new search with the shift: point left',pl,', point left or vector rejected by tmverify',sr,'; relative shift: smallest %.4f, median %.3f'%(min(rel),np.median(rel)))
def smallest(case,neq,starts):
    def f(q):
        p=np.clip(q,O.LO,O.HI); 
        if case!='a': p[2]=min(p[2],p[1])
        A,h=M.matrix(case,p); return solve(A,h,neq)[0]+np.abs(q-p).sum()
    best=(9,None); c=[O.LO+rng.random(4)*(O.HI-O.LO) for _ in range(150)]; c.sort(key=f)
    for q in c[:starts]:
        R=minimize(f,q,method='Nelder-Mead',options=dict(maxfev=250,xatol=1e-4,fatol=1e-7)); p=np.clip(R.x,O.LO,O.HI); p[2]=min(p[2],p[1]) if case!='a' else p[2]; best=min(best,(f(p),tuple(p)))
    return best
def relaxed():
    for case,drop in(('a',(11,)),('a',(6,)),('b2',(6,11)),('b3',(6,11)),('a',()),('b2',()),('b3',())):
        t,p=smallest(case,[k for k in range(12) if k not in drop],4); p=np.array(p); r=O.run(case,None,1e-7,point=p,drop=drop,wmin=3e-3)[0]
        print(case,'without',{6:'b A c^4 = 1/30',11:'beta v = 0'}.get(drop[0]) if len(drop)==1 else ('b A c^4 = 1/30 and beta v = 0' if drop else 'nothing'),': smallest t %.5f at (w,m,n,t) ='%t,p.round(4),'->',r[:10],flush=True)
if __name__=='__main__': globals()[sys.argv[1]]()
