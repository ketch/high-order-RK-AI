"""Controls. Usage: python3 controls.py signed | eval | ten | plant seed number | relaxed seed   (tmp/verify must be compiled; certificates must exist)"""
import numpy as np, sys, subprocess, itertools
from scipy.optimize import least_squares, linprog
mode=sys.argv[1]
def trees(N=6):
    T={1:[()]}; size=lambda t:1+sum(map(size,t))
    for n in range(2,N+1):
        S=set()
        def rec(m,mx,cur):
            if m==0: S.add(tuple(sorted(cur))); return
            for k in range(1,m+1):
                for t in T[k]:
                    if not cur or t>=cur[-1]: rec(m-k,0,cur+[t])
        rec(n-1,0,[]); T[n]=sorted(S)
    return [t for n in T for t in T[n]]
ALL=trees(); assert len(ALL)==37
def gam(t):
    sz=lambda t:1+sum(map(sz,t)); r=sz(t)
    for k in t: r*=gam(k)
    return r
GA=np.array([gam(t) for t in ALL],float)
def oc(A,b):
    P={}
    def ph(t):
        if t not in P:
            v=np.ones(len(b),A.dtype)
            for k in t: v=v*(A@ph(k))
            P[t]=v
        return P[t]
    return GA*np.array([b@ph(t) for t in ALL])-1
def signed(order,seed):
    """order of stages 2..9, e.g. '2 f x1 o mu x2 nu x3'; coefficients of any sign"""
    nm=['1']+order.split(); ix={k:i for i,k in enumerate(nm)}; U0=[ix[k] for k in ('x1','x2','x3')]; W=U0+[ix[k] for k in ('f','mu','nu')]; s=9
    M=np.tril(np.ones((s,s),bool),-1); M[np.ix_(U0,[ix['2'],ix['o']])]=False; k=M.sum(); rng=np.random.default_rng(seed)
    def un(x): A=np.zeros((s,s),x.dtype); A[M]=x[:k]; b=np.zeros(s,x.dtype); b[[0]+U0]=x[k:]; return A,b
    def f(x): A,b=un(x); c=A.sum(1); z=A@c-c*c/2; return np.r_[oc(A,b),z[W],c[ix['2']]-c[ix['o']]]
    jac=lambda x: np.array([f(x+1e-30j*e).imag/1e-30 for e in np.eye(k+4)]).T
    r=least_squares(f,rng.random(k+4)*.35,jac,xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=200); return abs(r.fun).max(),*un(r.x),ix
def primal3(case,A,b,ix):
    """the variables of the linear program, computed from the method"""
    import model3 as M
    c=A.sum(1); be=b@A; z=A@c-c*c/2; R2,R3,Rn=M.CASES[case]; v=[]
    for i,R in (('x2',R2),('x3',R3)): v+=[b[ix[i]]*A[ix[i],ix[k]]*c[ix[k]] for k in R]
    for i,R in (('mu',('S','f','x1')),('nu',Rn)): v+=[be[ix[i]]*((A[ix[i],ix['2']]+A[ix[i],ix['o']])*c[ix['2']] if k=='S' else A[ix[i],ix[k]]*c[ix[k]]) for k in R]
    f=ix['f']; v.append(be[f]*-(A[f]@z)/(c[ix['nu']]-c[ix['mu']])); return np.array(v),[c[ix[k]] for k in ('x1','x2','x3','mu','nu','2')]
if mode=='signed':
    import model3 as M3
    for case,order in (('a','2 f x1 o mu x2 nu x3'),('b2','2 f x1 o mu nu x2 x3'),('b3','2 f x1 o mu nu x3 x2')):
        n=0
        for seed in range(200):
            r,A,b,ix=signed(order,seed)
            if r>1e-12 or abs(A).max()>60: continue
            v,nd=primal3(case,A,b,ix); c=A.sum(1)
            if min(abs(a-b_) for a,b_ in itertools.combinations([nd[0],nd[1],nd[2],nd[3],nd[4],2*nd[0]/3],2))<1e-2 or abs(nd[5])<1e-2: continue
            M,rhs=M3.from_nodes(case,*map(np.float64,nd)); d=(v@M-rhs)[:13]; n+=1
            print(case,'seed',seed,'order conditions %.0e, p-3eps/2 %.0e, equations of the linear program %.0e (largest term %.2g), smallest variable %.2g, nodes'%(r,nd[0]-1.5*c[ix['f']],abs(d).max(),abs(v[:,None]*M).max(),v.min()),np.round(nd,3)); assert abs(d).max()<1e-8*max(1,abs(v[:,None]*M).max())
            if n==4: break
if mode=='eval':
    for case in ['a','b2','b3']+['II%d'%i for i in range(12)]:
        import model2,model3; M=model2 if case[:2]=='II' else model3
        C=np.loadtxt('cert_%s.txt'%case); C=C[::max(1,len(C)//40)]; out=subprocess.run(['tmp/verify',case,'cert_%s.txt'%case,'eval'],capture_output=True,text=True).stdout.split('\n')
        dev=0; w=0
        for a,l in zip(C,out):
            X,r=M.matrix(case,(a[:4]+a[4:8])/2); f=np.r_[X@a[8:],-r@a[8:]]; e=np.array(l.split(),float).reshape(-1,2); assert len(e)==len(f); dev=max(dev,(np.maximum(e[:,0]-f,f-e[:,1])).max()); w=max(w,(e[:,1]-e[:,0]).max())
        print(case,'expressions of verify.cpp and of the Python model at %d points: largest distance %.1e, width of the enclosures %.1e'%(len(C),dev,w)); assert dev<1e-11
def feas(M,rhs,npos):
    """smallest t such that the linear program has a solution with all variables >= -t (variables scaled by the size of the columns)"""
    neq=M.shape[1]-npos; s=1/np.abs(M).max(1); E=(M*s[:,None]).T; n=len(s)
    R=linprog(np.r_[np.zeros(n),1],A_eq=np.c_[E[:neq],np.zeros(neq)],b_eq=rhs[:neq],A_ub=np.r_[np.c_[E[neq:],np.zeros((npos,1))],np.c_[-np.eye(n),-np.ones(n)]],b_ub=np.r_[rhs[neq:],np.zeros(n)],bounds=[(None,None)]*(n+1),method='highs'); return R.fun,(R.x[:-1]*s if R.status==0 else None)
if mode=='ten':
    import model10 as T, model3 as M3, search as S
    M,r=T.matrix('ten',T.PT); v=T.primal(); d=v@M-r; print('10-stage method: smallest variable %.2e, largest deviation in the equations %.1e, inequality %.1e'%(v.min(),abs(d[:16]).max(),d[16])); assert v.min()>=0 and abs(d[:16]).max()<1e-14 and d[16]<=0
    rng=np.random.default_rng(1); k=0
    for _ in range(300): # the general program with |U_0| = 3 against model3 (case a)
        p=M3.LO+(M3.HI-M3.LO)*rng.random(4); w=p[0]; q=lambda x1:0
        A,r=M3.matrix('a',p); D=3*w*w-12*w+10; s=np.sqrt(((4*w*w-15*w+12)/D)**2-4*(6*w*w-20*w+15)/(5*D)); x2=((4*w*w-15*w+12)/D+s)/2; x1=x2-s; x=[x1,x2,1/w]; b=np.linalg.solve(np.array([[xi**j for xi in x] for j in (1,2,3)]),[1/2,1/3,1/4]); e=2*x1/3
        v1=-x1**4/36; V=np.linalg.solve(np.array([[b[1],b[2]],[b[1]*x2,b[2]*x[2]]]),[-b[0]*v1,-b[0]*v1*x1]); G,h=T.general(*map(np.float64,(e,x2*(2+p[1])/3,x2*(1+p[2]/2),e*(1+1.25*p[3]))),x,b,[0,0,0],[v1,*V],{1:('f','0','mu'),2:('f','0','mu','1','nu')},('S','f','0','mu','1'))
        a1,a2=feas(A,r,1)[0],feas(G,h,1)[0]; k=max(k,abs(a1-a2)/max(a1,a2))
    print('general program with three stages in U_0 against model3, 300 points: largest relative difference of the smallest violation %.1e'%k)
    n=0; N=2000; L=[]
    for _ in range(N): p=T.LO+(T.HI-T.LO)*rng.random(4); t=feas(*T.matrix('ten',p),1)[0]; n+=t<=0
    print('slice of 4 parameters around the 10-stage method: %d of %d random points feasible'%(n,N))
    S.POINT=T.PT; print('boxes that contain the method:',*S.run('ten',1e5)[:2]); S.POINT=None
    # random feasible and infeasible points: the search restricted to boxes around them
    kept=lost=0
    for j in range(60):
        p=T.LO+(T.HI-T.LO)*rng.random(4)
        if j%2: p=T.PT+.1*(p-T.PT)
        t=feas(*T.matrix('ten',p),1)[0]; S.POINT=p; res=S.run('ten',1e5)[0]
        if t<=0: assert res=='POINT LEFT'; kept+=1
        else: lost+=res=='ALL COVERED'
    print('60 points, half of them near the method: %d feasible, all kept; %d infeasible, of which %d excluded'%(kept,60-kept,lost))

def case_module(S,case):
    import model2,model3; S.M=model2 if case[:2]=='II' else model3; S.WT=S.M.WT; return S.M
if mode=='plant': # right-hand side changed as little as possible such that a chosen point has a nonnegative solution: the point must be kept by search.py and by verify.cpp
    import search as S
    rng=np.random.default_rng(int(sys.argv[2])); num=int(sys.argv[3]); tot=0; sh=[]
    for case in ['a','b2','b3']+['II%d'%i for i in (0,5,8,10)]:
        M=case_module(S,case); C=np.loadtxt('cert_%s.txt'%case)
        for _ in range(num):
            while True:
                p=M.LO+(M.HI-M.LO)*rng.random(4)
                if not M.outside(case,p,p): break
            A,r=M.matrix(case,p); n,d=A.shape; s=np.abs(r)+.02*np.abs(A).max(0)        # minimize max |shift/s|
            E=A.T/s[:,None]; R=linprog(np.r_[np.zeros(n),1],A_ub=np.r_[np.c_[E,-np.ones(d)],np.c_[-E,-np.ones(d)]],b_ub=np.r_[r/s,-r/s],method='highs'); sh.append(R.fun); S.SHIFT=R.x[:n]@A-r; S.POINT=p
            a=S.run(case,1e5)[0]; b=subprocess.run(['tmp/verify',case,'cert_%s.txt'%case,*map(repr,map(float,p)),*map(repr,map(float,S.SHIFT))],capture_output=True,text=True).stdout.strip(); S.SHIFT=0.; a0=S.run(case,1e5)[0]
            assert (a,b,a0)==('POINT LEFT','KEPT','ALL COVERED'),(case,p,a,b,a0); tot+=1
    print('%d planted solutions, all kept by search.py and verify.cpp; without the shift the same points are excluded. Relative shifts: smallest %.4f, median %.3f'%(tot,min(sh),np.median(sh)))
if mode=='relaxed': # conditions left out: points with a solution exist (found by minimizing the smallest violation) and must be kept
    import search as S
    from scipy.optimize import minimize
    rng=np.random.default_rng(int(sys.argv[2]))
    for case,drop,mmax in (('a','sig',0),('a','kap',0),('b2','sig,kap',0),('b3','sig,kap',0),('II0','',3.4),('II6','',3.4),('II9','',3.4),('II11','',3.4)):
        M=case_module(S,case); dr=tuple(drop.split(',')) if drop else (); keep=[i for i,k in enumerate(M.NM) if k not in dr]; HI=M.HI.copy()
        if mmax: M.HI=M.HI.copy(); M.HI[2]=mmax
        def f(p):
            if np.any(p<=M.LO) or np.any(p>=M.HI) or M.outside(case,p,p): return 9.
            A,r=M.matrix(case,p); return feas(A[:,keep],r[keep],len(M.POS))[0]
        P=[M.LO+(M.HI-M.LO)*rng.random(4) for _ in range(250)]; P.sort(key=f); n=0; best=9
        for p in P[:8]:
            r=minimize(f,p,method='Nelder-Mead',options=dict(maxfev=200)); best=min(best,r.fun)
            if r.fun<-1e-6: S.POINT=r.x; assert S.run(case,1e5,dr)[0]=='POINT LEFT'; n+=1; q=r.x
        S.POINT=None; M.HI=HI; print('%-4s %s: smallest violation %.5f; %d points with a solution, all kept%s'%(case,'without '+drop if drop else 'mu/eps up to %.1f'%mmax,best,n,', e.g. '+str(np.round(q,4)) if n else ''),flush=True)
