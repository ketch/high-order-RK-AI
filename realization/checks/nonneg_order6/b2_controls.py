"""Controls for b2.cpp. (1) Planted solutions: random nodes that satisfy (a) and (b) for one of the 42 cases, random admissible second moments Q_i; then
tau0 = sum b_i v_i and tau1 = sum b_i x_i v_i are computed, and b2 with these right-hand sides must keep the planted point. (2) Margin: at points
satisfying (a), (b), the smallest t such that (c) can be solved with |sum b v| <= t and |sum b x v| <= t, relative to sum |b_i| x_i^4/4; minimum over samples.
Usage: python3 b2_controls.py number_of_samples number_of_plants"""
import numpy as np, itertools, subprocess, sys
from numpy.polynomial import polynomial as Pl
from scipy.optimize import linprog, minimize
rng=np.random.default_rng(5)
CASES=[(pr,e) for pr in itertools.permutations(range(4)) for e in range(4) if e==pr[3] or pr[3]==3]; assert len(CASES)==42
G,GW=np.polynomial.legendre.leggauss(8); G=(G+1)/2; GW=GW/2
integ=lambda f: float(np.sum(GW*f(G)))
def nodes(x1,x2,x4):
    if not 0<x1<x2<x4: return None
    q=lambda t: (t-x1)*(t-x2)*(t-x4); d=integ(lambda t: t*q(t))
    if d>=0: return None
    x3=integ(lambda t: t*t*q(t))/d
    if not x2<x3<=x4: return None
    x=np.array([x1,x2,x3,x4]); V=np.vander(np.r_[0,x],5,increasing=True).T
    try: b=np.linalg.solve(V,1/np.arange(1,6))
    except np.linalg.LinAlgError: return None
    return (x,b) if b.min()>=0 and b[1:].min()>0 else None
def rows(x,b,case):
    """means E and ranges of Q, or None if (b) fails"""
    pr,e=case; J=np.array([b[i+1]*x[i]*np.prod([x[i]-x[k] for k in range(4) if k!=i]) for i in range(4)]); p=pr[0]; lam=x[p]*J[p]*(x[e]-2*x[p]/3)
    E=2*x/3+lam/(x*J); av=[e]; lo=np.zeros(4); hi=np.zeros(4)
    for i in pr:
        n=np.sort(np.unique(x[av]))
        if len(n)==1:
            if i!=p and abs(E[i]-n[0])>1e-13: return None
            lo[i]=hi[i]=n[0]**2
        else:
            if not n[0]<=E[i]<=n[-1]: return None
            k=min(max(np.searchsorted(n,E[i]),1),len(n)-1); lo[i]=(n[k]+n[k-1])*E[i]-n[k]*n[k-1]; hi[i]=(n[0]+n[-1])*E[i]-n[0]*n[-1]
        if E[i]<x[i]/2: return None
        av.append(i)
    return E,lo,hi
def margin(x,b,R):
    E,lo,hi=R; w=b[1:]*x*x/2; sc=np.sum(w*x*x/2); M=np.array([w,w*x])/sc; r=M@(x*x/2)
    A=np.block([[M,-np.ones((2,1))],[-M,-np.ones((2,1))]]); s=linprog([0,0,0,0,1],A_ub=A,b_ub=np.r_[r,-r],bounds=[(l,max(l,h)) for l,h in zip(lo,hi)]+[(0,None)],method='highs')
    margin.Q=s.x[:4] if s.status==0 else None
    return s.x[-1] if s.status==0 else np.inf
def sample(last1):
    return rng.random()*.356, rng.random(), 1. if last1 else 1-rng.random()*.113
ns,npl=int(sys.argv[1]),int(sys.argv[2]); feas=[[] for _ in CASES]; tot=0
for t in range(ns):
    l1=t%3==0; y=sample(l1); N=nodes(*y)
    if N is None: continue
    tot+=1
    for ci,c in enumerate(CASES):
        if (c[1]!=c[0][3]) and not l1: continue
        R=rows(*N,c)
        if R is not None: feas[ci].append((y,N,R))
print('admissible node sets',tot,' cases with points satisfying (a),(b):',sum(len(f)>0 for f in feas),'of 42')
kept=lost=0; worst=[]
for ci,f in enumerate(feas):
    if not f: continue
    m=[(margin(*N,R),y) for y,N,R in f[:60]]; m0,y0=min(m); c=CASES[ci]; l1=c[1]!=c[0][3]
    def obj(v):
        N=nodes(v[0],v[1],1. if l1 else v[2])
        if N is None or (not l1 and v[2]>1) or v[0]<=0: return 9.
        R=rows(*N,c); return 9. if R is None else margin(*N,R)
    s=minimize(obj,y0[:2] if l1 else y0,method='Nelder-Mead',options=dict(maxfev=250,xatol=1e-6,fatol=1e-7)); worst.append((min(m0,s.fun),ci)); 
    print('case %2d order %s e=x%d points %5d  smallest relative margin found %.4f at'%(ci,''.join(str(k+1) for k in c[0]),c[1]+1,len(f),worst[-1][0]),np.round(s.x,4),flush=True)
    def plant(x,b,Q):
        bv=b[1:]*x*x/2*(Q-x*x/2); a=['./tmp/b2','1e7',repr(float(bv.sum())),repr(float((bv*x).sum()))]+[repr(float(t)) for t in x]+[str(ci)]
        r=subprocess.run(a,capture_output=True,text=True).stdout.strip()
        if r!='KEPT': print('LOST',a)
        return r=='KEPT'
    L=[]
    for y,(x,b),(E,lo,hi) in [f[k] for k in rng.integers(len(f),size=npl)]: L.append(plant(x,b,lo+(hi-lo)*rng.choice([0,1,rng.random()],size=4)))
    N=nodes(s.x[0],s.x[1],1. if l1 else s.x[2]); margin(*N,rows(*N,c)); L.append(plant(*N,margin.Q))          # the point of smallest margin
    kept+=sum(L); lost+=len(L)-sum(L)
print('planted solutions kept',kept,'lost',lost,'; smallest margin %.4f (case %d)'%min(worst)); assert lost==0
