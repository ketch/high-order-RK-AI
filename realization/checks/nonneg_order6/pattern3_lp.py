"""Patterns III (p = x1 = 3eps/2): linear program for the rows x2, x3 of U_0, the rows mu, nu (times beta) and the row o; the nodes w = 1/x3, m = mu/eps, n = nu/x2, g/eps and
z_o/(g^2/2) are parameters. Conditions left out: gamma y = 0 and beta'y = 0 (not linear). Prints the smallest violation found (maximum norm, scaled equations) [N].
Usage: python3 pattern3_lp.py seed seconds_of_sampling_per_order"""
import numpy as np, sys, time
from scipy.optimize import linprog, minimize
rng=np.random.default_rng(int(sys.argv[1])); TT=float(sys.argv[2])
J=lambda a,b: .25-(a+b)/3+a*b/2
def U(w):
    d=3*w*w-12*w+10; S=(4*w*w-15*w+12)/d; P=(6*w*w-20*w+15)/(5*d); q=np.sqrt(S*S-4*P); return np.array([(S-q)/2,(S+q)/2,1/w])
ORD=['f x1 o mu x2 nu x3','f x1 o mu nu x2 x3','f x1 o mu nu x3 x2']
def lp(o,w,m,n,g_,zf,full=False):
    x=U(w); b=np.linalg.solve(np.vander(x,3,increasing=True).T*x,1/np.arange(2,5)); eps=2*x[0]/3; mu=m*eps; nu=n*x[1]; g=g_*eps; z2=-g*g/2
    th=4*eps/(3*g)-2; s=o.split(); val=dict(f=eps,mu=mu,nu=nu,x1=x[0],x2=x[1],x3=x[2])
    zo=zf*g*g/2; nn=dict(val); nn['2']=g+th*g/2; nn['o']=g-th*zo/g; cc=dict(val); cc['2']=g; cc['o']=g; zz=dict(zip(val,[0]*6)); zz['2']=z2; zz['o']=zo
    V=[0,(x[0]*J(x[1],x[2])*(-x[0]**2/18))/(x[1]*J(x[0],x[2]))+x[1]**2/18,(x[0]*J(x[1],x[2])*(-x[0]**2/18))/(x[2]*J(x[0],x[1]))+x[2]**2/18]
    var=[]
    for k in ('x2','x3'):
        var+=[(k,j) for j in s[:s.index(k)] if j!='o']
    for k in ('mu','nu'): var+=[(k,j) for j in ['2']+s[:s.index(k)]]
    var+=[('o',j) for j in ('2','f','x1')]
    ix={v:i for i,v in enumerate(var)}; N=len(var); E=[];r=[];Au=[];bu=[]
    def row(d,c=0.,scale=1.,ineq=False):
        a=np.zeros(N)
        for k,v in d.items(): a[ix[k]]+=v
        (Au if ineq else E).append(a/scale); (bu if ineq else r).append(c/scale)
    for i,k in ((1,'x2'),(2,'x3')):
        M=2*x[i]/3; mom=[x[i]**2/2,x[i]**3/3,x[i]**2/2*(V[i]+M*M)]
        for p in range(3): row({v:cc[v[1]]**(p+1) for v in var if v[0]==k},mom[p],mom[0]*x[i]**p)
        row({v:1 for v in var if v[0]==k},x[i],x[i],True)
    a1f=x[0]**2/2/eps
    # beta: linear forms (const, dict)
    def beta(k): 
        d={v:b[int(v[0][1])-1] for v in var if v[0] in('x2','x3') and v[1]==k}; return (b[0]*a1f if k=='f' else 0.),d
    def comb(terms):
        c=0;d={}
        for f,(c0,d0) in terms:
            c+=f*c0
            for k,v in d0.items(): d[k]=d.get(k,0)+f*v
        return c,d
    B={k:beta(k) for k in val}
    c,d=comb([(val[k]**4,B[k]) for k in val]); row(d,1/30-c,1/30)
    yf=-eps*eps*g/4; Y={'mu':yf*(eps-mu)*(eps-nu)/((mu-eps)*(mu-nu)),'nu':yf*(eps-mu)*(eps-nu)/((nu-eps)*(nu-mu))}
    vx={'x%d'%(i+1):x[i]**2/2*(V[i]-x[i]**2/18) for i in range(3)}; vt=[(vx[k],B[k]) for k in vx]+[(eps*eps*g*g/2-eps**4/4,B['f'])]; rv={}
    for k in ('mu','nu'):
        ck=val[k]; vs=[v for v in var if v[0]==k]
        for dd,f,sc in (({v:cc[v[1]] for v in vs},ck**2/2,.1*ck**2/2),({v:cc[v[1]]*nn[v[1]] for v in vs},ck**3/3,.1*ck**3/3)):
            c,d=comb([(-f,B[k])]); dd=dict(dd)
            for q,v in d.items(): dd[q]=dd.get(q,0)+v
            row(dd,-c,sc)
        c,d=comb([(-Y[k],B['f'])]); dd={v:zz[v[1]] for v in vs}; dd.update({q:v+dd.get(q,0) for q,v in d.items()}); row(dd,-c,.1*g*g*ck/2)
        c,d=comb([(-ck,B[k])]); dd={v:1. for v in vs}; dd.update(d); row(dd,-c,.1*ck,True)
        vt.append((-ck**4/4,B[k])); rv.update({v:cc[v[1]]**3 for v in vs})
    c,d=comb(vt); d.update({q:v+d.get(q,0) for q,v in rv.items()}); row(d,-c,1/30)
    row({('o',j):cc[j] for j in ('2','f','x1')},g*g/2+zo,g*g/2); row({('o',j):cc[j]*(nn[j]-2*g/3) for j in ('2','f','x1')},0,g**3/3); row({('o',j):1 for j in ('2','f','x1')},g,g,True)
    E=np.array(E); m_=len(E); Au=np.array(Au); q=len(Au)
    R=linprog(np.r_[np.zeros(N),1],A_ub=np.r_[np.c_[E,-np.ones(m_)],np.c_[-E,-np.ones(m_)],np.c_[Au,-np.ones(q)]],b_ub=np.r_[r,-np.array(r),bu],method='highs')
    if full: return R,var,x,b,val,g,zo,th
    return R.fun if R.status==0 else 9.
def obj(o,v):
    w,m,n,g_,zf=v
    if not(0.01<w<1.12701 and 2<=m<=4.19 and 1<=n<=3 and 1<=g_<=2.25 and 0<zf<=1.): return 9
    x=U(w); 
    if m*2*x[0]/3>x[1]: return 9
    return lp(o,w,m,n,g_,zf)
if __name__=='__main__':
    for o in ORD:
        t=time.time(); L=[]
        while time.time()-t<TT:
            v=[rng.random()*1.127,2+2.19*rng.random(),1+.8*rng.random(),1+1.25*rng.random(),rng.random()]; f=obj(o,v); L.append((f,v))
        L.sort(key=lambda t:t[0]); R=[]
        for f,v in L[:12]:
            for rep in range(3): r=minimize(lambda v:obj(o,v),v,method='Nelder-Mead',options=dict(maxfev=500,xatol=1e-7,fatol=1e-10)); v=r.x
            R.append((r.fun,*r.x))
        R.sort(); print(o,len(L),'sample best %.5f'%L[0][0]); print(np.round(R[:4],5),flush=True)
