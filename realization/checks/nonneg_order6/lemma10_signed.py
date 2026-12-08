"""Lemma 10 and the V relation on methods of order 6 with nine stages whose coefficients have any sign (own least squares, zero patterns of Section 5,
z = 0 on W and c_2 = c_o imposed). Run: python3 lemma10_signed.py"""
import numpy as np, itertools
from scipy.optimize import least_squares
TR={1:[()]}
for n in range(2,7):
    S=set()
    def rec(m,cur):
        if m==0: S.add(tuple(sorted(cur))); return
        for k in range(1,m+1):
            for t in TR[k]: rec(m-k,cur+[t])
    rec(n-1,[]); TR[n]=sorted(S)
size=lambda t:1+sum(map(size,t))
def dens(t):
    r=size(t)
    for c in t: r*=dens(c)
    return r
ALL=[t for n in TR for t in TR[n]]; G=np.array([dens(t) for t in ALL],float)
def oc(A,b):
    P={}
    def ph(t):
        if t not in P:
            v=np.ones(9,A.dtype)
            for u in t: v=v*(A@ph(u))
            P[t]=v
        return P[t]
    return G*np.array([b@ph(t) for t in ALL])-1
def solve(roles,seed):
    rng=np.random.default_rng(seed); ix={r:i+1 for i,r in enumerate(roles)}; U0=[ix[r] for r in 'pql']; o=ix['o']; R=[ix[r] for r in 'fmn']; M=np.tril(np.ones((9,9),bool),-1)
    for i in U0: M[i,[1,o]]=False
    k=M.sum(); ub=[0]+U0
    def un(x): A=np.zeros((9,9),x.dtype); A[M]=x[:k]; b=np.zeros(9,x.dtype); b[ub]=x[k:]; return A,b
    def f(x): A,b=un(x); c=A.sum(1); z=A@c-c*c/2; return np.r_[oc(A,b),z[U0+R],c[o]-c[1]]
    def jac(x): return np.array([f(x+1e-30j*e).imag/1e-30 for e in np.eye(len(x))]).T
    s=least_squares(f,rng.random(k+4)*.35,jac,xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=300); return abs(s.fun).max(),*un(s.x),U0,R,o
for roles in ('2ofpmnql','2fompqnl','2fompnql','2fomnpql','2fpomqnl','2fpomnql'):
    n=0
    for seed in range(60):
        r,A,b,U0,R,o=solve(roles,seed)
        if r>1e-12 or abs(A).max()>60: continue
        c=A.sum(1); z=A@c-c*c/2; y=A@z; u=A@c**2-c**3/3; v=A@c**3-c**4/4; be=b@A; ga=be@A; g=c[1]
        if min(abs(y[R]))<1e-4 or abs(z[o])<1e-3 or min(abs(ga[[1,o]]))<1e-4 or min(abs(np.diff(np.sort(c[R]))))<1e-2 or min(abs(np.diff(np.sort(c[U0]))))<1e-2: continue
        th=u[R]/y[R]; t=th.mean(); e=c.copy(); e[1]=g+t*g/2; e[o]=g-t*z[o]/g; d=[np.ptp(th)]
        for i in U0+R+[o]: d.append((A[i]*c)@(e-2*c[i]/3))                         # Lemma 10
        d.append(t+2/3 if o==2 else t-(4*c[ [i for i in R if i==2][0] ]/(3*g)-2)); x=c[U0]; J=lambda a,b_:.25-(a+b_)/3+a*b_/2
        K=[J(*np.delete(x,i))*v[U0[i]]/x[i] for i in range(3)]; d.append(np.ptp(K)); d.append(abs(u[U0]).max()); n+=1
        print(roles,'seed',seed,'residual %.0e, largest deviation %.0e, theta %.4f, smallest coefficient %.2f'%(r,max(map(abs,d)),t,min(A.min(),b.min()))); assert max(map(abs,d))<1e-6
        if n==2: break
