"""Checks for NOTES.md. (1) B1: exact inequalities. (2) |W| on known methods of order 6. (3) the identities of Sections 3 and 5 on methods of order 6
with nine stages, coefficients of any sign, that have the zero pattern of Section 5 (found by least squares). Run: python3 checks.py"""
import numpy as np, sympy as sp, json
from fractions import Fraction
from scipy.optimize import least_squares
# (1)
l,r=sp.symbols('l r'); M=[l**2/(k+2)-2*l/(k+3)+sp.Rational(1,k+4) for k in range(3)]
assert sp.expand(M[0]-sp.integrate(r*(l-r)**2,(r,0,1)))==0
p=sp.Poly(sp.expand(M[2]*M[0]-M[1]**2-sp.Rational(172,10000)*M[0]**2),l); assert p.count_roots()==0 and p.eval(1)>0
half=((26+sp.sqrt(28))/18-1)/2; assert (half*(6-sp.sqrt(6))/10)**2<sp.Rational(172,10000); assert sp.discriminant(20*r-9*r**2-12,r)<0
print('(1) B1 inequalities hold exactly')
# bound for the node mu in pattern II: n_o/eps <= t+(t-2/3)(2/D-1) < 1.784, D = 1+2(t-1)^2, 1 <= t = g/eps <= 3/2
D_=1+2*(r-1)**2; pp=sp.Poly(sp.expand(sp.Rational(1784,1000)*D_-r*D_-(r-sp.Rational(2,3))*(2-D_)),r); assert pp.count_roots(1,sp.Rational(3,2))==0 and pp.eval(1)>0; print('(1) pattern II: mu < 2.676 eps')
# rooted trees
def size(t): return 1+sum(map(size,t))
def gam(t): return size(t)*int(np.prod([gam(c) for c in t],dtype=object)) if t else 1
T={1:[()]}
for m in range(2,7):
    S=set()
    def rec(rem,cur):
        if rem==0: S.add(tuple(sorted(cur))); return
        for k in range(1,rem+1):
            for t in T[k]: rec(rem-k,cur+[t])
    rec(m-1,[]); T[m]=sorted(S)
ALL=[t for m in T for t in T[m]]; assert len(ALL)==37
def resid(A,b):
    P={}
    def phi(t):
        if t not in P:
            v=np.ones(len(b),dtype=A.dtype)
            for c in t: v=v*(A@phi(c))
            P[t]=v
        return P[t]
    return np.array([gam(t)*(b@phi(t))-1 for t in ALL])
def load(d):
    s=d['s']; x=np.array(d['x']); A=np.zeros((s,s)); k=0
    for i in range(s): A[i,:i]=x[k:k+i]; k+=i
    return A,x[k:]
# (2)
for f in ('../construct/data/s10_p6_start.jsonl',):
    for line in open(f):
        A,b=load(json.loads(line)); assert abs(resid(A,b)).max()<1e-10; be=b@A; e=1e-9; U0={j+1 for j in range(1,len(b)) if b[j]>e}; U1={j+1 for j in range(1,len(b)) if be[j]>e}
        c=A.sum(axis=1); z=A@c-c*c/2; print('(2) ten stages: U_0 =',sorted(U0),' U_1 =',sorted(U1),' |W| =',len(U0|U1),' S1 =',[j+1 for j in range(1,len(b)) if abs(z[j])>1e-8]); assert len(U0|U1)>=6
# (3) roles by stage: '2','f','p','o','m','n','q','l' (m = mu, n = nu)
def signed(order,seed):
    rng=np.random.default_rng(seed); idx={k:i+1 for i,k in enumerate(order)}; S1=[idx['2'],idx['o']]; U0=[idx[k] for k in 'pql']; R=[idx[k] for k in 'fmn']; M=np.zeros((9,9),bool); M[1:,0]=True
    for i in range(1,9):
        for j in range(1,i):
            if not(i in U0 and j in S1): M[i,j]=True
    ia=np.argwhere(M); ib=[0]+U0
    def unp(x): A=np.zeros((9,9),dtype=x.dtype); A[ia[:,0],ia[:,1]]=x[:len(ia)]; b=np.zeros(9,dtype=x.dtype); b[ib]=x[len(ia):]; return A,b
    def f(x):      # 37 conditions z = 0 on W, c_o = c_2 (both forced for nonnegative methods, NOTES.md Section 2)
        A,b=unp(x); c=A.sum(axis=1); return np.r_[resid(A,b),(A@c-c*c/2)[U0+R],c[S1[1]]-c[1]]
    def J(x):
        R_=np.zeros((44,len(x)))
        for k in range(len(x)): z=x.astype(complex); z[k]+=1e-30j; R_[:,k]=f(z).imag/1e-30
        return R_
    s=least_squares(f,rng.random(len(ia)+4)*.3,J,max_nfev=400,xtol=1e-15,ftol=1e-15,gtol=1e-15); A,b=unp(s.x); return abs(s.fun).max(),A,b,S1,U0,R
n=0
for order in ('2fpomnql','2fompqnl','2ofpmnql','2fomnpql'):
    for seed in range(40):
        r_,A,b,S1,U0,R=signed(order,seed)
        c=A.sum(axis=1)
        if r_>1e-12 or abs(A).max()>50 or min(abs(c[i]-c[j]) for i in R for j in R if i<j)<1e-3: continue
        z=A@c-c*c/2; y=A@z; u=A@c**2-c**3/3; v=A@c**3-c**4/4; W=U0+R; g=c[1]; o=S1[1]
        ga=b@A@A
        if min(abs(z[S1]))<1e-4 or min(abs(y[R]))<1e-5 or min(abs(ga[S1]))<1e-5: continue      # the branch of Section 5
        x=c[U0]; d=[abs(z[W]).max(),abs(u[U0]).max(),abs(y[U0]).max(),abs(c[o]-g)]                     # forced structure
        J2=lambda a,b_: .25-(a+b_)/3+a*b_/2; V=2*v[U0]/x**2; K=[x[i]*J2(*[x[k] for k in range(3) if k!=i])*V[i] for i in range(3)]; d.append((max(K)-min(K))/max(map(abs,K)))
        th=u[R]/y[R]; d.append(np.ptp(th)/abs(th).max()); th=th.mean(); ch=c*c-th*z; d.append(abs((A@ch-c**3/3)[W]).max()); d.append(abs((A@ch)[o]-2*g/3*(A@c)[o]))
        first=-2/3 if o==2 else 4*c[2]/(3*g)-2; d.append(abs(th-first)); n+=1; print('(3)',order,seed,'deviations',' '.join('%.0e'%t for t in d),' theta %.4f'%th); assert max(d)<1e-5; break
print('methods tested in (3):',n)
