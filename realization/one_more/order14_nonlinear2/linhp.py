"""Linear part T2 x (I alpha, F4) in high precision.  Unknowns c,e,w3,w0,wp,w1,w2,d,k.  (NOTES.md, Section 4)"""
from mpmath import mp,mpf,matrix,lu_solve,factorial
import re
def padd(a,b,x=1): n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+x*(b[i] if i<len(b) else 0) for i in range(n)]
def pmul(a,b):
    r=[mpf(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def J(f): return [mpf(0)]+[a/(i+1) for i,a in enumerate(f)]
def ev(f,x):
    r=mpf(0)
    for a in reversed(f): r=r*x+a
    return r
def v0F4(c,e): return [mpf(0),1/c,mpf(0),e/6/c**3,-e/6/c**4,e/20/c**5]                 # in s
def moments(om,n=8):
    """int om(1-t) t^j dt, j=0..n-1 (om: coefficients in s)"""
    return [sum(a*factorial(i)*factorial(j)/factorial(i+j+1) for i,a in enumerate(om)) for j in range(n)]
ap=lambda m,f: sum(a*b for a,b in zip(m,f))
def leftres(nu,w3,w0,wp,w1,w2,d,k):
    """8 equations: nu[0..7] moments of nu_12"""
    q1=[mpf(0)]+[nu[j+1]/(j+1) for j in range(1,7)]; q2=[mpf(0)]+[nu[j+1]-w3*nu[j] for j in range(1,7)]; P3=[mpf(1)]
    for x in (w0,wp,w1): P3=pmul(P3,[-x,mpf(1)])
    P4=pmul(P3,[-w2,mpf(1)]); E=[ap(q,[mpf(0)]*(1+e)+P4) for q in (q1,q2) for e in (0,1)]
    a=[mpf(0)]+P3; Ja=J(a); Jb=J([mpf(0)]+a); E.append(ap(q1,Ja)*ap(q2,Jb)-ap(q1,Jb)*ap(q2,Ja))
    e1,e2=ap(q1,a),ap(q2,a); l1=[e2*x-e1*y for x,y in zip(q1,q2)]; b=pmul([mpf(0),-w0,mpf(1)],[-wp,mpf(1)]); B=[[mpf(0)]*i+b for i in range(3)]; v=[ap(l1,J(x)) for x in B]
    m=max(range(3),key=lambda i:abs(v[i])); r=k/d; A=r**3*(6*r*r-15*r+10)
    for i in range(3):
        if i!=m: g=padd([x for x in B[i]],B[m],-v[i]/v[m]); E.append(ev(g,k)-A*ev(g,d))
    E.append(ev(J(pmul(pmul([mpf(0),-d,mpf(1)],[-d/2,mpf(1)]),[-k,mpf(1)])),w0)); return E
def E1(c,e): return e*e+12*e-1350*c*c*e+1081080*c**6-1853280*c**5+1069200*c**4-237600*c**3
def resF4(X):
    c,e=X[:2]; return [E1(c,e)]+leftres(moments(J(v0F4(c,e))),*X[2:])
def newton(f,X,it=30,tol=None):
    X=[mpf(x) for x in X]; n=len(X); tol=tol or mpf(10)**(-mp.dps+12); h=mpf(10)**(-mp.dps//3)
    for _ in range(it):
        r=f(X); M=matrix(n,n)
        for j in range(n):
            a=list(X); dx=h*(1+abs(X[j])); a[j]+=dx; b=list(X); b[j]-=dx; ra=f(a); rb=f(b)
            for i in range(n): M[i,j]=(ra[i]-rb[i])/(2*dx)
        s=lu_solve(M,matrix([-x for x in r])); X=[x+y for x,y in zip(X,s)]
        if max(abs(x) for x in s)<tol: return X,max(abs(x) for x in f(X)),M
    return X,max(abs(x) for x in f(X)),M
def load(fn,sep=3e-4):
    """distinct solutions of logs/F4_real_linear.txt (w2 and w3 may be exchanged: w2 < w3 kept)"""
    out=[]
    for l in open(fn):
        if not l.startswith('SOL'): continue
        v={k:float(x) for k,x in re.findall(r'(\w+) (-?[\d.e+-]+)',l.split(']')[1])}
        nd=[0,1,v['d'],v['k'],v['w0'],v['wp'],v['w1'],v['w2'],v['w3'],v['w4'],1-v['c'],1-v['c']*v['w']]
        if abs(v['c'])<.01 or min(abs(a-b) for i,a in enumerate(nd) for b in nd[:i])<sep: continue
        out.append(v)
    return out
def start(v):
    c,de=v['c'],v['de']; b=12-1350*c*c; q=1081080*c**6-1853280*c**5+1069200*c**4-237600*c**3; D=(b*b-4*q)**.5; return [c,[(-b+D)/2,(-b-D)/2]]+[v[k] for k in ('w3','w0','wp','w1','w2','d','k')]
if __name__=='__main__':
    mp.dps=50
    for v in load('logs/F4_real_linear.txt'):
        X=start(v); b=[]
        for e in X[1]:
            Y=[X[0],e]+X[2:]; r=max(abs(x) for x in resF4([mpf(y) for y in Y])); b.append((r,e))
        e=min(b)[1]; 
        try: Y,r,M=newton(resF4,[X[0],e]+X[2:])
        except ZeroDivisionError: print('singular'); continue
        print('start residual %.1e'%float(min(b)[0]),'other %.1e'%float(max(b)[0]),'final %.1e'%float(r),'de',v['de'],' '.join(mp.nstr(y,12) for y in Y),flush=True)
