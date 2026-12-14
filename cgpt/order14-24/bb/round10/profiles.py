from generic import *
from math import comb
add=ar.add;mul=ar.times;sc=ar.scale
def sub(a,b):return add(a,sc(b,-1))
def deriv(a):return sc([i*t for i,t in enumerate(a)][1:],1)
def value(a,x):
 y=ar.elt(0)
 for z in reversed(a):y=y*x+z
 return y
def det(a):
 if len(a)==1:return a[0][0]
 return sum((-1)**i*y*det([row[:i]+row[i+1:]for row in a[1:]])for i,y in enumerate(a[0]) if y)
def interpolate(v):
 m=[ar.elt(1)];a=[]
 for j in range(len(v)):
    a=add(a,sc(m,v[0]));m=mul(m,[-j,1])
    v=[(b-a)/(j+1)for a,b in zip(v,v[1:])]
 return a
def etale(a,d=None):
 a=trim(a)
 if d is not None:assert len(a)==d+1,len(a)
 unit(a[-1])
 assert len(ar.gcd(a,deriv(a)))==1
def cop(a,b):assert len(ar.gcd(a,b))==1
def tensor(f):
 # Extend the current field algebra by f(y). Use k + l*y.
 etale(f);n=deg(ar.current);m=len(f)-1;N=m*n
 K=ar.reduced(R([0,1]))
 for l in range(1,12):
    a=[ar.elt(1)];M=[]
    for j in range(N+1):
       M.append([(int(ar.coef(b.p,i)) if b else 0) for b in a+[None]*(m-len(a)) for i in range(n)])
       a=ar.remainder(mul(a,[K,l]),f)
    import numpy as np
    B=np.array(M[:N],dtype=np.int64).T
    E=np.column_stack((B,M[N],np.eye(N,dtype=np.int64)[:,1]))
    for i in range(N):
       c=next((j for j in range(i,N) if E[j,i]),None)
       if c is None:break
       E[[i,c]]=E[[c,i]]
       E[i]=E[i]*pow(int(E[i,i]),-1,p)%p
       r=E[i].copy()
       E=(E-E[:,i:i+1]*r)%p;E[i]=r
    else:
       b=ar.current;h=R(list(-E[:,N])+[1]);t=ring(h);k=R(list(E[:,N+1]));y=(t-k)/l
       def send(a):return value(co(ar.elt(a)),k)
       assert not send(b) and not value([send(a)for a in f],y)
       return k,y,send
 raise ValueError
def mom(a,k,x,dk=0,dx=0):
 return sum(v*comb(i,dk)*comb(j,dx)*k**(i-dk)*x**(j-dx)for i,j,v in a if i>=dk and j>=dx)
def profile(tag,h=None):
 global K,X,r,S,L,P,M,U
 if tag=='q':
    K=ring(R([10,-15,6]));X=r=K;S=ar.elt(1)
 elif tag=='j':
    K=ring(R([-3,25,-39,18]));X=ar.elt(Q(1,2));r=(36*K**2-63*K+45)/17;S=(-252*K**2+492*K-230)/17
 else:
    X=r=ring(h);S=ar.elt(0);K=(4*X**3-9*X**2+5*X)/(6*X**2-15*X+10)
 n=[0]+[evalp(t,K,X)for t in F[17:23]]
 L=[1-S]+[unit(n[i])/(n[1]*r**(i-1))for i in range(1,7)]
 assert not any(i*L[i-1]-(i-S)*L[i] for i in range(1,7))
 P=[-L[0]]+[A[i]*L[i]for i in range(1,7)]
 if tag=='q':assert not P[0]
 etale(P,6);unit(P[1]);unit(normy()[0]);unit(K-1)
 for i in (23,24,25):
    if tag!='p' or i!=25:unit(evalp(F[i],K,X))
 if tag!='p':
    for i in range(4):
       assert not evalp(F[i],K,X)
       if tag=='q':assert not mom(F[i],K,X,0,1)
    for i in (4,7,14):
       l=[evalp(t,K,X) for t in F[i:i+3]]
       assert not value(l,r) and not value(deriv(l),r)
       if tag=='q':assert not value([mom(t,K,X,0,1)for t in F[i:i+3]],r)
 else:
    unit(evalp(F[3],K,X))
 def variation(xdir):
    a=[0]+[mom(t,K,X,1-xdir,xdir)for t in F[17:23]]
    b=[0]+[a[i]/(n[1]*r**(i-1))-L[i]*a[1]/n[1]for i in range(1,7)]
    if xdir and tag=='q':
       R1=b[2]/L[2];assert all(not(b[i]-(i-1)*R1*L[i]) for i in range(1,7))
       b=[0]+[mom(F[16+i],K,X,0,2)/(n[1]*r**(i-1))-L[i]*(mom(F[17],K,X,0,2)/n[1]+(i-1)*R1*a[1]/n[1]+comb(i-1,2)*R1**2)for i in range(1,7)]
    return b
 M=[variation(0)]
 if tag!='p':M.append(variation(1))
 U=[[0]+[i*m[i-1]-(i-S)*m[i]for i in range(1,7)]for m in M]
def jac(j):return (j-S)*(j-1-S)
def vec(j,a,z=0):
 return [(j*(1+z)*u[j-1]+(a-j-1)*u[j])/L[j] for u in U]
def base(j):return [j-S,ar.elt(-1)]
def normy():return P if P[0] else P[1:]
def B(tag):
 # B: finite nonzero shift a. linear system in l,b and base direction.
 def H(j,a):return base(j)+vec(j,a)
 if tag=='p':
    v=[[H(j,a)for j in range(3,7)]for a in (0,1)]
    g=[interpolate([det([W[i]for i in [0,1,k]])for W in v]) for k in [2,3]]
    assert len(g[0])==2
    a=-g[0][0]/g[0][1];assert not value(g[1],a)
    unit(a)
    # Jacobian in x checked by squarefree exact resultant.
    mat=[H(j,a)for j in [3,4]]
    l,b=solve([t[:2]+[-t[2]]for t in mat])
    m=[ar.elt(1)]
 else:
    f=interpolate([det([H(j,a)for j in range(3,7)])for a in range(3)])
    etale(f,2);unit(f[0])
    _,a,send=tensor(f)
    global S,L,U,P
    S=send(S);L=list(map(send,L));U=[list(map(send,w)) for w in U];P=list(map(send,P))
    l,b,u=solve([H(j,a)[:2]+[H(j,a)[3],-H(j,a)[2]] for j in range(3,6)])
    m=[ar.elt(1),u]
 assert all(not sum(x*y for x,y in zip(H(j,a),[l,b]+m)) for j in range(3,7))
 # row 1 determines W, its coefficient y P'(y)
 cop(normy(),[0]+deriv(P))
 print('B',tag,deg(ar.current)*(len(P)-1))
def C(tag):
 # Normalize A=1/e. m is proportional to w^2.
 def H(j):return base(j)+[u[j]/L[j] for u in U]
 table=[H(j)+[-jac(j)*(S+2)]for j in range(3,7)]
 b=solve(table[:len(table[0])-1])
 assert all(not(sum(x*y for x,y in zip(t,b))-t[-1]) for t in table)
 for y in b[2:]:unit(y)
 J=-(jac(2)*(S+2)+sum(x*y for x,y in zip(H(2),b)))*L[2]/2
 unit(J);Y=normy();d=[0]+deriv(P)
 cop(Y,d);cop(Y,add(d,[J]));unit(S+2)
 print('C',tag,deg(ar.current)*(len(Y)-1)*(2 if tag=='q' else 1))
def AA(tag):
 global S,L,U,P
 _,y,send=tensor(normy())
 S=send(S);L=list(map(send,L));U=[list(map(send,w)) for w in U];P=list(map(send,P))
 B=[0]+[A[i]*y**i for i in range(1,7)]
 G=sum(B[i]*(i-S)*L[i]for i in range(1,7))
 V=[sum(a*b for a,b in zip(B,u)) for u in U]
 def matrix(z):
    z=ar.elt(z);D=1+z
    W=[[D*G-2*(1-S),z*(1-S),-1,-2,D*V[1],D*V[0]]]
    for j in range(2,7):
       a,b=vec(j,0,z)
       W.append([jac(j)*z-(2+S)*(j-S),z*(j-S),-1,2*D/L[2] if j==2 else 0,b,a])
    return W
 v=[matrix(i) for i in range(7)]
 def interp(i):
    return interpolate([det([row[:i]+row[i+1:]for row in mat[1:]])for mat in v])
 g=interpolate([det(mat)for mat in v])
 print('A degree',len(g)-1, [not value(g,ar.elt(i))for i in [0,-1]])
 assert len(g)==6 and not g[0]
 g=g[1:]
 while not value(g,ar.elt(-1)):
    for i in range(len(g)-1):g[i+1]=g[i+1]-g[i]
    g.pop()
 etale(g,4)
 cop(g,interp(5))
 if tag=='q':cop(g,interp(4))
 print('A',tag,deg(ar.current)*4)
if __name__=='__main__':
 for tag in ['q','j']:
    profile(tag);C(tag);AA(tag)
    if tag=='j':profile(tag);B(tag)

 b15=mul(mul([5,-6,2],[50,-180,225,-120,24]),[-5000,32550,-95250,164075,-183240,137623,-69552,22824,-4416,384])
 profile('p',R([int(ar.coef(ar.elt(v).p,0))for v in b15]));B('p')
 profile('p',R([1000,-6050,15900,-23730,22050,-13093,4860,-1032,96]));C('p')
