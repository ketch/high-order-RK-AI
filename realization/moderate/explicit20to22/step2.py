"""Numerical test [N]: stages of orders 7, 8, 8 on the rational curve, then all possible stages without parameters of orders 8 and 9.   python3 step2.py q [w|p]"""
from step1 import *
import copy
def mdet(M):
    M=[list(r) for r in M]; n=len(M); d=mpf(1)
    for j in range(n):
        k=max(range(j,n),key=lambda i:abs(M[i][j]))
        if M[k][j]==0: return mpf(0)
        if k!=j: M[j],M[k]=M[k],M[j]; d=-d
        d*=M[j][j]
        for i in range(j+1,n):
            a=M[i][j]/M[j][j]; M[i]=[x-a*y for x,y in zip(M[i],M[j])]
    return d
def co(U,f,j): x,_=solve([[b[i] for b in U] for i in range(j+1)],pad(f,j)); return x
def nodes(S,H,verbose=True):
    """stages of order H whose node is a zero of the minors: list of (node, functional, dimension of the space of functionals)"""
    Ul=S.U(H-1); Uh=S.U(H); m=len(Uh); Jf=[co(Uh,J(f),H) for f in Ul]; sf=[co(Uh,tx(f,mpf(0)),H) for f in Ul]; f0=[co(Uh,pad(f,H),H) for f in Ul]
    N=null(Jf,m,mpf(10)**-22); k=len(N)       # functionals that kill J U(H-1)
    M0=[[dot(a,n) for n in N] for a in sf]; M1=[[dot(a,n) for n in N] for a in f0]   # M0 - x M1, rows: elements of U(H-1)
    import random; R=random.Random(3); C=[[mpf(R.randint(-99,99))/37 for _ in range(len(Ul))] for _ in range(k)]
    out=[]
    if len(Ul)<k: return Ul,Uh,N,M0,M1,None
    A=lambda C,M:[[dot(c,[M[i][j] for i in range(len(Ul))]) for j in range(k)] for c in C]
    def det(x): a,b=A(C,M0),A(C,M1); return mdet([[a[i][j]-x*b[i][j] for j in range(k)] for i in range(k)])
    xs=[mpf(i) for i in range(-1,k)]; c=mp.lu_solve(mp.matrix([[x**i for i in range(k+1)] for x in xs]),mp.matrix([det(x) for x in xs])); c=[c[i] for i in range(k,-1,-1)]
    if max(map(abs,c))<mpf(10)**-25: return Ul,Uh,N,M0,M1,'all'
    for t in mp.polyroots(c,maxsteps=500,extraprec=400):
        if abs(mp.im(t))>mpf(10)**-15: out.append((t,None,0)); continue
        t=mp.re(t); Z=null([[M0[i][j]-t*M1[i][j] for j in range(k)] for i in range(len(Ul))],k,mpf(10)**-12); out.append((t,[[dot([N[a][b] for a in range(k)],z) for b in range(m)] for z in Z],len(Z)))
    return Ul,Uh,N,M0,M1,out
def lift(Uh,vals): nu,_=solve([b[1:] for b in Uh],vals,mpf(10)**-20); return [mpf(0)]+nu
def base(q,node,h,verbose=True):
    r=q*(6*q-11)/(12*q*q-12*q-5); D=-(1-q)*(1-r)/(q*r); p,w=(q,r) if node=='p' else (r,q)
    v,om,u,so,z,pp,y,B6,A=setup(D,w); print("D %s w %s p %s (formula %s) A(q) %s"%tuple(mp.nstr(t,8) for t in (D,w,pp,p,A(q)))); p=pp; q=p if node=='p' else w
    S=opening(D,h); js=range(5,10); f,_=func([om,so,u,v,tx(v,0),tx(tx(v,0),0)],[0,0,0,1,w,w*w],7); S.stage(w,7,[mpf(0)]+f); f,_=func(B6+[z,tx(z,0)],[0]*6+[1,p],8); S.stage(p,8,[mpf(0)]+f); f,_=func(B6+[tx(y,q),z],[1,q,q*q,0,0,0,0,0],8); S.stage(q,8,[mpf(0)]+f); print("  12',13',14' built",dims(S,js)); return S,(D,w,p,v,om,u)
def tryall(S,H):
    Ul,Uh,N,M0,M1,out=nodes(S,H); good=[]
    if out is None or out=='all': print("  order",H,": node free",out); return None
    for t,F,k in out:
        if F is None: print("  order",H,"node",mp.nstr(t,10),"complex"); continue
        for c in S.c:
            if abs(t-c)<mpf(10)**-14: t=c
        for f in F:
            T=copy.deepcopy(S)
            try: T.stage(t,H,lift(Uh,f)); print("  order",H,"node",mp.nstr(t,12),"functionals",k,"BUILT",dims(T,range(5,10))); good.append(T)
            except (ValueError,AssertionError) as e: print("  order",H,"node",mp.nstr(t,12),"functionals",k,"fails:",e)
    return good
if __name__=='__main__':
    h=[mpf(x) for x in ('0.31','0.72','0.23','0.41','0.63')]
    for q in ('0.3','-0.45','1.35'):
        for node in 'pw':
            S,_=base(mpf(q),node,h); tryall(S,8)
            for T in tryall(S,9) or []: 
                for H in (8,9): tryall(T,H)
