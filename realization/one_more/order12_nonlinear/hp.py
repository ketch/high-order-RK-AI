"""High-precision construction (python-flint, ball arithmetic) of 19-stage methods of order 12 on branch K-II x hat-A-I.
Unknowns u = (p,q,c9,a,c10,r2,r3,r6,rs), c11 fixed.  Equations (the ninth is redundant):
 F1: A t in <t,ct,h> at stage 9; F2, F3: cL(c) in <t,ct,h> at stages 9 and 10; F4, F5: the reflected functional of stage 11 acts as D^2 + ka d^2 + v d;
 F6: t_19; F7, F8: sum b t^2, sum b c t^2; F9: sum b t h.
Rows of redundant linear systems are selected once in double precision (dictionary SEL) and the others are ignored.
usage: python3 hp.py OUT DIGITS c11 u1 .. u9"""
import sys, numpy as np, scipy.linalg as sl, time, json
from flint import arb, arb_mat, ctx, fmpq
from math import factorial as ff
from fastjoin_words import WORDS_ALL
SEL={}
def A_(x): return x if isinstance(x,arb) else arb(x)
def solve(name,M,r,rows=None):
    """M list of rows (arb), r list; solves the selected square subsystem"""
    n=len(M[0])
    if name not in SEL:
        D=np.array([[float(x.mid()) for x in w] for w in M]); s=np.abs(D).max(1); D[s<1e-12]=0; s[s<1e-12]=1; D=D/s[:,None]; D=D/np.linalg.norm(D,axis=0)
        SEL[name]=sorted(int(i) for i in sl.qr(D.T,pivoting=True,mode='r')[1][:n])
    S=SEL[name]; X=arb_mat([M[i] for i in S]).solve(arb_mat([[r[i]] for i in S])); return [X[i,0] for i in range(n)]
def dot(a,b): 
    s=arb(0)
    for x,y in zip(a,b): s+=x*y
    return s
def legL():
    # t L_6'(t), coefficients t^0..t^6
    c=[0]*7
    for k in range(7): c[k]=(-1)**(6-k)*(ff(6+k)//(ff(k)**2*ff(6-k)))
    return [0]+[k*c[k] for k in range(1,7)]
TL=legL()
def pv(c,x):
    s=arb(0)
    for a in reversed(c): s=s*x+a
    return s
def BEq(i,j): return arb(fmpq(ff(i)*ff(j),ff(i+j+1)))      # at the current precision
def words(A,c,K):
    n=len(c); lev=[([arb(1)]*n,[arb(1)])]; out=[lev[0]]
    for k in range(1,K+1):
        new=[]
        for x,p in lev:
            new.append(([dot(r,x) for r in A],[arb(0)]+[v/(i+1) for i,v in enumerate(p)]))
            if k>1: new.append(([u*v for u,v in zip(c,x)],[arb(0)]+p))
        lev=new; out+=lev
    return out
def left(u,c11):
    p,q,c9,a,c10=u; c7,c8=p*a,q*a; c2=a/3; c=[arb(0),c2,a/2,a,a,c7,c7,c8,c9*a,c10*a,c11]
    A=[[arb(0)]*11 for _ in range(11)]; A[1][0]=c2; a32=c[2]**2/(2*c2); A[2][1]=a32; A[3][1]=-4*a32; A[3][2]=2*a; A[4][2]=2*a/3; A[4][3]=a/6
    for i in (2,3,4): A[i][0]=c[i]-sum(A[i][1:i],arb(0))
    n6=-8*c7**2*(c7-a)/a**3; n=[arb(0)]*11; n[2],n[3],n[5]=arb(1),arb(-4),n6
    pw=lambda k:[x**k for x in c]
    q3=dot(A[2],pw(2))-c[2]**3/3
    M=[pw(0)[:5],pw(1)[:5],pw(2)[:5],n[:5],[arb(int(j==1)) for j in range(5)]]
    X=arb_mat(M).solve(arb_mat([[c7],[c7**2/2],[c7**3/3+q3*n6],[-(c7-a/2)*n6],[n6*a32]]))
    for j in range(5): A[5][j]=X[j,0]
    cn=[x*y for x,y in zip(c,n)]; ccn=[x*y for x,y in zip(c,cn)]; t=[arb(0)]*11; P4,P5=pw(4),pw(5)
    t[4]=dot(A[4],P4)-a**5/5; xi=dot(A[4],cn)/t[4]
    def row(i,eqs,J):
        M=[[e[0][j] for j in J] for e in eqs]; X=arb_mat(M).solve(arb_mat([[e[1]] for e in eqs]))
        for k,j in enumerate(J): A[i][j]=X[k,0]
        t[i]=dot(A[i],P4)-c[i]**5/5
    bas=lambda x:[(pw(k),x**(k+1)/(k+1)) for k in range(4)]+[(n,arb(0))]
    rel5=lambda x:([u-xi*v for u,v in zip(cn,P4)],-xi*x**5/5)
    row(6,bas(c7),[0,2,3,4,5]); row(7,bas(c8)+[rel5(c8)],[0,2,3,4,5,6])
    B=arb_mat([[t[i],c[i]*t[i],dot(A[i],ccn)] for i in (4,6,7)])
    co=lambda v:(lambda X:[X[k,0] for k in range(3)])(B.solve(arb_mat([[x] for x in v])))
    ab=co([dot(A[i],P5)-c[i]**6/6 for i in (4,6,7)]); lb=co([pv(TL,c[i]) for i in (4,6,7)]); gb=co([dot(A[i],t) for i in (4,6,7)])
    def rel(col,rhs0,k,x): w=k[0]+k[1]*x; return ([u-w*v-k[2]*z for u,v,z in zip(col,P4,ccn)],rhs0-w*x**5/5)
    tt=lambda:list(t)
    def err(i,col,rhs0,k): x=c[i]; return dot(A[i],col)-rhs0-(k[0]+k[1]*x)*t[i]-k[2]*dot(A[i],ccn)
    z=[arb(0)]*11; F=[]
    x=c[8]; row(8,bas(x)+[rel5(x),rel(P5,x**6/6,ab,x)],[0,2,3,4,5,6,7]); F+=[err(8,tt(),arb(0),gb),err(8,z,-pv(TL,x),lb)]
    x=c[9]; row(9,bas(x)+[rel5(x),rel(P5,x**6/6,ab,x),rel(tt(),arb(0),gb,x)],[0,2,3,4,5,6,7,8]); F+=[err(9,z,-pv(TL,x),lb)]
    x=c[10]; row(10,bas(x)+[rel5(x),rel(P5,x**6/6,ab,x),rel(tt(),arb(0),gb,x),rel(z,-pv(TL,x),lb,x)],[0,2,3,4,5,6,7,8,9])
    # Pi11: P in tP_4 with P(c_i) = P(a) t_i/t_5, i = 7..10, normalized by the coefficient of t^5
    M=[];r=[]
    for i in (6,7,8,9):
        w=[c[i]**k-a**k*t[i]/t[4] for k in range(1,6)]; M.append(w[:4]); r.append([-w[4]])
    X=arb_mat(M).solve(arb_mat(r)); Pi=[X[k,0] for k in range(4)]+[arb(1)]
    return A,c,t,n,Pi,F
def right(Pi,c11,r2,r3,r6,rs):
    f=[dot(Pi,[BEq(i,j) for j in range(1,6)]) for i in range(1,6)]; f.append(-dot(f,TL[1:6])/TL[6])
    h=[f[2]/6,f[3]/12,f[4]/20,f[5]/30]; F=[h[1]/h[0]-h[2]/h[1],h[2]/h[1]-h[3]/h[2]]; cp=h[2]/h[1]
    psi=[f[k]/(k+1) for k in range(1,6)]; C=psi[3]/(4*cp**3); ka=psi[0]/C-1; x=1-c11
    c6=r6; c7=cp/(1-ka/(cp/c6-1)); c8=cp/(1-x/(cp-x)*ka); c2,c3=r2*cp,r3*cp; c=[arb(0),c2,c3,cp,cp,c6,c7,c8]; A=[[arb(0)]*8 for _ in range(8)]
    S=lambda M,r:(lambda X:[X[k,0] for k in range(len(r))])(arb_mat(M).solve(arb_mat([[v] for v in r])))
    u3=S([[c2**k,c3**k,cp**k] for k in (1,2,3)],[cp**(k+1)/(k+1) for k in (1,2,3)]); u2=S([[c2**k,c3**k] for k in (1,2)],[cp**(k+2)/((k+1)*(k+2)) for k in (1,2)])
    m3=u2[0]*c2**2/2/u2[1]; A[1][0]=c2; A[2][1]=(m3+c3**2/2)/c2; A[3][1]=(u2[0]-u3[1]*A[2][1])/u3[2]; A[3][2]=u2[1]/u3[2]
    for j in (1,2,3): A[4][j]=(u3[j-1]-rs*A[3][j])/(1-rs)
    for i in (2,3,4): A[i][0]=c[i]-sum(A[i][1:i],arb(0))
    for i in (5,6,7):
        K,piv=(3,[1,2,3]) if i==5 else (4,[1,2,3,4,5]); M=[];r=[]; Ai=[w[:i] for w in A[:i]]
        for y,p in words(Ai,c[:i],K):
            g=[v-pv(p,w) for v,w in zip(y,c)]; qn=[arb(0)]+[v/(k+1) for k,v in enumerate(p)]; Ay=[dot(w,y)-pv(qn,z) for w,z in zip(Ai,c)]
            M.append(y+[-Ay[j] for j in piv]); r.append(pv(qn,c[i])); M.append([arb(0)]*i+[(c[i]-c[j])*g[j] for j in piv]); r.append(arb(0))
        if i==7:
            # zeta8 must kill the polynomials killed by psi and f[1:]-x f: three vectors y
            T=[psi,[f[k+1]-x*f[k] for k in range(5)]]; X=arb_mat([w[:2] for w in T]).solve(arb_mat([[-v for v in w[2:]] for w in T]))
            for k in range(3):
                y=[X[0,k],X[1,k]]+[arb(int(j==k)) for j in range(3)]; ff_=lambda v:sum((y[j]*v**(j+1) for j in range(5)),arb(0))
                M.append([arb(0)]*7+[-ff_(c[j]) for j in piv]); r.append(-ff_(c[7]))
        X=solve('R%d'%i,M,r)
        for j in range(i): A[i][j]=X[j]
    return A,c,F
def join(A1,c1,B,d):
    n1,n2=len(c1),len(d); A2=[[B[n2-1-j][n2-1-i] for j in range(n2)] for i in range(n2)]; c2=[1-x for x in reversed(d)]; nu=n1+n2+n1*n2
    if 'J' not in SEL:
        import fastjoin as fj
        fl=lambda M:np.array([[float(x.mid()) for x in w] for w in M]); M,r=fj.system(fl(A1),np.array([float(x.mid()) for x in c1]),fl(A2),np.array([float(x.mid()) for x in c2]),None)
        M=M/np.abs(M).max(1)[:,None]; M=M/np.linalg.norm(M,axis=0); SEL['J']=sorted(int(i) for i in sl.qr(M.T,pivoting=True,mode='r')[1][:nu])
    rows=[];rhs=[]; memo={}
    def col(w):      # column on block 1 and moment polynomial
        if w not in memo:
            if not w: memo[w]=([arb(1)]*n1,(fmpq(1),0))
            else:
                x,(m,k)=col(w[1:]); memo[w]=([dot(r,x) for r in A1],(m/(k+1),k+1)) if w[0]==0 else ([u*v for u,v in zip(c1,x)],(m,k+1))
        return memo[w]
    mr={}
    def rowv(w):     # row 1*w on block 2
        if w not in mr:
            if not w: mr[w]=[arb(1)]*n2
            else:
                y=rowv(w[:-1]); mr[w]=[dot(y,[A2[i][j] for i in range(n2)]) for j in range(n2)] if w[-1]==0 else [u*v for u,v in zip(y,c2)]
        return mr[w]
    for k in SEL['J']:
        E=[arb(0)]*nu
        if k<4095:
            w=WORDS_ALL[k]; x,(m,dg)=col(w); E[:n1]=x; E[n1:n1+n2]=rowv(w)
            for s in range(len(w)):
                if w[s]==0:
                    y=rowv(w[:s]); v=col(w[s+1:])[0]
                    for i in range(n2):
                        for j in range(n1): E[n1+n2+i*n1+j]+=y[i]*v[j]
            rhs.append([arb(m/(dg+1))])
        else:
            i=k-4095
            for j in range(n1): E[n1+n2+i*n1+j]=arb(1)
            for j in range(n2): E[n1+j]=A2[i][j]-(c2[i] if i==j else 0)
            rhs.append([arb(0)])
        rows.append(E)
    X=arb_mat(rows).solve(arb_mat(rhs),algorithm='precond'); z=[X[i,0] for i in range(nu)]; e2=z[n1:n1+n2]; N=n1+n2; A=[[arb(0)]*N for _ in range(N)]
    for i in range(n1):
        for j in range(i): A[i][j]=A1[i][j]
    for i in range(n2):
        for j in range(n1): A[n1+i][j]=z[N+i*n1+j]/e2[i]
        for j in range(i): A[n1+i][n1+j]=A2[i][j]*e2[j]/e2[i]
    return A,z[:n1]+e2,c1+c2
def F(u,c11,full=False):
    u=[A_(x) for x in u]; A1,c1,t,n,Pi,F1=left(u[:5],c11); B,d,F2=right(Pi,c11,u[5],u[6],u[7],u[8]); A,b,c=join(A1,c1,B,d)
    P4=[x**4 for x in c]; n=n+[arb(0)]*8; ccn=[x*x*y for x,y in zip(c,n)]; t=[dot(A[i],P4)-c[i]**5/5 for i in range(19)]; h=[dot(A[i],ccn) for i in range(19)]
    for i in (0,1,2,3,5): t[i]=h[i]=arb(0)
    k=t[4]; t=[x/k for x in t]; h=[x/k for x in h]; bt=[x*y for x,y in zip(b,t)]
    R=F1+F2+[t[18],dot(bt,t),dot(bt,[x*y for x,y in zip(c,t)]),dot(bt,h)]
    return (R,A,b,c,t) if full else R
FREE=[0,1,2,3,4,6,7,8]      # r2 (index 5) is fixed; F9 follows from F2, F3, F6, F7, F8 and is not imposed
def newton(u,c11,digits,log=print):
    ctx.dps=2*digits+100; u=[arb(x) if isinstance(x,str) else x for x in u]; dps=40
    for it in range(40):
        ctx.dps=dps+30; u=[x.mid() for x in u]; r=[x.mid() for x in F(u,c11)]
        s=arb(10)**(-min(dps//3,40)); cols=[]
        if it<6:
            for j in FREE:
                y=list(u);y[j]=u[j]+s;z=list(u);z[j]=u[j]-s; p=F(y,c11);q=F(z,c11); cols.append([((p[i]-q[i])/(2*s)).mid() for i in range(8)])
            J=arb_mat([[cols[j][i] for j in range(8)] for i in range(8)])
        d=J.solve(arb_mat([[-x] for x in r[:8]])); st=max(abs(d[i,0]) for i in range(8)).mid()
        log('it',it,'dps',dps,'|F1..8| %s F9 %s |du| %s'%(max(abs(x) for x in r[:8]).str(3,radius=False),r[8].str(3,radius=False),st.str(3,radius=False)),flush=True)
        for k,j in enumerate(FREE): u[j]=(u[j]+d[k,0]).mid()
        if st<arb(10)**(-digits-5): return u
        dps=min(digits+30,dps*2)
    raise RuntimeError('no convergence')
def alltrees(A,b,N):
    from trees import build_trees
    T=build_trees(N); ph={};ga={};out=[]
    for n in range(1,N+1):
        m=arb(0)
        for i,t in enumerate(T[n]):
            x=[arb(1)]*19; g=n
            for ch in t: x=[p*q for p,q in zip(x,ph[ch])]; g*=ga[ch]
            ga[n,i]=g
            if n<N: ph[n,i]=[dot(r,x) for r in A]
            e=abs(dot(b,x)-arb(fmpq(1,g))); m=max(m,e.mid())
        out.append((n,len(T[n]),m.str(3,radius=False)))
    return out
if __name__=='__main__':
    out=sys.argv[1]; D=int(sys.argv[2]); ctx.dps=2*D+100; c11=arb(fmpq(*map(int,sys.argv[3].split('/')))); u=sys.argv[4:13]
    t0=time.time(); u=newton(u,c11,D); ctx.dps=D+60; R,A,b,c,t=F(u,c11,True); print('time',time.time()-t0)
    print('sum-of-row check',max(abs(sum(A[i],arb(0))-c[i]) for i in range(19)).str(3,radius=False))
    with open(out,'w') as f:
        f.write('# explicit Runge-Kutta method, 19 stages, order 12 (all rooted trees), branch K-II x hat-A-I; c11 = %s\n# parameters u = %s\n'%(sys.argv[3],' '.join(x.mid().str(D,radius=False) for x in u)))
        for i in range(19):
            for j in range(i):
                if not (A[i][j].contains(0) and abs(A[i][j])<arb(10)**(-D//2)): f.write('a %d %d %s\n'%(i+1,j+1,A[i][j].mid().str(D,radius=False)))
        for i in range(19): f.write('b %d %s\n'%(i+1,b[i].mid().str(D,radius=False)))
    print('c',[x.str(8,radius=False) for x in c]); print('b',[x.str(5,radius=False) for x in b]); print('max|a|',max(abs(x) for w in A for x in w).str(6,radius=False))
    A=[[x.mid() for x in w] for w in A]; b=[x.mid() for x in b]
    for r in alltrees(A,b,13): print('order %d trees %d max residual %s'%r)
