"""High-precision evaluation (mpmath numbers in numpy object arrays) of the reduced equations, and the full 22-stage tableau.
Independent of fast.py except for the formulas.  Parameters Y = (p,q,a,r10,r11,s11 | c6',c9',r2,r3,rs), C0 = approximate c'.
usage: python3 hp13.py test           (random join point: linear conditions of order 13 hold, trees of higher type fail)
       python3 hp13.py OUT DIGITS FIX C0 Y1 .. Y11     (Newton with Y[FIX] fixed, writes the method)"""
import sys, numpy as np
from mpmath import mp, mpf
M_=lambda x: x if isinstance(x,mpf) else mpf(x)
def arr(x): return np.array([M_(v) for v in x],dtype=object)
def Z(*s): z=np.empty(s,dtype=object); z.fill(mpf(0)); return z
def solve(A,b):
    """Gaussian elimination with partial pivoting; b vector or matrix"""
    A=A.copy(); n=len(A); v=b.ndim==1; b=(b[:,None] if v else b).copy()
    for i in range(n):
        k=max(range(i,n),key=lambda k:abs(A[k,i]))
        if k!=i: A[[i,k]]=A[[k,i]]; b[[i,k]]=b[[k,i]]
        for k in range(i+1,n):
            f=A[k,i]/A[i,i]
            if f!=0: A[k,i:]=A[k,i:]-f*A[i,i:]; b[k]=b[k]-f*b[i]
    x=Z(*b.shape)
    for i in range(n-1,-1,-1): x[i]=(b[i]-A[i,i+1:].dot(x[i+1:]))/A[i,i] if i<n-1 else b[i]/A[i,i]
    return x[:,0] if v else x
RES=[]
def lsq(M,r):
    """consistent overdetermined system: normal equations of the row-scaled system; the misfit is recorded"""
    s=arr([max(abs(v) for v in w) for w in M]); s=arr([v if v>mpf(10)**(-mp.dps//2) else 1 for v in s]); M1=M/s[:,None]; r1=r/s; x=solve(M1.T.dot(M1),M1.T.dot(r1)); RES.append(max(abs(v) for v in M1.dot(x)-r1)/max(max(abs(v) for v in r1),mpf(10)**-30)); return x
def fa(n): return mp.factorial(n)
def be(i,j): return fa(i)*fa(j)/fa(i+j+1)
pw=lambda x,n=6: arr([x**k for k in range(1,n+1)])
D1=lambda C: arr([k*C**(k-1) for k in range(1,7)])
D2=lambda C: arr([0]+[k*(k-1)*C**(k-2) for k in range(2,7)])
ones=lambda n: arr([1]*n)
def shiftJ(f): return arr([f[k]/mpf(k+1) for k in range(1,len(f))])                     # (f J)(t^k), k=1..5
def shiftT(f,c): return f[1:]-c*f[:-1]
class Half:
    """tableau of a half, stages 1..n; rows on stages >= 2 stored with full length 11 (entry of stage 1 is 0)"""
    def __init__(s,c2,c3,c4,mix):
        s.A=Z(11,11); s.c=[mpf(0),c2,c3,c4,c4]; A=s.A; C=c4
        k3=lambda x:pw(x,3); V=solve(np.array([k3(c2),k3(c3),k3(C)],dtype=object).T,arr([C**(k+1)/(k+1) for k in (1,2,3)])); W=solve(np.array([pw(c2,2),pw(c3,2)],dtype=object).T,arr([C**(k+2)/mpf((k+1)*(k+2)) for k in (1,2)]))
        s.special=mix is None
        # V = row of the functional int_0^C on stages 2,3,4; W = V A on stages 2,3
        if s.special:      # c3 = c4/2: V_2 = 0, classical method
            A[2,1]=c3**2/(2*c2); A[3,1]=-4*A[2,1]; A[3,2]=2*C; rs=mpf(0)
        else:
            m3=W[0]*c2**2/2/W[1]; A[2,1]=(m3+c3**2/2)/c2; A[3,1]=(W[0]-V[1]*A[2,1])/V[2]; A[3,2]=W[1]/V[2]; rs=mix
        v=Z(11); v[1:4]=V; u=Z(11); u[3]=rs; u[4]=1-rs
        A[4]=(v-rs*A[3])/(1-rs); A[1,0]=c2
        for i in (2,3,4): A[i,0]=0; A[i,0]=s.c[i]-A[i].sum()
        s.v,s.u=v,u; s.fv=arr([C**(k+1)/(k+1) for k in range(1,7)]); s.fu=pw(C)
    def add(s,c,f,F,R,n,row=None):
        """stage with node c, functional f on t^1.., f(t-c) and f J are combinations of the functionals F (rows R) on degrees 1..n"""
        i=len(s.c); M=np.array([g[:n] for g in F],dtype=object).T; Rm=np.array(R,dtype=object)
        if row is None:
            x=lsq(M,shiftT(f,c)[:n]).dot(Rm); row=Z(11)
            for l in range(1,i): row[l]=x[l]/(s.c[l]-c) if x[l]!=0 else mpf(0)
            row[i]=(f[0]-sum(row[l]*s.c[l] for l in range(1,i)))/c
        g=lsq(M,shiftJ(f)[:n]).dot(Rm); s.A[i]=(g-row[:i].dot(s.A[:i]))/row[i]; s.A[i,0]=0; s.A[i,0]=c-s.A[i].sum(); s.c.append(c); return row
def t7f(p): return 10*p**3-15*p**4+6*p**5
def left(Y,c2r=None):
    """complete left half; functionals in the variable t (not scaled)"""
    p,q,a,r10,r11,s11=Y[:6]; c2r=c2r or mpf(1)/3; H=Half(c2r*a,a/2,a,None); e=lambda i:arr([1 if j==i else 0 for j in range(11)])
    t7=t7f(p); k=range(1,5); M=np.array([[mpf(1),(1/p-1 if j==1 else mpf(j-1)),p**j-t7,mpf(1)/(j+1)] for j in k],dtype=object); t8=solve(M,arr([q**(j+1)/(j+1) for j in k]))[3]
    c7=p*a; fa_=pw(a); n6=D1(a); n6[0]+=a/c7-1; R6=H.add(c7,n6,[H.fu,H.fv],[H.u,H.v],3)
    z7=pw(c7)-t7*fa_; R7=H.add(c7,z7,[H.fu,n6],[H.u,R6],4,row=e(6)-t7*e(4)); z8=pw(q*a)-t8*fa_; R8=H.add(q*a,z8,[H.fu,n6,z7],[H.u,R6,R7],4,row=e(7)-t8*e(4))
    # scaled functionals for stages 9..11, as in fast.py
    Zs=[pw(p)-t7,pw(q)-t8]; Rs=[R7,R8]; nod=[None]*3
    M=np.array([[j*Zs[0][j-2],Zs[0][j-1],Zs[1][j-1]] for j in range(2,6)],dtype=object); r=arr([(j+1)*Zs[0][j-1] for j in range(2,6)]); x9=solve(M[:3],r[:3]); RES.append(abs(M[3].dot(x9)-r[3]))
    for i,c in enumerate((x9[0],r10,r11)):
        m=len(Zs); co=Z(2*m); MM=np.array([[ (j+1)*Zs[l][j-1]-c*j*Zs[l][j-2] for l in range(m)]+[-Zs[l][j-1] for l in range(m)] for j in range(2,6)],dtype=object)
        if i==0: co[0]=mpf(1); co[2]=x9[1]; co[3]=x9[2]
        else:
            J=[1,3,4,5] if i==1 else [4,5,6,7]
            if i==1: co[2]=mpf(1)
            else: co[2]=mp.cos(s11); co[3]=mp.sin(s11)
            x=solve(MM[:,J],-MM.dot(co)); 
            for l,j in enumerate(J): co[j]=x[l]
        f=Z(6); 
        for j in range(1,6): f[j]=(j+1)*sum(co[l]*Zs[l][j-1] for l in range(m))
        f[0]=(f[1]-sum(co[m+l]*Zs[l][0] for l in range(m)))/c; Zs.append(f)
        ft=f*pw(a); Rs.append(H.add(c*a,ft,[g*pw(a) for g in Zs[:-1]],Rs,5))
    W=[0,4,6,7,8,9,10]; t=Z(11); t[4]=mpf(1); h=Z(11); h[7]=mpf(1)
    for i,R in zip(range(6,11),Rs): t[i]=-R[:i].dot(t[:i])/R[i]
    for i,R in zip(range(8,11),Rs[2:]): h[i]=-R[:i].dot(h[:i])/R[i]
    return H,t,h,np.array([f*pw(a) for f in Zs[2:]],dtype=object),W
def ker(M,piv):
    n=M.shape[1]; fr=[j for j in range(n) if j not in piv]; X=solve(M[:,piv],-M[:,fr]); K=Z(len(fr),n)
    for l,j in enumerate(fr):
        K[l,j]=mpf(1)
        for m,k in enumerate(piv): K[l,k]=X[m,l]
    return K
def det3(M): return M[0,0]*(M[1,1]*M[2,2]-M[1,2]*M[2,1])-M[0,1]*(M[1,0]*M[2,2]-M[1,2]*M[2,0])+M[0,2]*(M[1,0]*M[2,1]-M[1,1]*M[2,0])
def evaluate(Y,C0,c2r=None):
    Y=arr(Y); L,t,h,Phi,W=left(Y,c2r); c6,c9,r2,r3,rs=Y[6:]
    G=np.array([[be(i,k) for i in range(1,7)] for k in range(1,7)],dtype=object); V=solve(G,Phi.T).T
    d=lambda j:det3(V[:,[j,1,0]]); co=[6*d(2),12*d(3),20*d(4),30*d(5)]; C=M_(C0)
    for _ in range(60):
        s=(co[0]+C*(co[1]+C*(co[2]+C*co[3])))/(co[1]+C*(2*co[2]+3*C*co[3])); C-=s
        if abs(s)<mpf(10)**(-mp.dps+5): break
    g=arr([0,0,6,12*C,20*C**2,30*C**3]); k1,v1=lsq(np.array([2*V[:,1],V[:,0]],dtype=object).T,-V.dot(g)); ka=C*k1-1; v=C*v1
    Psi=ker(V,[0,1,2])[:2]; z7=D1(C); z7[0]+=ka; d2=D2(C); z3=Z(6); z3[0]=v; z3[1]=2*ka; N=ker(np.array([z7,d2,z3],dtype=object)[:,:5],[1,3,4])
    I=Psi[:,:5].dot(N.T); Jm=Psi[:,1:].dot((N/arr(range(2,7))).T); T=Psi[:,1:].dot(N.T); MJ=solve(I.T,Jm.T).T; MT=solve(I.T,T.T).T
    e=[MJ[0,0]+MJ[1,1],(MJ.dot(MJ))[0,0]+(MJ.dot(MJ))[1,1],(MJ.dot(MT))[0,0]+(MJ.dot(MT))[1,1]]
    n=arr([MJ[1,0],-MJ[0,0]]); n=n/mp.sqrt(n.dot(n)); f10=n.dot(Psi); f11=arr([-n[1],n[0]]).dot(Psi); c10=n.dot(MT).dot(n); c11=MT[0,0]+MT[1,1]-c10
    # right half
    H=Half(r2*C,r3*C,C,rs); f6=D1(C)-pw(C)/C; f6[0]+=C/c6-1; R6=H.add(c6,f6,[H.fu,H.fv],[H.u,H.v],3)
    c7=C/(1-ka/(C/c6-1)); R7=H.add(c7,z7,[H.fu,f6],[H.u,R6],4); sg=-c9/(C-c9); z8=D2(C); z8[1]+=2*sg*ka; z8[0]+=sg*v; R8=H.add(C/(1+sg*ka),z8,[H.fu,f6,z7],[H.u,R6,R7],4)
    f9=D2(C); f9[1]+=2*ka; f9[0]+=v; R9=H.add(c9,f9,[z7,z8],[R7,R8],5); R10=H.add(c10,f10,[z7,z8,f9],[R7,R8,R9],5); R11=H.add(c11,f11,[z7,z8,f9,f10],[R7,R8,R9,R10],5)
    RR=np.array([R7,R8,R9,R10,R11],dtype=object); FR=np.array([z7,z8,f9,f10,f11],dtype=object)
    rhs=RR.copy(); rhs[:,0]=-RR.sum(1); P5=solve(FR[:,:5],rhs).T; P=Z(11,6); P[:,1:]=P5; P[0,0]=mpf(1)
    y=1-arr(H.c); cL=arr(L.c); MM=np.array([[cL[j]**k for j in W] for k in range(6)]+[[t[j] for j in W]],dtype=object)
    mom=lambda i,k: sum(P[i,j]*be(j,k) for j in range(6)); mm=[[mom(i,k) for k in range(8)] for i in range(11)]
    q=np.array([[mm[i][k+1]-y[i]*mm[i][k] for i in range(11)] for k in range(6)]+[[mpf(0)]*11],dtype=object); X=solve(MM,q); rho=Z(11,11)
    for a,j in enumerate(W):
        for i in range(11): rho[i,j]=X[a,i]/(cL[j]-y[i])
    z2=arr([mm[i][0]-rho[i].sum() for i in range(11)]); b1=rho.sum(0); T=-rho.dot(t)/z2; Hh=-rho.dot(h)/z2
    m=Z(11); m[1]=mpf(1); W2=solve(np.array([pw(r2*C,2),pw(r3*C,2)],dtype=object).T,arr([C**3/6,C**4/12])); w=Z(11); w[1:3]=W2
    for i,R in zip(range(2,11),(w,H.v,H.u,R6,R7,R8,R9,R10,R11)): m[i]=-R[:i].dot(m[:i])/R[i]
    sT=max(abs(v) for v in T); e+=[T[0]]+[r.dot(T)/max(abs(v) for v in r) for r in RR]+[b1.dot(h*h)+z2.dot(Hh*Hh),m.dot(rho).dot(t*t)+(m*z2).dot(T*T)]
    return dict(e=arr(e),C=C,L=L,H=H,rho=rho,z2=z2,b1=b1,t=t,T=T,y=y,W=W,mm=mm,P=P)
def tableau(D):
    """Lemma 3 of checks/one_more_pattern/CHECK.md: A21 from (b u_i) A (v eta) = <om_i J v^>"""
    L,H,rho,z2,W=D['L'],D['H'],D['rho'],D['z2'],D['W']; A1=L.A; B=H.A; ZZ=[1,2,3,5]; cL=arr(L.c); t=D['t']; mm=D['mm']; A2=B.T; K=Z(11,11); rA=rho.dot(A1)
    K[:,ZZ]=-rA[:,ZZ]
    cols=[cL**k if k else ones(11) for k in range(6)]+[t]; rhs=Z(7,11); MM=np.array([[x[j] for j in W] for x in cols],dtype=object)
    for a,x in enumerate(cols):
        right=arr([mm[i][a] for i in range(11)])-rho.dot(x) if a<6 else -rho.dot(x)
        full=(arr([mm[i][a+1]/(a+1) for i in range(11)]) if a<6 else Z(11))-rA.dot(x)-A2.dot(right); rhs[a]=full-K[:,ZZ].dot(x[ZZ])
    X=solve(MM,rhs)
    for a,j in enumerate(W): K[:,j]=X[a]
    A=Z(22,22); A[:11,:11]=A1; o=list(range(10,-1,-1))
    for s,i in enumerate(o):
        A[11+s,:11]=K[i]/z2[i]
        for u,k in enumerate(o):
            if u<s: A[11+s,11+u]=A2[i,k]*z2[k]/z2[i]
    b=np.concatenate([D['b1'],z2[o]]); c=np.concatenate([cL,D['y'][o]]); return A,b,c
def caterpillars(A,b,c,N=12):
    """largest error for words of each length"""
    X=[(ones(len(b)),mpf(1),0)]; out=[]
    for l in range(N+1):
        out.append(max(abs(b.dot(x)-q/(d+1)) for x,q,d in X))
        if l<N: X=[(A.dot(x),q/(d+1),d+1) for x,q,d in X]+([(c*x,q,d+1) for x,q,d in X] if True else [])
    return out
def trees(A,b,N,Nmax=None):
    """all rooted trees up to order N: per order (number, number failing, max error)"""
    T={1:[()]}; phi={}; gam={(1,0):1}; s=len(b); out=[]
    def forests(n,mx):
        # multisets of (order,index) with total n, nonincreasing
        if n==0: yield (); return
        for o in range(min(n,mx[0]),0,-1):
            top=len(T[o])-1 if o<mx[0] else min(mx[1],len(T[o])-1)
            for i in range(top,-1,-1):
                for r in forests(n-o,(o,i)): yield ((o,i),)+r
    for n in range(1,N+1):
        if n>1: T[n]=list(forests(n-1,(n-1,10**9)))
        bad=0; m=mpf(0)
        for i,f in enumerate(T[n]):
            x=ones(s); g=n
            for ch in f: x=x*phi[ch]; g*=gam[ch]
            gam[n,i]=g
            if n<N: phi[n,i]=A.dot(x)
            er=abs(b.dot(x)-mpf(1)/g); m=max(m,er); bad+=er>mpf(10)**(-mp.dps//3)
        out.append((n,len(T[n]),bad,mp.nstr(m,3)))
    return out
def newton(Y,C0,fix,digits):
    free=[j for j in range(11) if j!=fix]; Y=arr(Y); mp.dps=40; C=M_(C0); sel=None; dps=30; J=None
    for it in range(60):
        mp.dps=dps+25; D=evaluate(Y,C); C=D['C']; e=D['e']
        if it<10 or J is None:
            h=mpf(10)**(-min(dps//3,30)); cols=[]
            for j in free: Y1=Y.copy(); Y1[j]+=h; Y2=Y.copy(); Y2[j]-=h; cols.append((evaluate(Y1,C)['e']-evaluate(Y2,C)['e'])/(2*h))
            J=np.array(cols,dtype=object).T
            if sel is None: n=[3,4,5,6,7,8]; Jf=J.astype(float); Jf/=np.abs(Jf).max(1)[:,None]; best=max(n,key=lambda k:np.linalg.svd(np.delete(Jf,k,0))[1][-1]); sel=[k for k in range(11) if k!=best]
        d=solve(J[sel],-e[sel]); st=max(abs(v) for v in d); print('it',it,'digits',dps,'max|e|',mp.nstr(max(abs(v) for v in e),3),'step',mp.nstr(st,3),flush=True)
        for k,j in enumerate(free): Y[j]+=d[k]*min(1,mpf('.05')/st)
        if st<mpf(10)**(-digits-5): return Y,C
        dps=min(digits+20,max(dps,int(-1.8*mp.log10(st)) if st<1 else 30))
    raise RuntimeError('no convergence')
def write(fn,A,b,digits,head):
    with open(fn,'w') as f:
        f.write(head)
        for i in range(22):
            for j in range(i):
                if abs(A[i,j])>mpf(10)**(-digits*2//3): f.write('a %d %d %s\n'%(i+1,j+1,mp.nstr(A[i,j],digits)))
        for i in range(22): f.write('b %d %s\n'%(i+1,mp.nstr(b[i],digits) if abs(b[i])>mpf(10)**(-digits*2//3) else '0'))
if __name__=='__main__':
    if sys.argv[1]=='test':
        # a join point in double precision, refined in (p,q,a) with the other unknowns fixed
        mp.dps=50; L0=[1.60477,-0.37486,0.34449,1.92045,0.96793,3.3614]; C=0.62907431; Y=arr(L0+[-0.24083,1.05026,-0.22404,-0.13072,-0.5349])
        for it in range(40):
            e=evaluate(Y,C)['e'][:3]; J=Z(3,3); h=mpf(10)**-18
            for j in range(3): Y1=Y.copy(); Y1[j]+=h; J[:,j]=(evaluate(Y1,C)['e'][:3]-e)/h
            d=solve(J,-e); Y[:3]+=d; st=max(abs(v) for v in d)
            if st<mpf(10)**-42: break
        RES.clear(); D=evaluate(Y,C); print('steps',it,'join residual',mp.nstr(max(abs(v) for v in D['e'][:3]),3),'misfit of the consistent systems',mp.nstr(max(RES),3)); print('tree equations',[mp.nstr(v,4) for v in D['e'][3:]])
        A,b,c=tableau(D); print('row sums',mp.nstr(max(abs(A[i].sum()-c[i]) for i in range(22)),3),'strictly lower',all(A[i,j]==0 for i in range(22) for j in range(i,22))); print('caterpillars by length',[mp.nstr(v,2) for v in caterpillars(A,b,c,12 if len(sys.argv)>2 else 9)])
        for r in trees(A,b,int(sys.argv[2]) if len(sys.argv)>2 else 9): print('order %d trees %d failing %d max %s'%r)
