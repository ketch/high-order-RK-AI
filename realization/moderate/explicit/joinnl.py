"""Nonlinear joining. First part: A1 (n1 stages) with all functionals on P_K available as rows of order K (forests of degree <= K).
Second part: linear system (At, ct, zt), reversed: A2, X2, b2. Unknown: scaled columns. See NOTES.md."""
from modp import *
def reverse(At,ct,zt): return At.T[::-1,::-1].copy(),np.array([(1-int(c))%P for c in ct][::-1],np.int64),np.array(zt[::-1],np.int64)%P
def join(A1,K,A2,X2,b2,p,ex=None,M=60,seed=0,verbose=True):
    """ex: forests of degree <= ex are exact on the second part (trees of size <= ex). Default K (v=K+1); ex=K+1: v=K+2."""
    n1,n2=len(A1),len(A2); ex=K if ex is None else ex; rnd=np.random.default_rng(seed)
    assert 2*(ex+1)>p-1
    F,T=forest_spans(A1,ex-1); G=functionals(F,ex-1,n1)       # rows of order ex-1
    R,pv=rref(G[:,::-1]); R=R[:,::-1]                          # echelon with respect to the functional part
    nf=sum(1 for q in pv if q<ex); assert nf==ex,("functionals of order",ex-1,nf)
    D=np.zeros((ex,n1),np.int64)
    for i in range(ex): d=ex-1-int(pv[i]); D[d]=R[i,:n1]; assert R[i,n1+d]==1 and np.count_nonzero(R[i,n1:])==1
    N=R[ex:,:n1]; m=len(N); nu=n2+n2*m+n1                     # unknowns z, beta, b1
    if verbose: print("n1",n1,"n2",n2,"K",K,"exact up to",ex,"null rows",m,"unknowns",nu)
    # Bz[s] = sum_k theta_k BT[s,k,:]
    BT=np.zeros((n2,nu,n1),np.int64)
    pw=[np.ones(n2,np.int64)]
    for d in range(p+1): pw.append(pw[-1]*X2%P)
    for d in range(ex):
        C=np.diag(pw[d+1]*int(IV[d+1])%P)-A2*pw[d][None,:]%P; C%=P                   # n2 x n2, coefficient of z
        BT[:,:n2,:]=(BT[:,:n2,:]+C[:,:,None]*D[d][None,None,:])%P
    for s in range(n2): BT[s,n2+s*m:n2+(s+1)*m,:]=N
    BTf=BT.reshape(n2*nu,n1)
    def zpow(d,c): t=np.zeros((n2,nu),np.int64); t[np.arange(n2),np.arange(n2)]=pw[d]*c%P; return t
    # random elements: forests of degree d: (w1, c, tau)
    W=[(np.ones((1,n1),np.int64),np.ones(1,np.int64),[zpow(0,1)])]; Tr=[None]; eqs=[];rhs=[]
    def add_eq(w1,c,tau,d):
        e=mul(b2[None,:],tau)[0]; e[-n1:]=(e[-n1:]+w1)%P; eqs.append(e); rhs.append(int(c)*int(IV[d+1])%P)
    for i in range(1): add_eq(W[0][0][0],1,W[0][2][0],0)
    for d in range(1,p):
        w1,c,tau=W[d-1]; t1=mul(w1,A1.T.copy()); tc=c*int(IV[d])%P; tt=[]
        for i in range(len(c)):
            if d<=ex: tt.append(zpow(d,int(tc[i])))
            else: tt.append((mul(BTf,w1[i][:,None].copy()).reshape(n2,nu)+mul(A2,tau[i]))%P)
        Tr.append((t1,tc,tt))
        k=M if d>1 else 1; nw1=np.zeros((k,n1),np.int64); nc=np.zeros(k,np.int64); nt=[np.zeros((n2,nu),np.int64) for _ in range(k)]
        for a in range(k):
            for i in range(1,d+1):
                for _ in range(1 if i<d else 2):
                    x=int(rnd.integers(len(Tr[i][1]))); y=int(rnd.integers(len(W[d-i][1]))); r=int(rnd.integers(1,P))
                    nw1[a]=(nw1[a]+r*(Tr[i][0][x]*W[d-i][0][y]%P))%P; cc=int(Tr[i][1][x])*int(W[d-i][1][y])%P; nc[a]=(nc[a]+r*cc)%P
                    if d<=ex or (i<=ex and d-i<=ex): q=zpow(d,r*cc%P)
                    elif i>ex: q=Tr[i][2][x]*pw[d-i][:,None]%P*(int(W[d-i][1][y])*r%P)%P
                    else: q=W[d-i][2][y]*pw[i][:,None]%P*(int(Tr[i][1][x])*r%P)%P
                    nt[a]=(nt[a]+q)%P
        W.append((nw1,nc,nt))
        for a in range(k): add_eq(nw1[a],nc[a],nt[a],d)
    E=np.array(eqs); r=np.array(rhs,np.int64)
    x,Nl=solve(E,r)
    if x is None:
        if verbose: print("   equations",len(E),"rank",len(rref(E)[1]),": inconsistent")
        return None
    rk=len(rref(E)[1]); x=(x[:,0]+mul(rnd.integers(1,P,size=(1,len(Nl))).astype(np.int64),Nl)[0])%P if len(Nl) else x[:,0]
    z=x[:n2]; zfree=[int(i) for i in range(n2) if len(Nl) and Nl[:,i].any()]
    if verbose: print("   equations",len(E),"rank",rk,"solution space",len(Nl),"z=0 at",[int(i) for i in np.nonzero(z==0)[0]],"z free:",len(zfree))
    if (z==0).any(): return "z=0"
    Bz=np.zeros((n2,n1),np.int64)
    for s in range(n2): Bz[s]=mul(x[None,:],BT[s])[0]
    iz=np.array([inv(a) for a in z],np.int64); n=n1+n2; A=np.zeros((n,n),np.int64); A[:n1,:n1]=A1; A[n1:,:n1]=Bz*iz[:,None]%P; A[n1:,n1:]=A2*z[None,:]%P*iz[:,None]%P
    return A,np.concatenate([x[-n1:],b2*z%P])
