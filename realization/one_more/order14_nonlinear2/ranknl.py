"""At complete tableaux of type T2 modulo q: tangent space of all word conditions (length <= 13), and rank of the derivative of the tree conditions of orders 13, 14 on it.
ranknl.py q file [number]"""
import sys, numpy as np
from t2modp import *
def rr(M,p):
    """row echelon form modulo p (numpy)"""
    M=M%p; k=0; pv=[]
    for c in range(M.shape[1]):
        z=np.nonzero(M[k:,c])[0]
        if len(z)==0: continue
        i=k+z[0]; M[[k,i]]=M[[i,k]]; M[k]=M[k]*pow(int(M[k,c]),-1,p)%p; f=M[:,c].copy(); f[k]=0; nz=np.nonzero(f)[0]; M[nz]=(M[nz]-np.outer(f[nz],M[k]))%p; pv.append(c); k+=1
        if k==M.shape[0]: break
    return M[:k],pv
def tangent(A,b,p,L=13):
    """basis of the kernel of the derivative of b w 1 = <w^>, |w| <= L, c = A1, in the variables a_ij (j<i), b_i"""
    n=len(b); A=np.array(A,dtype=np.int64); b=np.array(b,dtype=np.int64); c=A.sum(1)%p; C=np.diag(c); I=[(i,j) for i in range(n) for j in range(i)]; ii=np.array([x[0] for x in I]); jj=np.array([x[1] for x in I]); N=len(I)
    cols={(): np.ones(n,dtype=np.int64)}; rows={():b}; W=[()]; lev=[()]
    for l in range(L):
        new=[]
        for w in lev:
            for Z in (0,1): v=(Z,)+w; cols[v]=(A@cols[w] if Z==0 else c*cols[w])%p; r=w+(Z,); rows[r]=(rows[w]@A if Z==0 else rows[w]*c)%p; new.append(v)
        lev=new; W+=new
    B=np.zeros((0,N+n),dtype=np.int64); buf=[]
    for w in W:
        g=np.zeros(N,dtype=np.int64)
        for k in range(len(w)):
            u=rows[w[:k]]; v=cols[w[k+1:]]; g+= u[ii]*(v[jj] if w[k]==0 else v[ii])%p
        buf.append(np.concatenate([g%p,cols[w]]))
        if len(buf)==400: B,pv=rr(np.vstack([B]+buf),p); buf=[]
    B,pv=rr(np.vstack([B]+buf),p); fr=[k for k in range(N+n) if k not in set(pv)]; K=np.zeros((len(fr),N+n),dtype=np.int64)
    for a,f in enumerate(fr):
        K[a,f]=1
        for r,q in zip(B,pv): K[a,q]=-r[f]%p
    return K,I
def treeder(A,b,K,I,p,Nmax):
    """for each order: (number of trees, violated, rank of the derivatives along K of all trees of this order and below)"""
    n=len(b); d=len(K); A=np.array(A,dtype=np.int64); b=np.array(b,dtype=np.int64); dA=np.zeros((d,n,n),dtype=np.int64)
    for k,(i,j) in enumerate(I): dA[:,i,j]=K[:,k]
    db=K[:,len(I):]; T=[]; out=[]; R=np.zeros((0,d),dtype=np.int64)
    def forests(m,mx):
        if m==0: yield 1,np.ones(n,dtype=np.int64),np.zeros((d,n),dtype=np.int64); return
        for i in range(mx,-1,-1):
            o,g,v,dv=T[i]
            if o>m: continue
            for gg,x,dx in forests(m-o,i): yield gg*g%p,x*v%p,(dx*v+x*dv)%p
    for q in range(1,Nmax+1):
        new=[]; cn=bad=0; D=[]
        for gg,x,dx in forests(q-1,len(T)-1):
            cn+=1; bad+=int((int(b@x%p)*gg*q-1)%p!=0); D.append((db@x+dx@b)%p)
            if len(D)>2000: R,_=rr(np.vstack([R]+D),p); D=[]
            if q<Nmax: new.append((q,gg*q%p,A@x%p,(np.einsum('kij,j->ki',dA,x)+dx@A.T)%p))
        if D: R,_=rr(np.vstack([R]+D),p)
        T+=new; out.append((q,cn,bad,len(R)))
    return out
if __name__=='__main__':
    q=int(sys.argv[1]); num=int(sys.argv[3]) if len(sys.argv)>3 else 1; F=Fp(q,7); done=0
    L=[l for l in open(sys.argv[2]) if l.startswith('SOL clean')]
    for l in L:
        for rep in range(num):
            T,i=complete(F,l,200)
            if T is None: print('not built:',i); continue
            A,b=ordinary(F,T); K,I=tangent(A,b,q); print(l.split('|')[0],l.split('|')[1],'\n  nodes',T[1],'\n  violated words',sum(caterpillars(F,T,13)),' tangent dimension of the word conditions:',len(K),flush=True)
            print('  (order, trees, violated, rank of derivative):',treeder(A,b,K,I,q,int(sys.argv[4]) if len(sys.argv)>4 else 13),flush=True)
