"""Theorem 3 (joining two lower triangular systems under the orthogonality condition), as an algorithm.
join(A1,At,p): A1 the first block (c = A1 1), At the second system before reflection (ct = At 1). Returns (A,b) of linear order >= p, or raises Fail."""
from core import *
def join(A1,At,p):
    n1,n2=len(A1),len(At); c1,ct=rsum(A1),rsum(At); c2=(1-ct[::-1])%P; A2=At.T[::-1,::-1].copy()
    if set(map(int,c1))&set(map(int,c2)): raise Fail("common node")
    right=stacked(At,p-1)                                  # (column, polynomial in 1-t) <-> (row b2 u(A2,C2), polynomial of the row)
    from math import factorial as F
    be=np.array([[F(d)%P*(F(m)%P)%P*inv(F(d+m+1))%P for m in range(p)] for d in range(p)],dtype=DT)     # integral of (1-t)^d t^m over [0,1]
    def sigma(v,i,s0):
        """column s on the second block with (row) s = <polynomial of the row, v> for all rows of length <= i"""
        if not v.any(): return np.zeros(n2,dtype=DT)
        R,_=right[i]; M=R[:,:n2][:,::-1]; T=mul(R[:,n2:],mul(be,v[:,None])); Q,piv=rref(np.concatenate([M,T],1))
        if n2 in piv: raise Fail("not orthogonal: row length %d, column length %d"%(i,p-1-i))
        s=np.zeros(n2,dtype=DT)
        for r,j in enumerate(piv): s[j]=Q[r,n2]
        return s
    # triples (x, polynomial, s); x-parts in echelon form. new: basis elements whose images are still to be formed
    X=[];piv=[]                                            # reduced elements: (vector of length n1+p+n2), pivot in the first n1 entries
    def reduce(v):
        for r,j in zip(X,piv):
            if v[j]: v=(v-int(v[j])*r)%P
        return v
    e=np.zeros(n1+p+n2,dtype=DT); e[:n1]=1; e[n1]=1; basis=[e]; X=[e.copy()]; piv=[0]; kern=[]; lastk=[]; new=[0]; RA=[];RC=[]
    def image(v,L):
        x,q,s=v[:n1],v[n1:n1+p],v[n1+p:]; q2=np.zeros(p,dtype=DT)
        if L=='A': q2[1:]=q[:-1]*IV[1:p]%P; return np.concatenate([mul(A1,x[:,None])[:,0],q2,mul(A2,s[:,None])[:,0]])
        q2[1:]=q[:-1]; return np.concatenate([x*c1%P,q2,s*c2%P])
    for j in range(1,p):                                   # words of length j
        nk=[]
        for v in lastk:
            for L in 'AC': w=image(v,L); assert not w[:n1].any(); nk.append(w)
        nn=[]
        for i in new:
            for L in 'AC':
                w=image(basis[i],L); r=reduce(w.copy()); nz=np.nonzero(r[:n1])[0]; rho=np.zeros(n2,dtype=DT)
                if len(nz): q=int(nz[0]); basis.append(w); nn.append(len(basis)-1); X.append(r*inv(r[q])%P); piv.append(q)
                else: s=sigma(r[n1:n1+p],p-1-j,None); rho=(s-r[n1+p:])%P; r=r.copy(); r[n1+p:]=s; nk.append(r)
                (RA if L=='A' else RC).append((i,rho))
        new=nn; lastk=[]
        if nk:                                             # keep a basis of the elements with x = 0
            K=np.array(kern+nk) if kern else np.array(nk); Q,pv=rref(K.T.copy()); lastk=[K[i] for i in pv if i>=len(kern)]; kern=[K[i] for i in pv]
    B=np.array([b[:n1] for b in basis]); r=len(B)
    Q,pc=rref(B); assert len(pc)==r                        # extend R_L by zero on unit columns outside the pivot columns of B
    comp=[i for i in range(n1) if i not in pc]; full=np.concatenate([B,np.eye(n1,dtype=DT)[comp]]); M,_=rref(np.concatenate([full,np.eye(n1,dtype=DT)],1),n1); Bi=M[:,n1:]
    def op(R):
        V=np.zeros((n1,n2),dtype=DT)
        for i,rho in R: V[i]=rho
        return mul(Bi,V).T                                 # R_L x_i = rho_i
    RA,RC=op(RA),op(RC); b2=np.ones(n2,dtype=DT)
    bv=np.zeros(n1,dtype=DT)
    for i,w in enumerate(basis): bv[i]=(sum(int(a)*int(b) for a,b in zip(w[n1:n1+p],IV[1:p+1]))-sum(map(int,w[n1+p:])))%P
    b1=mul(Bi,bv[:,None])[:,0]
    W=np.array([[int(RC[i,k])*inv(int(c2[i])-int(c1[k]))%P for k in range(n1)] for i in range(n2)],dtype=DT).reshape(n2,n1)
    BB=(RA+mul(W,A1)-mul(A2,W))%P; n=n1+n2; A=np.zeros((n,n),dtype=DT); A[:n1,:n1]=A1; A[n1:,n1:]=A2; A[n1:,:n1]=BB
    z=np.concatenate([np.ones(n1,dtype=DT),mul(W,np.ones((n1,1),dtype=DT))[:,0]]); b=np.concatenate([(b1-mul(b2[None,:],W)[0])%P,b2])
    if not z.all(): raise Fail("z=0")
    iz=np.array([inv(x) for x in z],dtype=DT); A=(A*z[None,:]%P)*iz[:,None]%P; b=b*z%P
    assert not np.triu(A,1).any() and (rsum(A)==np.concatenate([c1,c2])).all(); return A,b
def scaled(A,h): return A*(int(h)%P)%P
if __name__=="__main__":
    # every method splits into two systems that satisfy the condition; joining them again gives the order back. Extrapolated midpoint rule, all cuts.
    from families import chain,direct_sum
    for q in (2,3,4):
        st=[(l,i) for l in range(1,q+1) for i in range(l)]; A0=direct_sum([chain(inv(l),l,'midpoint') for l in range(1,q+1)]); perm=sorted(range(len(st)),key=lambda m:((st[m][1]*2+1)/st[m][0],st[m][0])); A0=A0[np.ix_(perm,perm)]
        w=[1]*(q+1)
        for l in range(1,q+1):
            for m in range(1,q+1):
                if m!=l: w[l]=w[l]*l*l%P*inv(l*l-m*m)%P
        b0=np.array([w[st[m][0]]*inv(st[m][0])%P for m in perm],dtype=DT); n=len(A0); p=2*q; assert linear_order(A0,b0,p)==p
        for n1 in range(1,n):
            A1=A0[:n1,:n1]; c0=rsum(A0); At=A0[n1:,n1:]; bb=b0[n1:]                   # reflected second block with column z = weights
            At=At.T[::-1,::-1].copy(); z=bb[::-1].copy(); At=(At*z[None,:]%P)*np.array([inv(x) for x in z],dtype=DT)[:,None]%P
            # At 1 = ct need not hold for a cut of a method (rows b w with h != 0): report it
            same=((rsum(At)-(1-c0[n1:][::-1]))%P==0).all()
            if not same: print("q",q,"cut",n1,"second block is not a system with At 1 = ct"); continue
            try: A,b=join(A1,At,p); print("q",q,"cut",n1,"+",n-n1,"rejoined: linear order",linear_order(A,b,p+1)); assert linear_order(A,b,p)>=p
            except Fail as x: print("q",q,"cut",n1,str(x))
            try: join(A1,At,p+1); print("   unexpected: order p+1")
            except Fail as x: print("   order p+1:",x)
