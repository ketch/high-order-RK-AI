"""Construction of strictly lower triangular matrices A, admissible at k, with O(k^{3/2}) stages (NOTES.md, Sections 2-4).
Exact arithmetic modulo the prime P.  build(plan) returns A; plan = list of (a, shapes), shapes = list of layer sizes [n_0,n_1,...].
One pair (a, shapes) raises the degree of admissibility from e to e+a."""
import random, numpy as np
P=2**31-1
def inv(x): return pow(int(x)%P,-1,P)
def vm(v,M):                                  # row vector times matrix mod P, entries < 2^31
    v=np.asarray(v,dtype=np.int64); out=np.zeros(M.shape[1],dtype=np.int64)
    for i in np.nonzero(v)[0]: out=(out+int(v[i])*M[i])%P
    return out
def left_inverse(G):                          # K with K G = I, G has full column rank (asserted)
    r,c=G.shape; M=np.concatenate([G%P,np.eye(r,dtype=np.int64)],axis=1)
    for j in range(c):
        nz=np.nonzero(M[j:,j])[0]; assert len(nz),"functionals do not span the dual of P_{e+a}"
        q=j+int(nz[0]); M[[j,q]]=M[[q,j]]; M[j]=M[j]*inv(M[j,j])%P
        f=M[:,j].copy(); f[j]=0
        for i in np.nonzero(f)[0]: M[i]=(M[i]-int(f[i])*M[j])%P
    return M[:c,c:]
def build(plan,seed=1):
    rnd=random.Random(seed); cap=1+sum(sum(map(sum,sh)) for a,sh in plan)
    A=np.zeros((cap,cap),dtype=np.int64); c=np.zeros(cap,dtype=np.int64); n=1; used={0}
    first=np.zeros(cap,dtype=np.int64); first[0]=1
    B=first[None,:].copy(); e=0               # B x = coefficients of the polynomial of x, for x in E_e
    for a,shapes in plan:
        new=[(first,[1]+[0]*(e+a))]           # (row, values on t^d, d<=e+a) of order >= e+a
        for sh in shapes:
            L=len(sh); assert sh[-1]==1 and all(sh[l+1]>=sh[l]-1 for l in range(L-1))
            T=e+max(l+m for l,m in enumerate(sh))+1
            eps=rnd.randrange(2,P); nu=[pow(eps,d*d,P) for d in range(T+1)]
            def val(l,q,d):                   # nu(J^l q(t) t^d)
                s=0
                for b,qb in enumerate(q):
                    if qb:
                        den=1
                        for u in range(1,l+1): den=den*(d+b+u)%P
                        s=(s+qb*nu[d+b+l]*inv(den))%P
                return s
            rows={}                           # rows[l][a'] = row of order e+a' with functional nu J^l p_{a'}
            polys={}
            for l in reversed(range(L)):
                m=sh[l]; nodes=[]
                while len(nodes)<m:
                    x=rnd.randrange(1,P)
                    if x not in used: used.add(x); nodes.append(x)
                p=[None]*(m+1); p[m]=[1]
                for i in range(m,0,-1):       # p_{i-1} = p_i (t - c_i)
                    q=[0]+p[i]; 
                    for b,x in enumerate(p[i]): q[b]=(q[b]-nodes[i-1]*x)%P
                    p[i-1]=q
                polys[l]=p; rows[l]=[None]*(m+1)
                for i in range(1,m+1):
                    x=nodes[i-1]
                    # p_i(t) J = sum_u J^{1+u} q_u(t), from t J^m = J^m t + m J^{m+1}
                    term={1:[1]}
                    for y in nodes[i:]:
                        t2={}
                        for mm,q in term.items():
                            z=t2.setdefault(mm,[0]*(len(q)+1)); z+= [0]*(len(q)+1-len(z))
                            for b,v in enumerate(q): z[b+1]=(z[b+1]+v)%P; z[b]=(z[b]-y*v)%P
                            z=t2.setdefault(mm+1,[0]*len(q)); z+=[0]*(len(q)-len(z))
                            for b,v in enumerate(q): z[b]=(z[b]+mm*v)%P
                        term=t2
                    if i==1:
                        g=vm([sum(val(l+mm,q,d) for mm,q in term.items())%P for d in range(e+1)],B)
                        mp=vm([(-val(l,p[0],d))%P for d in range(e+1)],B)
                    else:
                        g=np.zeros(cap,dtype=np.int64)
                        for mm,q in term.items():
                            q=list(q); l2=l+mm
                            while q and q[-1]==0: q.pop()
                            while q:          # write q in the basis p_{i'} of layer l2; order e+i' >= e+i-1
                                i2=sh[l2]-(len(q)-1); assert i2>=i-1 and i2>=1
                                f=q[-1]; g=(g+f*rows[l2][i2])%P
                                for b,v in enumerate(polys[l2][i2]): q[b]=(q[b]-f*v)%P
                                assert q[-1]==0
                                while q and q[-1]==0: q.pop()
                        mp=(-rows[l][i-1])%P
                    mrow=np.zeros(cap,dtype=np.int64)
                    for u in np.nonzero(mp)[0]: mrow[u]=int(mp[u])*inv(int(c[u])-x)%P
                    rowA=(g+vm(mrow[:n],A[:n]))%P
                    assert not rowA[n:].any()
                    zs=(val(l,p[i],0)+int(mrow.sum()%P))%P
                    assert zs!=0,"z_s = 0: an auxiliary stage would be needed"
                    iz=inv(zs)                # rescale the stage so that its entry of the column 1 is 1
                    A[n]=rowA*iz%P; c[n]=x
                    r=(-mrow)%P; r[n]=zs; rows[l][i]=r; n+=1
                    assert int(A[n-1].sum()%P)==x
                for i in range(a,m+1): new.append((rows[l][i],[val(l,p[i],d) for d in range(e+a+1)]))
        G=np.array([v for _,v in new],dtype=np.int64); K=left_inverse(G)
        R=np.array([r for r,_ in new],dtype=np.int64)
        B=np.array([vm(k,R) for k in K]); e+=a
    assert n==cap
    return A,e
