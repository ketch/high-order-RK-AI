"""Points over F_p of the forward equations (fwd.py): S at s1, T=I_x2-h1 I_x1-h2 E_x1 at s2, H=I_x1. Exhaustive. python3 ffcount.py p K"""
import sys, numpy as np, numba
p=int(sys.argv[1]); K=int(sys.argv[2]); Q={5:6,6:6,7:8,8:10}[K]; inv=[0]+[pow(i,-1,p) for i in range(1,p)]
def null(M,n):
    M=[[x%p for x in r] for r in M]; piv=[]; r=0
    for j in range(n):
        k=next((i for i in range(r,len(M)) if M[i][j]),None)
        if k is None: continue
        M[r],M[k]=M[k],M[r]; v=inv[M[r][j]]; M[r]=[x*v%p for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][j]: a=M[i][j]; M[i]=[(x-a*y)%p for x,y in zip(M[i],M[r])]
        piv.append(j); r+=1
    out=[]
    for j in range(n):
        if j not in piv:
            v=[0]*n; v[j]=1
            for i,q in enumerate(piv): v[q]=-M[i][j]%p
            out.append(v)
    return out
j=K-2; A=[[1]+[0]*j,[1]*(j+1)]+[[inv[k+i+1] for k in range(j+1)] for i in range(Q-j)]; q=null(A,j+1); assert len(q)==1; q=q[0]
@numba.njit
def ev(u,x):
    r=0
    for c in u[::-1]: r=(r*x+c)%p
    return r
iv=np.array(inv,np.int64)
@numba.njit
def J(u,iv):
    v=np.zeros(len(u)+1,np.int64)
    for i in range(len(u)): v[i+1]=u[i]*iv[i+1]%p
    return v
@numba.njit
def tx(u,x):
    v=np.zeros(len(u)+1,np.int64); v[1:]=u; v[:-1]=(v[:-1]-x*u)%p; return v%p
@numba.njit
def run(q,iv,K):
    cnt=np.zeros(4,np.int64); ex=[(0,0,0,0)]
    for s1 in range(p):
        a=J(q,iv); b=tx(q,s1); vs=[J(a,iv),J(b,iv)]; tab=np.zeros((2,6,p),np.int64)   # E and I of the vectors
        base=[J(a,iv),J(b,iv),tx(a,0),tx(b,0),np.append(a,0),np.append(b,0)]
        for k in range(6):
            g=J(base[k],iv)
            for x in range(p): tab[0,k,x]=ev(base[k],x); tab[1,k,x]=ev(g,x)
        JJa=J(J(a,iv),iv); JJb=J(J(b,iv),iv)
        for s2 in range(p):
            for x1 in range(2 if K!=6 else 1,p):
                if K==6 and x1==1: continue
                M=np.zeros((3,6),np.int64)
                for c in range(2):                  # rows E_x1, I_x1
                    t=tab[c,:,x1]; M[c,0]=t[0];M[c,1]=t[1];M[c,2]=(t[2]-s2*t[4])%p;M[c,3]=(t[3]-s2*t[5])%p;M[c,4]=t[4];M[c,5]=t[5]
                for x2 in range(2 if K!=6 else 1,p):
                    if x2==x1 or x2==1: continue
                    t=tab[1,:,x2]; r=np.array([t[0],t[1],(t[2]-s2*t[4])%p,(t[3]-s2*t[5])%p,t[4],t[5]]); N=M.copy(); N[2]=r
                    # eliminate r by rows 0,1 on the first four columns
                    rr=0
                    for col in range(4):
                        k=-1
                        for i in range(rr,2):
                            if N[i,col]: k=i; break
                        if k<0: continue
                        if k!=rr: tmp=N[k].copy(); N[k]=N[rr]; N[rr]=tmp
                        N[rr]=N[rr]*iv[N[rr,col]]%p
                        for i in range(3):
                            if i!=rr and N[i,col]: N[i]=(N[i]-N[i,col]*N[rr])%p
                        rr+=1
                        if rr==2: break
                    if N[2,0] or N[2,1] or N[2,2] or N[2,3]: continue
                    if rr<2: cnt[3]+=1; continue
                    Ta=N[2,4]; Tb=N[2,5]
                    if Ta==0 and Tb==0: cnt[2]+=1; continue
                    if (Tb*ev(JJa,x1)-Ta*ev(JJb,x1))%p: continue
                    if s2!=s1: cnt[0]+=1; ex.append((s1,s2,x1,x2))
                    elif Tb==0: cnt[1]+=1; ex.append((s1,s2,x1,x2))
    return cnt,ex
c,ex=run(np.array(q,np.int64),iv,K); print("p",p,"K",K,"points with s2!=s1:",c[0]," s2=s1 and T((t-s)q)=0:",c[1]," T=0:",c[2]," rank deficient:",c[3]); print(ex[1:12])
