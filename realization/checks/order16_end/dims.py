"""dims.py KMAX FILE...   dim F_k at both ends of stored methods, from the definition (floating point with many digits).
F_k = F_(k-1) + A F_(k-1) + C F_(k-1) + <A C^(k-1) eta - C^k eta / k>.  Right end: the reflected tableau
(A^T and 1-C with the stages reversed, eta = b^T), valid if h = bA - b(1-C) = 0; max |h| is printed.
For an end with dimensions 5, 7, 9 also: pivots of F_7 and F_8, dim F_4, rank of R_4(8) on V_4 (4: state alpha or beta, 3: gamma),
dim U_5(11) (0: type B), dim U_6(12), dim (U+JU+tU).
A rank counts pivots > tol; the smallest accepted and the largest rejected pivot are printed as decimal exponents."""
import sys, re, os
from mpmath import mp, mpf, matrix
mp.dps=130
TOL=mpf(10)**(-int(os.environ.get('DIG','35')))
gap=[mpf(1),mpf(0)]
def norm(v):
    m=max(abs(x) for x in v); return [x/m for x in v] if m>TOL else None
def reduce(v,B):
    for j,w in B:
        if v[j]!=0:
            k=v[j]; v=[x-k*y if y else x for x,y in zip(v,w)]; v[j]=mpf(0)
    return v
def add(B,v):
    v=norm(v)
    if v is None: return False
    v=reduce(v,B); m=max(abs(x) for x in v)
    if m<=TOL: gap[1]=max(gap[1],m); return False
    gap[0]=min(gap[0],m); j=max(range(len(v)),key=lambda i:abs(v[i])); k=v[j]; B.append((j,[x/k for x in v])); return True
def rank(V):
    B=[]
    for v in V: add(B,v)
    return len(B)
def null(rows,n):      # all x with rows.x = 0
    R=[]; piv=[]
    for v in rows:
        v=norm(v)
        if v is None: continue
        for j,w in zip(piv,R): k=v[j]; v=[x-k*y for x,y in zip(v,w)]
        m=max(abs(x) for x in v)
        if m<=TOL: continue
        j=max(range(n),key=lambda i:abs(v[i])); k=v[j]; v=[x/k for x in v]
        R=[[x-u[j]*y for x,y in zip(u,v)] for u in R]; R.append(v); piv.append(j)
    out=[]
    for f in range(n):
        if f in piv: continue
        x=[mpf(0)]*n; x[f]=mpf(1)
        for j,w in zip(piv,R): x[j]=-w[f]
        out.append(x)
    return out
def end(A,c,eta,kmax):
    n=len(c); mulA=lambda v:[mp.fdot((A[i][j],v[j]) for j in range(i) if A[i][j]!=0) for i in range(n)]
    B=[]; new=[]; dims=[0]; F={1:[]}; gap[0],gap[1]=mpf(1),mpf(0)
    for k in range(2,kmax+1):
        x=[eta[i]*c[i]**(k-1) for i in range(n)]; y=mulA(x); cand=[[y[i]-c[i]*x[i]/k for i in range(n)]]
        for v in new: cand+= [mulA(v),[c[i]*v[i] for i in range(n)]]
        new=[]
        for v in cand:
            if add(B,v): new.append(B[-1][1])
        dims.append(len(B)); F[k]=[w for _,w in B]
    g=(int(mp.log10(gap[0])),int(mp.log10(gap[1])) if gap[1] else None); txt='dims F_1.. '+str(dims)+' gap 1e%s/1e%s'%g
    if dims[4:7]!=[5,7,9]: return txt
    def R(k,m): return [[mpf(0)]+x for x in null([f[1:m] for f in F[k]],m-1)]
    act=lambda r,d:[mp.fdot((r[i],eta[i]*c[i]**j) for i in range(len(r))) for j in range(1,d+1)]
    def piv(k,M):
        rk=[rank([f[:m] for f in F[k]]) for m in range(M+1) if m>0]; return [m+1 for m in range(1,M) if rk[m]>rk[m-1]]
    U=lambda k,m:null([act(r,k) for r in R(k,m)],k)
    s4=rank([act(r,4) for r in R(4,8)]); u=U(6,12); J=lambda f:[mpf(0)]+[x/(i+2) for i,x in enumerate(f)]; T=lambda f:[mpf(0)]+list(f)
    txt+='\n        Piv F_7 %s  Piv F_8 %s  dim F_4 = %d  rank of R_4(8) %d  dim U_5(9) %d  dim U_5(11) %d  dim U_6(12) %d  dim(U+JU+tU) %d'%(
        piv(7,16),piv(8,20) if kmax>7 else '',dims[3],s4,len(U(5,9)),len(U(5,11)),len(u),rank([x+[mpf(0)] for x in u]+[J(x) for x in u]+[T(x) for x in u]))
    txt+='\n        nodes 2..16 '+' '.join(mp.nstr(x,6) for x in c[1:16])
    return txt
def load(fn):
    a={}; b={}
    for l in open(fn):
        t=l.split()
        if not t or t[0][0]=='#': continue
        if t[0]=='a': a[int(t[1])-1,int(t[2])-1]=mpf(t[3])
        elif t[0]=='b': b[int(t[1])-1]=mpf(t[2])
    n=max(b)+1; return [[a.get((i,j),mpf(0)) for j in range(n)] for i in range(n)],[b.get(i,mpf(0)) for i in range(n)],n
if __name__=='__main__':
    km=int(sys.argv[1])
    for fn in sys.argv[2:]:
        A,b,n=load(fn); c=[mp.fsum(A[i]) for i in range(n)]
        h=max(abs(mp.fsum(b[i]*A[i][j] for i in range(n))-b[j]*(1-c[j])) for j in range(n))
        print(os.path.basename(fn),n,'stages  max|h| %s'%mp.nstr(h,3))
        print('  left ',end(A,c,[mpf(1)]*n,km))
        print('  right',end([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)],[1-c[n-1-i] for i in range(n)],[b[n-1-i] for i in range(n)],km),flush=True)
