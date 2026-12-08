"""stage_orders.py FILE...   Both ends of stored methods, floating point with many digits [N]. Own code.
Prints d_k = dim F_k (k = 2..10), the order of every stage (largest k <= 9 such that the stage is not a pivot of F_k; '+' means >= 9), and
dim K_k(m) for the pairs (k,m) used in the proof. K_k(m) has dimension (m-1) - rank of <F_k, C eta, ..., C^k eta> on the stages 2..m.
Also dim U_k(m) = k - (rank of that space) + (rank of F_k) on the stages 2..m.
Lines of FILE: 'a i j value', 'b i value'. Right end: transposed tableau in reversed order (valid when bA = b(1-C); the defect is printed)."""
import sys
from mpmath import mp, mpf
mp.dps=110; KM=10
def read(fn):
    a=[];b=[]
    for l in open(fn):
        w=l.split()
        if w and w[0]=='a': a.append((int(w[1]),int(w[2]),mpf(w[3])))
        elif w and w[0]=='b': b.append((int(w[1]),mpf(w[2])))
    n=max(i for i,_ in b); A=[[mpf(0)]*n for _ in range(n)]; B=[mpf(0)]*n
    for i,j,v in a: A[i-1][j-1]=v
    for i,v in b: B[i-1]=v
    return n,A,B
def echelon(V,n,tol,rec):
    V=[[x/max(map(abs,v)) for x in v] for v in V if max(map(abs,v))>tol]; out=[]
    for i in range(n):
        if not V: break
        j=max(range(len(V)),key=lambda r:abs(V[r][i])); m=abs(V[j][i])
        if m<=tol: rec[1]=max(rec[1],m); 
        if m<=tol: continue
        rec[0]=min(rec[0],m); p=V.pop(j); p=[x/p[i] for x in p]; W=[]
        for v in V:
            f=v[i]; u=[mpf(0)]*(i+1)+[x-f*y for x,y in zip(v[i+1:],p[i+1:])] if f else v
            m=max(map(abs,u[i+1:]),default=mpf(0))
            if m>tol: W.append(u)                          # no rescaling, so that rounding errors are not enlarged
            else: rec[1]=max(rec[1],m)
        V=W; out.append((i+1,p))
    return out
def end(name,n,A,c,eta,tol):
    mA=lambda v:[mp.fsum(A[i][j]*v[j] for j in range(i) if A[i][j] and v[j]) for i in range(n)]; mC=lambda v:[x*y for x,y in zip(c,v)]
    rec=[mpf(1),mpf(0)]; P=[eta]
    for k in range(KM): P.append(mC(P[-1]))
    F=[]; piv={1:[]}; pE={}
    for k in range(2,KM+1):
        F=F+[mA(v) for v in F]+[mC(v) for v in F]+[[x-y/k for x,y in zip(mA(P[k-1]),P[k])]]
        E=echelon(F,n,tol,rec); F=[v for _,v in E]; piv[k]=[i for i,_ in E]
        pE[k]=[i for i,_ in echelon(F+P[1:k+1],n,tol,rec)]
    d=[len(piv[k]) for k in range(2,KM+1)]
    order=[max(k for k in range(1,10) if i not in piv[k]) for i in range(2,n+1)]
    print(' %-5s d_2..d_10 = %s   pivots accepted/rejected 1e%d / 1e%d'%(name,d,int(mp.log10(rec[0])),int(mp.log10(rec[1])) if rec[1] else -999))
    print('       order of stages 2..%d: %s'%(min(n,24),' '.join('%d:%s'%(i,'9+' if o==9 else o) for i,o in zip(range(2,25),order))))
    K=lambda k,m:(m-1)-sum(i<=m for i in pE[k]); U=lambda k,m:k-sum(i<=m for i in pE[k])+sum(i<=m for i in piv[k])
    if d[3:6]==[5,7,9]:
        print('       dim K_k(m):',', '.join('K_%d(%d)=%d'%(k,m,K(k,m)) for k,m in ((4,8),(5,9),(5,10),(5,11),(6,10),(6,11),(6,12),(6,13),(7,13),(7,14),(7,15))),'  dim U_5(11) = %d, U_6(12) = %d, U_6(13) = %d, U_6(14) = %d'%(U(5,11),U(6,12),U(6,13),U(6,14)))
        nb=[i for i in range(2,n+1) if i not in piv[7]][:7]; print('       b1..b7 (not pivots of F_7):',nb,' orders',[order[i-2] for i in nb],' nodes',[mp.nstr(c[i-1],8) for i in nb])
for fn in sys.argv[1:]:
    n,A,b=read(fn); c=[mp.fsum(r) for r in A]; h=max(abs(mp.fsum(b[i]*A[i][j] for i in range(j+1,n))-b[j]*(1-c[j])) for j in range(n))
    dig=int(-mp.log10(h)) if h else mp.dps; tol=mpf(10)**(-min(dig,mp.dps)*0.5)
    print('%s: %d stages, max|bA-b(1-C)| = %s, tolerance %s'%(fn.split('/')[-1],n,mp.nstr(h,2),mp.nstr(tol,2)))
    end('left',n,A,c,[mpf(1)]*n,tol)
    end('right',n,[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)],[1-x for x in reversed(c)],list(reversed(b)),tol)
