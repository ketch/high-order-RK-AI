"""NUMERICAL (35 digits): join two copies of the system of 11 stages inside Zhang's method (order 11, 17 stages; literature data, see the header of the file).
Result: caterpillar conditions of order 12. Same formulas as tools.join. python3 join_numeric.py [E1 E2], default 5 5"""
import sys,itertools
from mpmath import mp,mpf,matrix,factorial,lu_solve
mp.dps=60; TOL=mpf(10)**-18
F='../../../search/solutions/s17_p11_zhang_rkresearch.txt'; s=17; A=[[mpf(0)]*s for _ in range(s)]
for l in open(F):
    if l[0]=='a': _,i,j,v=l.split(); A[int(i)-1][int(j)-1]=mpf(v)
def mv(A,x): return [mp.fsum(a*b for a,b in zip(r,x) if a) for r in A]
def columns(A,k):
    c=[mp.fsum(r) for r in A]; lev=[([mpf(1)]*len(A),[mpf(1)]+[mpf(0)]*k)]; out=lev[:]
    for _ in range(k):
        lev=[y for x,q in lev for y in ((mv(A,x),[mpf(0)]+[q[d]/(d+1) for d in range(k)]),([a*b for a,b in zip(c,x)],[mpf(0)]+q[:k]))]; out+=lev
    return out
def basis(vecs):
    """Gaussian elimination with pivoting on entries; returns indices of independent vectors, pivots"""
    red=[];idx=[];piv=[]
    for m,v in enumerate(vecs):
        v=list(v)
        for p,r in zip(piv,red):
            f=v[p]
            if f: v=[a-f*b for a,b in zip(v,r)]
        p=max(range(len(v)),key=lambda i:abs(v[i]))
        if abs(v[p])>TOL: red.append([a/v[p] for a in v]); piv.append(p); idx.append(m)
    return idx
def compress(A,k):
    W=columns(A,k); X=[x for x,_ in W]; cols=basis(X); rows=basis([[X[c][i] for c in cols] for i in range(len(A))]); n=len(cols); assert len(rows)==n
    M=matrix(n,n)
    for a,i in enumerate(rows):
        for b,c in enumerate(cols): M[a,b]=X[c][i]
    inv=M**-1; N=len(A); L=matrix(N,n); Y=matrix(N,n)
    for i in range(N):
        for b,c in enumerate(cols): Y[i,b]=X[c][i]
    L=Y*inv; B=matrix(n,N)
    for a,i in enumerate(rows):
        for j in range(N): B[a,j]=A[i][j]
    R=B*L; up=max([abs(R[i,j]) for i in range(n) for j in range(i,n)]); assert up<TOL,up
    return [[R[i,j] if j<i else mpf(0) for j in range(n)] for i in range(n)]
def coeff(A,e):
    """B (e+1 x n) with B x = coefficients of the polynomial, and the largest residual over all words"""
    W=columns(A,e); cols=basis([x for x,_ in W]); n=len(A); assert len(cols)==n; X=matrix(n,n); H=matrix(e+1,n)
    for b,c in enumerate(cols):
        for i in range(n): X[i,b]=W[c][0][i]
        for d in range(e+1): H[d,b]=W[c][1][d]
    B=H*X**-1; B=[[B[d,i] for i in range(n)] for d in range(e+1)]
    return B,max(abs(a-b) for x,q in W for a,b in zip(mv(B,x),q))
def join(A1,e1,At,e2,h1,h2):
    n1,n2=len(A1),len(At); A1=[[h1*x for x in r] for r in A1]; At=[[h2*x for x in r] for r in At]
    B1,r1=coeff(A1,e1); Bt,r2=coeff(At,e2); print("admissibility residuals",mp.nstr(r1,3),mp.nstr(r2,3)); assert max(r1,r2)<TOL
    c1=[mp.fsum(r) for r in A1]; c2=[1-mp.fsum(r) for r in At][::-1]; A2=[[At[n2-1-j][n2-1-i] for j in range(n2)] for i in range(n2)]
    Y=[[mp.fsum(Bt[d][n2-1-i]*factorial(d)*factorial(m)/factorial(d+m+1) for d in range(e2+1)) for m in range(e1+2)] for i in range(n2)]
    rJ=[[(B1[d-1][j]/d if d else 0)-(mp.fsum(B1[d][u]*A1[u][j] for u in range(n1)) if d<=e1 else 0) for j in range(n1)] for d in range(e1+2)]
    rt=[[(B1[d-1][j] if d else 0)-(B1[d][j]*c1[j] if d<=e1 else 0) for j in range(n1)] for d in range(e1+2)]
    mm=lambda M,N:[[mp.fsum(M[i][u]*N[u][j] for u in range(len(N))) for j in range(len(N[0]))] for i in range(len(M))]
    X=mm(Y,rJ); R=mm(Y,rt); W=[[R[i][j]/(c2[i]-c1[j]) if abs(R[i][j])>TOL else mpf(0) for j in range(n1)] for i in range(n2)]
    U=mm(W,A1); V=mm(A2,W); A=[r+[mpf(0)]*n2 for r in A1]+[[X[i][j]+U[i][j]-V[i][j] for j in range(n1)]+A2[i] for i in range(n2)]
    z=[mpf(1)]*n1+[mp.fsum(r) for r in W]; b=[mp.fsum(B1[d][j]/(d+1) for d in range(e1+1))-mp.fsum(W[i][j] for i in range(n2)) for j in range(n1)]+[mpf(1)]*n2
    return A,b,z,c1+c2
def repair(A,b,z,c):
    aux=0; s=0
    while s<len(A):
        if abs(z[s])<TOL:
            q=[i for i in range(s) if abs(c[i]-c[s])<TOL and abs(z[i])>TOL]
            if not q:
                for r in A: r.insert(s,mpf(0))
                A.insert(s,[c[s]/z[0]]+[mpf(0)]*(len(A[0])-1)); b.insert(s,mpf(0)); z.insert(s,mpf(1)); c.insert(s,c[s]); aux+=1; q=[s]; s+=1
            q=q[-1]; A[s]=[x+y for x,y in zip(A[s],A[q])]
            for r in A: r[q]-=r[s]
            b[q]-=b[s]; z[s]=z[q]
        s+=1
    n=len(A); return [[A[i][j]*z[j]/z[i] for j in range(n)] for i in range(n)],[x*y for x,y in zip(b,z)],aux
if __name__=="__main__":
    e1,e2=(int(x) for x in sys.argv[1:3]) if len(sys.argv)>2 else (5,5); S={e:compress(A,e) for e in {e1,e2}}
    for e in S:
        c=[mp.fsum(r) for r in S[e]]; B,_=coeff(S[e],e); print("e",e,"stages",len(S[e]),"nodes",[mp.nstr(x,5) for x in c],"stages with e_s in F:",[i for i in range(len(c)) if all(abs(r[i])<TOL for r in B)])
    from tools import P  # only to fail early if the folder is incomplete
    c1=[mp.fsum(r) for r in S[e1]]; ct=[mp.fsum(r) for r in S[e2]]; B,_=coeff(S[e2],e2); inF=[all(abs(r[i])<TOL for r in B) for i in range(len(ct))]
    # a stage whose node occurs again later in the second system (earlier after the reflection) is repaired without help
    Z=sorted({mp.nstr(ct[i],15) for i in range(len(ct)) if inF[i] and not any(abs(ct[j]-ct[i])<TOL and not inF[j] for j in range(i+1,len(ct)))}); Z=[next(x for x in ct if mp.nstr(x,15)==y) for y in Z]
    print("different nodes of these stages in the second system:",len(Z))
    best=None
    # scales h1,h2 with 1 - h2 a = h1 c_i (and 1 - h2 a' = h1 c_j): the node of a stage with z = 0 is then also a node of the first part
    C1=[x for i,x in enumerate(c1) if abs(x)>TOL and all(abs(x-y)>TOL for y in c1[:i])]; trials=[(mpf('0.37'),mpf('0.41'))]
    if len(Z)==1: trials+=[((1-mpf('0.41')*Z[0])/x,mpf('0.41')) for x in C1]
    if len(Z)>=2:
        for a,a2 in itertools.combinations(Z,2):
            for x,y in itertools.permutations(C1,2):
                det=x*a2-y*a
                if abs(det)>mpf('1e-6'): trials.append(((a2-a)/det,(x-y)/det))
    for h1,h2 in trials:
        hit=sum(any(abs(1-h2*a-h1*x)<TOL for x in c1) for a in Z)
        good=all(abs(1-h2*y-h1*x)>mpf('1e-4') or any(abs(y-a)<TOL for a in Z) for x in c1 for y in ct) and abs(h1)>0.05 and abs(h2)>0.05
        if good and (best is None or hit>best[0]): best=(hit,h1,h2)
    hit,h1,h2=best; print("scales",mp.nstr(h1,8),mp.nstr(h2,8),"matched nodes",hit)
    M,b,aux=repair(*join(S[e1],e1,S[e2],e2,h1,h2)); n=len(M); k=e1+e2+1
    W=columns(M,k+1); res=[mpf(0)]*(k+2); m=0
    for L in range(k+2):
        for _ in range(2**L): x,q=W[m]; m+=1; res[L]=max(res[L],abs(mp.fsum(u*v for u,v in zip(b,x))-mp.fsum(v/(d+1) for d,v in enumerate(q))))
    print(f"{n} stages ({len(S[e1])}+{len(S[e2])}+{aux} auxiliary); largest residual of the conditions with |w| = 0..{k+1}:",[mp.nstr(x,2) for x in res]); print("largest |a_ij|",mp.nstr(max(abs(x) for r in M for x in r),4),"|b|",mp.nstr(max(map(abs,b)),4))
