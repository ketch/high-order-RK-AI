"""Spaces of columns of words (linear) and of all forests (nonlinear) with their polynomials.
A vector is (column on stages 1..m | polynomial coefficients t^0..t^K).  Field: F_p (p given) or mpmath numbers (p = 0)."""
import mpmath as mp
class Field:
    def __init__(s,p): s.p=p
    def z(s,x): return x%s.p==0 if s.p else abs(x)<mp.mpf(10)**(-mp.mp.dps*0.45)
    def inv(s,x): return pow(x,-1,s.p) if s.p else 1/x
    def r(s,x): return x%s.p if s.p else x
def echelon(F,V):
    """reduced basis, pivot = largest entry for mp numbers"""
    V=[list(v) for v in V]; B=[]
    for _ in range(len(V)):
        best=None
        for i,v in enumerate(V):
            for j,x in enumerate(v):
                if not F.z(x):
                    if F.p: best=(i,j); break
                    if best is None or abs(x)>abs(V[best[0]][best[1]]): best=(i,j)
            if best and F.p: break
        if best is None: break
        i,j=best; v=V.pop(i); k=F.inv(v[j]); v=[F.r(x*k) for x in v]; B.append(v)
        V=[[F.r(x-w[j]*y) for x,y in zip(w,v)] if not F.z(w[j]) else w for w in V]
        if not F.p: V=[[x/max(1,max(map(abs,w))) for x in w] for w in V]
    return B
def null(F,M,n):
    """basis of {x : M x = 0}"""
    M=[list(r) for r in M]; piv=[]; r=0
    for c in range(n):
        cand=[i for i in range(r,len(M)) if not F.z(M[i][c])]
        if not cand: continue
        i=cand[0] if F.p else max(cand,key=lambda i:abs(M[i][c]))
        M[r],M[i]=M[i],M[r]; k=F.inv(M[r][c]); M[r]=[F.r(x*k) for x in M[r]]
        for i in range(len(M)):
            if i!=r and not F.z(M[i][c]): k=M[i][c]; M[i]=[F.r(x-k*y) for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
    out=[]
    for f in range(n):
        if f in piv: continue
        v=[0]*n; v[f]=1
        for i,c in enumerate(piv): v[c]=F.r(-M[i][f])
        out.append(v)
    return out
def spaces(F,A,c,K,forests):
    """list E[0..K] of spanning sets; A strictly lower triangular (lists), c nodes"""
    m=len(c); L=m+K+1
    def AJ(v):
        w=[F.r(sum(A[i][j]*v[j] for j in range(len(A[i])) if j<i)) for i in range(m)]
        return w+[0]+[F.r(v[m+j]*F.inv(j+1)) if F.p else v[m+j]/mp.mpf(j+1) for j in range(K)]
    def mul(v,w):
        q=[0]*(K+1)
        for i,x in enumerate(v[m:]):
            if x:
                for j,y in enumerate(w[m:]):
                    if y and i+j<=K: q[i+j]+=x*y
        return [F.r(x*y) for x,y in zip(v[:m],w[:m])]+[F.r(x) for x in q]
    E=[[[1]*m+[1]+[0]*K]]
    C=[F.r(x) for x in c]+[0,1]+[0]*(K-1)
    for k in range(1,K+1):
        S=[list(v) for v in E[k-1]]+[AJ(v) for v in E[k-1]]+[mul(C,v) for v in E[k-1]]
        if forests:
            for i in range(2,k//2+1):
                for v in E[i]:
                    for w in E[k-i]: S.append(mul(v,w))
        E.append(echelon(F,S))
    return E
def defects(F,E,m):
    """elements of span E with polynomial 0 (columns only)"""
    if not E: return []
    rows=[[v[m+j] for v in E] for j in range(len(E[0])-m)]
    return echelon(F,[[F.r(sum(x*v[i] for x,v in zip(y,E))) for i in range(m)] for y in null(F,rows,len(E))])
