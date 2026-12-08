"""Lemma 1 modulo P, exhaustive: one alpha, M rows (default 4), functionals on V_k.  usage: onealpha.py P k [M] [noN]
A: W -> Z is injective, strictly lowering, codimension 1: Z = <g_0,...,g_(M-1)>, g_iA = g_(i+1), last stages decrease with i.
So (g_i)_n = G_(n+i), n = 1..k, for one sequence G_1..G_(k+M-1) (moments of t^n/n!); (g_iC)_n = (n+1)G_(n+i+1), i <= M-2.
g_(M-2)C in <g_(M-2),g_(M-1)> gives a first-order recurrence (n+1)G_(n+M-1) = x G_(n+M-2)+th G_(n+M-1).  All x, th and all
solutions G are run through.  Then: g_iC in <g_i,...,g_(M-1)>, the M rows are independent on V_k, and (N): for each row g_i
there is a functional e with e(g_i) = 1, e = 0 on the earlier rows, e(wC) = c e(w) on W.  'noN' drops (N) (control)."""
import sys, itertools
P,k=int(sys.argv[1]),int(sys.argv[2]); M=int(sys.argv[3]) if len(sys.argv)>3 and sys.argv[3].isdigit() else 4; noN='noN' in sys.argv
assert P>k+M
inv=[0]+[pow(i,-1,P) for i in range(1,P)]
def solve(A,ncol,b):
    R=[r[:]+[y] for r,y in zip(A,b)]; piv=[]; r=0
    for c in range(ncol):
        p=next((i for i in range(r,len(R)) if R[i][c]),None)
        if p is None: continue
        R[r],R[p]=R[p],R[r]; f=inv[R[r][c]]; R[r]=[x*f%P for x in R[r]]
        for i in range(len(R)):
            if i!=r and R[i][c]: f=R[i][c]; R[i]=[(x-f*y)%P for x,y in zip(R[i],R[r])]
        piv.append(c); r+=1
    if any(row[-1] and not any(row[:-1]) for row in R): return None,len(piv)
    s=[0]*ncol
    for i,c in enumerate(piv): s[c]=R[i][-1]
    return s,len(piv)
def null(A,n):
    R=[r[:] for r in A]; piv=[]; r=0
    for c in range(n):
        p=next((i for i in range(r,len(R)) if R[i][c]),None)
        if p is None: continue
        R[r],R[p]=R[p],R[r]; f=inv[R[r][c]]; R[r]=[x*f%P for x in R[r]]
        for i in range(len(R)):
            if i!=r and R[i][c]: f=R[i][c]; R[i]=[(x-f*y)%P for x,y in zip(R[i],R[r])]
        piv.append(c); r+=1
    out=[]
    for f in range(n):
        if f not in piv:
            x=[0]*n; x[f]=1
            for i,c in enumerate(piv): x[c]=-R[i][f]%P
            out.append(x)
    return out
L=k+M-1; tested=indep=tri=found=0; ex=None
for x in range(P):
    for th in range(P):
        E=[]
        for n in range(1,k+1):
            r=[0]*(L+1); r[n+M-1]=(n+1-th)%P; r[n+M-2]=(r[n+M-2]-x)%P; E.append(r[1:])
        B=null(E,L)
        for co in itertools.product(range(P),repeat=len(B)):
            lead=next((c for c in co if c),0)
            if lead!=1: continue
            G=[0]+[sum(c*b[j] for c,b in zip(co,B))%P for j in range(L)]; tested+=1
            g=[[G[n+i] for n in range(1,k+1)] for i in range(M)]
            cols=[list(c) for c in zip(*g)]
            if solve(cols,M,[0]*k)[1]<M: continue
            indep+=1; C=[]
            for i in range(M-1):
                s,_=solve([row[i:] for row in cols],M-i,[(n+1)*G[n+i+1]%P for n in range(1,k+1)])
                if s is None: break
                C.append([0]*i+s)
            else:
                tri+=1; ok=True
                if not noN:
                    for i in range(M):             # stage of g_i: unknown e(g_0..g_(i-1)), e(g_i)=1, e(g_j)=0 for j>i
                        for c in ([C[i][i]] if i<M-1 else range(P)):
                            A=[];b=[]
                            for q in range(min(i+1,M-1)):
                                A.append([(C[q][j]-(c if j==q else 0))%P for j in range(i)]); b.append((-(C[q][i]-(c if q==i else 0)))%P)
                            if i==0 or solve(A,i,b)[0] is not None: break
                        else: ok=False; break
                if ok: found+=1; ex=ex or (G[1:],C)
print(f"P {P} k {k} rows {M}{' without (N)' if noN else ''}: sequences {tested}, rows independent {indep}, C triangular {tri}, systems {found}", "example G, C: %s"%(ex,) if ex else "")
