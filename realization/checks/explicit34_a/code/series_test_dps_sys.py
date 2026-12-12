# Copy of realization/checks/tools/series_test_own.py by checker A (explicit34_a, 2026-12-12): only mp.dps and the systems changed, read from the environment (DPS, default 250; SYSTEMS, default 7,8,9).
"""Own power-series test for a DIRK file. System in R^3: y_a' = exp(l_a.y) + g_a.y/(1-m_a.y), l,g,m random rationals, y(0)=0. Series in h of the numerical and exact solution."""
import sys,random
from mpmath import mp,mpf
import os; mp.dps=int(os.environ.get("DPS","250")); f,n,p=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); N=p+1
A=[dict() for _ in range(n)]; b=[mpf(0)]*n
for l in open(f):
    w=l.split()
    if w[0][0]=='#': continue
    if w[0]=='a': i,j=int(w[1])-1,int(w[2])-1; assert 0<=j<=i<n; A[i][j]=mpf(w[3])
    else: assert w[0]=='b'; b[int(w[1])-1]=mpf(w[2])
def rhs_series(Y,c,M):
    """incremental: Y[a] list of coefficients 0..k known; returns coefficient k of f(Y); c stores partial series"""
    k=len(Y[0])-1; out=[]
    for a in range(3):
        L,G,D=(sum(M[t][a][q]*Y[q][k] for q in range(3)) for t in range(3)); s=c[a]
        s['L'].append(L); s['G'].append(G); s['D'].append(D)
        s['E'].append(mpf(1) if k==0 else sum(i*s['L'][i]*s['E'][k-i] for i in range(1,k+1))/k)       # exp, L_0=0
        s['R'].append(mpf(1) if k==0 else sum(s['D'][i]*s['R'][k-i] for i in range(1,k+1)))            # 1/(1-D), D_0=0
        out.append(s['E'][k]+sum(s['G'][i]*s['R'][k-i] for i in range(k+1)))
    return out
new=lambda:[{x:[] for x in 'LGDER'} for _ in range(3)]
for seed in tuple(int(x) for x in os.environ.get("SYSTEMS","7,8,9").split(",")):
    r=random.Random(seed); M=[[[mpf(r.randint(-9,9))/5 for _ in range(3)] for _ in range(3)] for _ in range(3)]
    Y=[[mpf(0)] for _ in range(3)]; c=new()
    for k in range(N): v=rhs_series(Y,c,M); [Y[a].append(v[a]/(k+1)) for a in range(3)]
    exact=Y
    S=[[[mpf(0)] for _ in range(3)] for _ in range(n)]; C=[new() for _ in range(n)]; U=[[mpf(0)] for _ in range(3)]
    for k in range(N):
        K=[rhs_series(S[i],C[i],M) for i in range(n)]
        for a in range(3):
            U[a].append(sum(b[j]*K[j][a] for j in range(n)))
            for i in range(n): S[i][a].append(sum((x*K[j][a] for j,x in A[i].items()),mpf(0)))
    print('system',seed,'relative defects at orders 1..%d:'%N,' '.join(mp.nstr(max(abs(U[a][k]-exact[a][k]) for a in range(3))/max(abs(exact[a][k]) for a in range(3)),2) for k in range(1,N+1)))
print('stages',n,'implicit',sum(1 for i in range(n) if A[i].get(i,0)!=0),'max|a|',mp.nstr(max(abs(x) for r in A for x in r.values()),4),'max|b|',mp.nstr(max(map(abs,b)),4))
