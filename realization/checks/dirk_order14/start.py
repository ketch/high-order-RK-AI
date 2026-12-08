"""Starting values for certify.py, read off from the decimal tableau only (no file of parameters). For each half (the second one transposed and
reversed) the rows r_s on the stages <= s that are orthogonal to F_j, j = top useful order of stage s, their moments and structure constants. [N]
usage: start.py TABLEAU OUT"""
import sys, json
from mpmath import mp, mpf, matrix, nstr, factorial
mp.dps=110
A={};b={}
for l in open(sys.argv[1]):
    q=l.split()
    if q and q[0]=='a': A[int(q[1])-1,int(q[2])-1]=mpf(q[3])
    elif q and q[0]=='b': b[int(q[1])-1]=mpf(q[2])
n=len(b); A=[[A.get((i,j),mpf(0)) for j in range(n)] for i in range(n)]; c=[sum(r) for r in A]
ORD={2:2,3:3,4:4,5:5,6:5,7:6,8:6,9:7,10:7}; PRE={6:(5,4),7:(5,6),8:(5,6,7),9:(7,8),10:(7,8,9)}
def rowspace(vs,tol=mpf(10)**-60):     # echelon basis
    out=[]
    for v in vs:
        v=v[:]
        for p,w in out: f=v[p]; v=[x-f*y for x,y in zip(v,w)]
        p=max(range(len(v)),key=lambda i:abs(v[i]))
        if abs(v[p])<tol: continue
        f=v[p]; v=[x/f for x in v]; out=[(q,[x-w[p]*y for x,y in zip(w,v)]) for q,w in out]+[(p,v)]
    return out
def nullspace(vs,m):
    E=rowspace(vs); piv=[p for p,_ in E]; N=[]
    for f in range(m):
        if f in piv: continue
        v=[mpf(0)]*m; v[f]=mpf(1)
        for p,w in E: v[p]=-w[f]
        N.append(v)
    return N
def lsq(cols,y):          # coefficients of y in the columns; the residual is returned
    M=matrix([[cc[i] for cc in cols] for i in range(len(y))]); v=matrix(y); s=mp.lu_solve(M.T*M,M.T*v); r=M*s-v; return list(s),max(abs(x) for x in r)
def half(A,c):
    m=10; A=[r[:m] for r in A[:m]]; c=c[:m]; one=[mpf(1)]*m
    ap=lambda x:[sum(p*q for p,q in zip(r,x)) for r in A]; F={0:[]}
    for k in range(1,8):
        ck=[x**(k-1) for x in c]; new=[k*y-x**k for x,y in zip(c,ap(ck))]
        F[k]=[w for _,w in rowspace(F[k-1]+[ap(x) for x in F[k-1]]+[[p*q for p,q in zip(c,x)] for x in F[k-1]]+[new])]
    print('dim F_k on the half:',[len(F[k]) for k in range(8)])
    R={};d={}
    for s in range(2,11):
        j=ORD[s]; N=nullspace([x[:s] for x in F[j]],s); N=[v for v in N]
        # row with entry 1 at s and 0 at stage 1; the remaining freedom (rows of order >= j before s) is left as it comes
        best=max(N,key=lambda v:abs(v[s-1])); r=[x/best[s-1] for x in best]+[mpf(0)]*(m-s); R[s]=r
        assert len(N)==1+sum(1 for i in R if ORD[i]>=j),(s,len(N))
    R4=[sum(R[5][i]*A[i][k] for i in range(m)) for k in range(m)]; R4[0]=mpf(0); assert max(map(abs,R4[4:]))<1e-70; R[4]=R4     # r_5 A = r_4 modulo the origin row
    mom=lambda r,j:[sum(x*y**k for x,y in zip(r,c))/factorial(k) for k in range(1,j+1)]
    f={5:R[5]}; d['a']=mom(R[5],5); worst=mpf(0); x=R[5]
    def struct(s,L):      # r_s L - diag r_s = combination of earlier rows and the origin row
        r=R[s]; dg=A[s-1][s-1] if L=='A' else c[s-1]
        y=[sum(r[i]*A[i][k] for i in range(m)) for k in range(m)] if L=='A' else [p*q for p,q in zip(r,c)]
        co,res=lsq([R[i] for i in PRE[s]]+[[mpf(i==0) for i in range(m)]],[p-dg*q for p,q in zip(y,r)]); return dg,co[:-1],res
    y=[p*q for p,q in zip(R[5],c)]; co,res=lsq([R[5],R[4],[mpf(i==0) for i in range(m)]],y); d['xi'],d['th']=[co[0]],[co[1]]; worst=max(worst,res)
    for s,nm in zip(range(6,11),'bcdef'):
        d[nm]=mom(R[s],ORD[s]); ka,g,r1=struct(s,'A'); x,q,r2=struct(s,'C'); worst=max(worst,r1,r2); d['k%d'%s]=[ka]; d['x%d'%s]=[x]; d['g%d'%s]=g; d['m%d'%s]=q
    N=nullspace([d[k][:6] for k in 'cdef'],6); assert len(N)==2; d['u'],d['v']=N
    print('largest residual of the structure equations',nstr(worst,3),' diagonal',[nstr(A[i][i],4) for i in range(m)]); d['k3']=[A[2][2]]; d['k4']=[A[3][3]]
    return {k:[nstr(x,95) for x in v] for k,v in d.items()}
A2=[[A[n-1-j][n-1-i]*b[n-1-j]/b[n-1-i] for j in range(n)] for i in range(n)]; c2=[1-x for x in reversed(c)]      # transposed, reversed, scaled to column 1
assert max(abs(sum(r)-x) for r,x in zip(A2,c2))<1e-75
json.dump([half(A,c),half(A2,c2)],open(sys.argv[2],'x'),indent=0)
