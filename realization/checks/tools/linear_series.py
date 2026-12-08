# Usage: linear_series.py FILE STAGES ORDER SEED. Order for linear problems (explicit or DIRK); prints the relative error at each order through ORDER+1.
# y' = M(t) y, M(t) = sum M_k t^k, random 3x3 matrices; compare power series of one step with the exact one
import sys, random
from mpmath import mp, mpf
mp.dps=130
f,s,p,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); random.seed(seed)
A=[[mpf(0)]*s for _ in range(s)]; b=[mpf(0)]*s
for l in open(f):
    w=l.split()
    if not w or w[0]=='#' : continue
    if w[0]=='a': A[int(w[1])-1][int(w[2])-1]=mpf(w[3])
    elif w[0]=='b': b[int(w[1])-1]=mpf(w[2])
    else: raise ValueError(l)
assert all(A[i][j]==0 for i in range(s) for j in range(i+1,s))
c=[sum(r) for r in A]; d=3
M=[[[mpf(random.randint(-99,99))/50 for _ in range(d)] for _ in range(d)] for _ in range(p+1)]
mv=lambda m,v:[mp.fdot(m[i],v) for i in range(d)]
y0=[mpf(1),mpf(2)/3,mpf(-1)/2]
Y=[[y0[:] for _ in range(s)]]; y=[y0]
for j in range(p+1):
    F=[]
    for i in range(s):
        v=[mpf(0)]*d
        for k in range(j+1):
            u=mv(M[k],Y[j-k][i]); v=[a+c[i]**k*x for a,x in zip(v,u)]
        F.append(v)
    ex=[mpf(0)]*d
    for k in range(j+1): ex=[a+x for a,x in zip(ex,mv(M[k],y[j-k]))]
    ex=[x/(j+1) for x in ex]; y.append(ex)
    nu=[mp.fdot(b,[F[i][q] for i in range(s)]) for q in range(d)]
    e=max(abs(a-x) for a,x in zip(nu,ex))/max(map(abs,ex))
    print(j+1, mp.nstr(e,3))
    Y.append([[mp.fdot(A[i],[F[l][q] for l in range(s)]) for q in range(d)] for i in range(s)])
