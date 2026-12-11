import sys, mpmath as mp
sys.path.insert(0,'.')
import ranks
from ranks import load, trees
mp.mp.dps=110
fn=sys.argv[1]
A,b=load(fn); n=len(A); c=[mp.fsum(r) for r in A]
AT=lambda v:[mp.fsum(A[i][j]*v[i] for i in range(n)) for j in range(n)]
y=[1-x for x in c]
D1=[u-v for u,v in zip(AT(b),[yi*bi for yi,bi in zip(y,b)])]
yb=[yi*bi for yi,bi in zip(y,b)]
D2=[u-v for u,v in zip(AT(yb),[yi**2*bi/2 for yi,bi in zip(y,b)])]
print('max|D1|',mp.nstr(max(abs(x) for x in D1),3),' max|D2|',mp.nstr(max(abs(x) for x in D2),3))
# E_7 basis, test e_n in E_7
T=trees(8); Aphi={}; vecs=[]
Av=lambda v:[mp.fsum(A[i][j]*v[j] for j in range(i+1)) for i in range(n)]
for s in range(1,9):
    for t in T[s]:
        v=[mp.mpf(1)]*n
        for (k,ch) in t: v=[x*y for x,y in zip(v,Aphi[(k,ch)])]
        Aphi[(s,t)]=Av(v); vecs.append(v)
M=mp.matrix(vecs).T  # n x m
# least squares residual of e_n in span
U,S,V=mp.svd_r(M)
r=sum(1 for s in S if s>S[0]*mp.mpf('1e-45'))
Ur=U[:, :r]
e=mp.matrix([0]*(n-1)+[1])
res=e-Ur*(Ur.T*e)
print('rank E_7 =',r,' dist(e_n, E_7)=',mp.nstr(mp.norm(res),3))
