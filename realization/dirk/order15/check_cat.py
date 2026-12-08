"""All caterpillar conditions b w(A,C) 1 = integral, |w| <= p-1, from a tableau file only. usage: check_cat.py FILE P"""
import sys
from mpmath import mp, mpf, nstr
mp.dps=110; a={}; b={}
for l in open(sys.argv[1]):
    q=l.split()
    if q and q[0]=='a': a[int(q[1])-1,int(q[2])-1]=mpf(q[3])
    if q and q[0]=='b': b[int(q[1])-1]=mpf(q[2])
n=len(b); p=int(sys.argv[2]); assert all(j<=i for i,j in a)
A=[[a.get((i,j),mpf(0)) for j in range(i+1)] for i in range(n)]; c=[sum(r) for r in A]
layer=[([mpf(1)]*n,mpf(1))]   # column, coefficient of t^l
for l in range(p+1):
    d=[abs(sum(b[i]*v[i] for i in range(n))-k/(l+1)) for v,k in layer]
    print(f'length {l}: {len(d)} words, largest residual {nstr(max(d),3)}, words with residual > 1e-20: {sum(x>1e-20 for x in d)}',flush=True)
    if l==p: break
    layer=[e for v,k in layer for e in (([sum(A[i][j]*v[j] for j in range(i+1)) for i in range(n)],k/(l+1)),([c[i]*v[i] for i in range(n)],k))]
print('nodes',[nstr(x,8) for x in c]); print('diagonal',[nstr(A[i][i],6) for i in range(n)])
