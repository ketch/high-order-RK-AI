"""All rooted trees up to order K from a tableau file: how many conditions b Phi(t) = 1/gamma(t) are violated. usage: trees.py FILE K"""
import sys
from mpmath import mp, mpf, nstr
mp.dps=60; a={};b={}
for l in open(sys.argv[1]):
    q=l.split()
    if q and q[0]=='a': a[int(q[1])-1,int(q[2])-1]=mpf(q[3])
    if q and q[0]=='b': b[int(q[1])-1]=mpf(q[2])
n=len(b); T={}; num=[0,1,1,2,4,9,20,48,115,286]
def forests(m,top):          # multisets of trees with m vertices, trees in decreasing (size,index) <= top
    if m==0: yield (); return
    for k in range(min(m,top[0]),0,-1):
        for i in range(len(T[k])-1,-1,-1):
            if (k,i)<=top:
                for f in forests(m-k,(k,i)): yield ((k,i),)+f
for m in range(1,int(sys.argv[2])+1):
    T[m]=[]; bad=0; w=mpf(0)
    for f in (forests(m-1,(m-1,10**9)) if m>1 else [()]):
        v=[mpf(1)]*n; g=m
        for k,i in f: v=[x*y for x,y in zip(v,T[k][i][0])]; g*=T[k][i][1]
        r=abs(g*sum(b[i]*v[i] for i in range(n))-1); bad+=r>mpf(10)**-25; w=max(w,r)
        T[m].append(([sum(a.get((i,j),0)*v[j] for j in range(i+1)) for i in range(n)],g))
    assert len(T[m])==num[m]; print('order',m,'trees',len(T[m]),'violated',bad,'largest |gamma b Phi - 1|',nstr(w,3))
