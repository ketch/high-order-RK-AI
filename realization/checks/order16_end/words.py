"""words.py DUMP...   Openings written by ends.cpp: dim F_k (k = 1..8) recomputed from ALL words w in A, C with |w| <= k:
F_k is spanned by w1 - ka_w C^|w| 1, where w(J,t)1 = ka_w t^|w|. Independent of the recursion used in ends.cpp.
"""
import sys, random
from collections import Counter
random.seed(1)
def dims(A,P):
    n=len(A); c=[sum(r)%P for r in A]; lev=[([1]*n,1)]; pw=[1]*n; B={}; out=[]
    for k in range(1,9):
        new=[]
        for v,ka in lev:
            new.append(([sum(a*x for a,x in zip(A[i],v))%P for i in range(n)],ka*pow(k,-1,P)%P)); new.append(([c[i]*v[i]%P for i in range(n)],ka))
        pw=[x*y%P for x,y in zip(pw,c)]; lev=new
        for v,ka in lev:
            w=[(x-ka*y)%P for x,y in zip(v,pw)]
            for j in sorted(B):
                if w[j]: f=w[j]; w=[(x-f*y)%P for x,y in zip(w,B[j])]
            j=next((i for i,x in enumerate(w) if x),None)
            if j is not None: f=pow(w[j],-1,P); B[j]=[x*f%P for x in w]
        out.append(len(B))
    return out
res=Counter()
for fn in sys.argv[1:]:
    L=open(fn).read().split('# ')[1:]
    for t in L:
        l=t.split('\n'); P,n=int(l[1].split()[1]),int(l[1].split()[3]); A=[[int(x) for x in l[2+i].split()] for i in range(n)]
        assert all(len(A[i])==i for i in range(n)); A=[r+[0]*(14-len(r)) for r in A]
        d=dims([r[:n] for r in A],P); res[l[0].split(', dim F_8')[0],'words: dim F_4..F_8 on the %d stages'%n,tuple(d[3:])]+=1
for k,v in sorted(res.items()): print(v,*k)
