"""All rooted trees: b . x(forest) = 1/gamma, generated from scratch.  Works with numpy float arrays or object (mpmath) arrays."""
from functools import lru_cache
def build_trees(N):
    """trees[n] = list of sorted tuples of (order,index) children"""
    T={1:[()]}
    for n in range(2,N+1):
        out=[]
        def rec(rem,mx,cur):
            if rem==0: out.append(tuple(cur)); return
            for o in range(min(rem,mx[0]),0,-1):
                top=len(T[o])-1 if o<mx[0] else mx[1]
                for i in range(top,-1,-1): rec(rem-o,(o,i),cur+[(o,i)])
        rec(n-1,(n-1,len(T[n-1])-1),[]); T[n]=out
    return T
def residuals(A,b,N,one,dot):
    """max |b.x - 1/gamma| and max |gamma b.x - 1| for each order"""
    T=build_trees(N); ph={};ga={}; out=[]
    for n in range(1,N+1):
        m=mr=0
        for i,t in enumerate(T[n]):
            x=one.copy(); g=n
            for ch in t: x=x*ph[ch]; g*=ga[ch]
            ga[n,i]=g
            if n<N: ph[n,i]=dot(A,x)
            r=abs(dot(b,x)-one[0]/g); m=max(m,r); mr=max(mr,r*g)
        out.append((n,len(T[n]),m,mr))
    return out
