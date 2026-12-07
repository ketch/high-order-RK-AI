"""Independent check of a tableau file over Q. Does not import anything from this directory. Trees: level sequences (Beyer and Hedetniemi).
python3 -I verify_file.py FILE p      all trees of order <= p must hold, some tree of order p+1 must fail; a changed entry must be detected."""
import sys,time
from fractions import Fraction as Fr
def level_sequences(n):
    L=list(range(1,n+1))
    while True:
        yield L
        p=n-1
        while p>=0 and L[p]<=2: p-=1
        if p<0 or n<3: return
        q=p-1
        while L[q]!=L[p]-1: q-=1
        M=L[:p]
        for i in range(p,n): M.append(M[i-(p-q)])
        L=M
def read(f):
    a={};b={}
    for l in open(f):
        w=l.split()
        if l[0]=='#' or not w: continue
        if w[0]=='a': a[int(w[1]),int(w[2])]=Fr(w[3])
        elif w[0]=='b': b[int(w[1])]=Fr(w[2])
        else: raise Exception(l)
    s=max(i for i,j in a); assert all(j<i for i,j in a) and max(b)<=s; return s,a,b
def children(L):
    """subtrees of the root as tuples of relative levels"""
    out=[]; i=1
    while i<len(L):
        j=i+1
        while j<len(L) and L[j]>L[i]: j+=1
        out.append(tuple(x-L[i]+1 for x in L[i:j])); i=j
    return out
def check(s,a,b,p,stop=False):
    rows=[[(j-1,x) for (i,j),x in a.items() if i==r+1] for r in range(s)]; memo={}; bad=[]; count=[]
    def phi(t):
        """vector of products over the children, and gamma"""
        u=[Fr(1)]*s; g=len(t)
        for c in children(t):
            if c not in memo:
                v,h=phi(c); memo[c]=([sum((x*v[j] for j,x in r),Fr(0)) for r in rows],h)
            w,h=memo[c]; u=[x*y for x,y in zip(u,w)]; g*=h
        return u,g
    for n in range(1,p+1):
        k=m=0
        for L in level_sequences(n):
            u,g=phi(tuple(L)); m+=1; k+=sum((x*u[i-1] for i,x in b.items()),Fr(0))*g!=1
            if stop and k: return n
        bad.append(k); count.append(m)
    return count,bad
if __name__=="__main__":
    s,a,b=read(sys.argv[1]); p=int(sys.argv[2]); t=time.time(); count,bad=check(s,a,b,p); print(s,"stages; trees",count,"failing",bad,"%.1f s"%(time.time()-t)); assert not any(bad)
    print("first tree that fails has order",check(s,a,b,p+1,True)); key=sorted(a)[len(a)//2]; a[key]+=Fr(1,1000); print("after changing a",key,"by 1/1000: first failure at order",check(s,a,b,p+1,True))
