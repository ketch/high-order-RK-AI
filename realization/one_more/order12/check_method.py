"""Independent check of a tableau file (lines 'a i j v', 'b i v'): imports nothing from the construction.
1. all caterpillar conditions b w(A,C) 1 = <w(J,t)1>, one by one for every word w with |w| <= 12 (length 12 belongs to order 13);
2. dimensions of F_k and Fh_k (singular values in extended precision).
Run: python3 check_method.py methods/cat_s19_p12.txt [digits]"""
import sys
from fractions import Fraction
from mpmath import mp, mpf, matrix, svd_r
mp.dps=int(sys.argv[2]) if len(sys.argv)>2 else 60
a={};b={}
for l in open(sys.argv[1]):
    if l[0]=='#': continue
    w=l.split()
    if w[0]=='a': a[int(w[1])-1,int(w[2])-1]=mpf(w[3]); assert int(w[2])<int(w[1])
    else: b[int(w[1])-1]=mpf(w[2])
n=len(b); rows=[[(j,a[i,j]) for j in range(i) if a.get((i,j),0)!=0] for i in range(n)]
b=[b[i] for i in range(n)]; c=[sum((v for _,v in r),mpf(0)) for r in rows]
print("stages",n,"nodes",[mp.nstr(q,6) for q in c])
def Amul(x): return [mp.fsum(v*x[j] for j,v in r) for r in rows]
worst=[mpf(0)]*13; count=[0]*13
def rec(x,P,L):
    ex=sum(q/(k+1) for k,q in P.items()); val=mp.fsum(p*q for p,q in zip(b,x))
    worst[L]=max(worst[L],abs(val-mpf(ex.numerator)/ex.denominator)); count[L]+=1
    if L==12: return
    rec(Amul(x),{k+1:q/(k+1) for k,q in P.items()},L+1)
    rec([p*q for p,q in zip(c,x)],{k+1:q for k,q in P.items()},L+1)
rec([mpf(1)]*n,{0:Fraction(1)},0)
for L in range(13): print("length",L,"words",count[L],"max residual",mp.nstr(worst[L],3))
def rank(V):
    """pivoted Gram-Schmidt on normalized columns; returns rank, smallest accepted and largest rejected norm"""
    V=[list(v) for v in V]; out=[]; lo=None
    nr=lambda v: mp.sqrt(mp.fsum(q*q for q in v))
    V=[[q/nr(v) for q in v] for v in V if nr(v)>mpf(10)**(-mp.dps/2)]
    while V:
        k=max(range(len(V)),key=lambda k:nr(V[k])); m=nr(V[k])
        if m<mpf(10)**(-mp.dps*0.5): return out,lo,m
        lo=m; u=[q/m for q in V.pop(k)]; out.append(u)
        for t in range(len(V)):
            s=mp.fsum(p*q for p,q in zip(u,V[t])); V[t]=[q-s*p for p,q in zip(u,V[t])]
    return out,lo,mpf(0)
At=[[(i,a[i,j]) for i in range(j+1,n) if a.get((i,j),0)!=0] for j in range(n)]
def Tmul(x): return [mp.fsum(v*x[i] for i,v in r) for r in At]
F=[];Fh=[]
for k in range(2,9):
    mu=[p-q**k/k for p,q in zip(Amul([q**(k-1) for q in c]),c)]
    F,l1,h1=rank(F+[Amul(v) for v in F]+[[p*q for p,q in zip(c,v)] for v in F]+[mu])
    mh=[p-w*(1-q**k)/k for p,w,q in zip(Tmul([w*q**(k-1) for w,q in zip(b,c)]),b,c)]
    Fh,l2,h2=rank(Fh+[Tmul(v) for v in Fh]+[[p*q for p,q in zip(c,v)] for v in Fh]+[mh])
    s=lambda q: mp.nstr(q,2) if q is not None else '-'
    print("k",k,"dim F_k",len(F),"(accepted >=",s(l1),", rejected <=",s(h1),")  dim Fh_k",len(Fh),"(",s(l2),",",s(h2),")")
h=[p-w*(1-q) for p,w,q in zip(Tmul(b),b,c)]; print("max |h|",mp.nstr(max(abs(q) for q in h),3))
