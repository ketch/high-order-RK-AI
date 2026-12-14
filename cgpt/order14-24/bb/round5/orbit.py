"""Independently bound rational factor degrees by subset sums at squarefree primes."""
from pathlib import Path
import sys
from math import prod
from sympy import primerange
from interpolation import factors

def conv(f,g):
    r=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):r[i+j]+=a*b
    return r
w=Path(sys.argv[1]);h=list(map(int,(w/'identity').open().readline().split()))
rows=[list(map(int,s.split())) for s in (w/'factors').open()]
small=[(mu,co) for mu,n,*co in rows if n<423]
assert sorted(small)==sorted([(1,[2,3,2]),(2,[200,-470,321,20,-39,-60,36]),(3,[-1,1])])
big,=[co for mu,n,*co in rows if (mu,n)==(1,423)]
assert big==list(map(int,Path(__file__).with_name('ia-eliminant.txt').read_text().split()))
p0=big
for mu,co in small:
    for j in range(mu):p0=conv(p0,co)
assert all(a*h[-1]==b*p0[-1] for a,b in zip(p0,h,strict=True)) and len(p0)==440
possible=set(range(423))
for p in primerange(1009,2000):
    p=int(p);v=[a%p for a in big]
    if not v[-1]:continue
    fac=factors(v,p)
    if any(e!=1 for _,e in fac):continue
    lengths=sorted(len(g)-1 for g,e in fac)
    degrees={0}
    for j in lengths:degrees.update([i+j for i in degrees])
    old=possible;possible=possible & degrees
    if possible!=old:print('[X] prime',p,'squarefree factor degrees',lengths,'possible proper rational degrees remaining',len(possible)-2)
    if possible=={0,422}:break
assert possible=={0,422}
print('[P,X] coefficientwise product H and degree-422 irreducibility checked.')
