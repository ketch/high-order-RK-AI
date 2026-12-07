"""Recompute the numbers in Corollary 3 and the table of superlinear/general/NOTES.md (integers only).
Usage: python3 table.py"""
from math import isqrt
def delta_min(j):            # smallest delta >= 0 with j+1 <= delta^2+5 delta+3 (Theorem 1)
    d=max(0,(isqrt(4*j+17)-5)//2-1)
    while d*d+5*d+3<j+1: d+=1
    assert d==0 or (d-1)**2+5*(d-1)+3<j+1
    return d
def g_min(j):                # Theorem 2
    g=max(0,isqrt((j+1)//6)-2)
    while 6*(g+1)**2+g<j+1: g+=1
    assert g==0 or 6*g*g+g-1<j+1
    return g
def seq(K,start):            # smallest admissible d_0..d_K: longest path in the difference constraints
    d=[0]*(K+1)
    for k in range(1,K+1):
        c=[d[k-1]+g_min(k-1)]
        if k>=2: c.append(d[k-2]+delta_min(k-2))
        if start:
            if 2<=k<=5: c.append([1,2,3,5][k-2])
            if k>=6: c.append(d[k-1]+2)
        d[k]=max(c)
    return d
K=2500
D=seq(K,True); D0=seq(K,False)
def n(p):
    q=p//2
    return q+1+D[q]+(D[q-1] if p%2==0 else D[q]+1)
def old(p): return 5*(p//2)-(11 if p%2==0 else 8)
print("p now 5q-bound"); 
for p in (80,82,90,100,200,500,1000,2000,5000): print(p,n(p),old(p))
for par in (0,1): print("parity",par,"first improvement at p =",next(p for p in range(12+par,3000,2) if n(p)>old(p)))
assert all(n(p)>=old(p) for p in range(12,5001))
# formulas of Corollary 3, checked against the recursion with Theorems 1 and 2 only
for k in range(2,K+1):
    assert D0[k] >= (k-2)**1.5/3-1.25*k-1e-9,k
    # Theorem 1 alone
t=[0]*(K+1)
for k in range(2,K+1): t[k]=t[k-2]+delta_min(k-2); assert t[k]>=(k-2)**1.5/3-1.25*k-1e-9
for p in range(6,5001):
    q=p//2; cnt=q+1+t[q]+(t[q-1] if p%2==0 else t[q]); f=2/3*(q-3)**1.5-1.5*q
    assert cnt>=f-1e-9,p
    assert n(p)<=(p*p-2*p+8)/4 or p<24, (p,n(p))     # He-Huang count quoted in CONNECTIONS (even p)
for p in range(10,5001,2): assert n(p)<=(p*p-2*p+8)//4,(p,n(p))
first=next(q for q in range(3,10**6) if 2/3*(q-3)**1.5-1.5*q>5*q-11)
print("closed formula (b) first exceeds 5q-11 at q =",first)
def S(n,memo={1:0}):
    if n not in memo: memo[n]=S(n//2)+S((n+1)//2)+n-1
    return memo[n]
x=[p for p in range(12,5001,2) if n(p)>S(p+1)]
print("bound exceeds the relaxed-model count S(p+1) first at even p =",x[0] if x else None,"; at p=5000:",n(5000),"vs",S(5001))
for g in (1,2,3): print("growth exactly",g,"excluded by Theorem 2 from k =",next(k for k in range(1000) if g_min(k)>g))

# improvement proposed in CHECK.md: j+1 <= delta^2+3 delta+1
def delta_min(j):
    d=0
    while d*d+3*d+1<j+1: d+=1
    return d
D=seq(K,True); t=[0]*(K+1)
for k in range(2,K+1): t[k]=t[k-2]+delta_min(k-2); assert t[k]>=(k-2)**1.5/3-.75*k-1e-9
print("with the strict claim:",[(p,n(p)) for p in (40,50,60,80,100,200,500,1000,2000,5000)])
for par in (0,1): print("parity",par,"first improvement at p =",next(p for p in range(12+par,3000,2) if n(p)>old(p)))
for p in range(6,5001):
    q=p//2; assert q+1+t[q]+(t[q-1] if p%2==0 else t[q])>=2/3*(q-3)**1.5-q/2-1e-9
for p in range(10,5001,2): assert n(p)<=(p*p-2*p+8)//4,(p,n(p))
