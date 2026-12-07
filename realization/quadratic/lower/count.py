"""Smallest number of stages from the steps of NOTES.md: Lemma 3 (e -> e+a costs h(h+1)/2 if (h-a+1)(h-a+2)/2 >= e+a) and e -> e+1 at cost e+1.
Prints N(p) (order p = k+1), the lower bound of ../../superlinear/PROOF.md, Corollary 2, and quadratic counts."""
import math
T=lambda m:m*(m+1)//2
K=5000; n=[1]+[10**12]*K; prev=[None]*(K+1)
for e in range(K):
    if n[e]+e+1<n[e+1]: n[e+1]=n[e]+e+1; prev[e+1]=(e,1,0)
    for a in range(1,min(K-e,4*int(math.isqrt(2*e))+6)+1):
        i=1
        i=max(1,(math.isqrt(8*(e+a)+1)-1)//2)
        while T(i)<e+a: i+=1
        h=i+a-1
        if n[e]+T(h)<n[e+a]: n[e+a]=n[e]+T(h); prev[e+a]=(e,a,h)
for k in range(K-1,-1,-1): n[k]=min(n[k],n[k+1])
assert all(n[T(M)]<=1+M*(M+1)*(4*M-1)//6 for M in range(1,90))
HH=lambda p:(p*p-2*p+8)/4
ev=[p for p in range(4,K,2) if n[p-1]>=HH(p)]; eu=[p for p in range(2,K) if n[p-1]>=T(p-1)+1]
print("last even p with N(p) >= (p^2-2p+8)/4:",max(ev)); print("last p with N(p) >= p(p-1)/2+1:",max(eu))
for p in (8,10,12,16,20,30,40,50,60,80,100,200,500,1000,5000):
    q=p//2; print(p,"N",n[p-1],"lower",round((2/3)*(q-3)**1.5-q/2) if q>=3 else '-',"quadratic",HH(p),"Euler",T(p-1)+1,"N/p^1.5 %.3f"%(n[p-1]/p**1.5))
def path(k):
    s=[]
    while k: s.append(prev[k]); k=prev[k][0]
    return s[::-1]
print("steps (e,a,h) for k=49:",path(49) if prev[49] else None)
