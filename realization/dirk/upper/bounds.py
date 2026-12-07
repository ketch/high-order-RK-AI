"""The counts in the proofs of Theorems 4, 5 and 7 against the stated bounds, p <= 3000.  python3 bounds.py"""
from fractions import Fraction as Q
c=lambda a:(a+1)//2; D={1:1,2:2}; S=[0]
for k in range(1,3001): S.append(S[-1]+c(k))
for n in range(3,1600): q=c(n)-1; assert 1<=q<n-1<=2*q+1; D[n]=D[q]+(q+1)+(q+2-c(q+1))+S[n-1]-S[q]+(n-2-q)
N=lambda e:1 if e==0 else (e+1)**2//4+e
assert all(D[n]<=Q(n*n,4)+Q(5*n,2) for n in D)
for k in range(1,60): assert N(k)==1+1*(k>1)+sum(1+c(i) for i in range(2,k))+((1+c(k)) if k>1 else 1)
for p in range(3,3001):
    n,e=(p-1)//2,p//2-1; t=D[n]+n+1+N(e); assert n+e+2==p and e<=n and t<=Q(p*p,8)+Q(17*p,8)
    q=(p+1)//2; assert t>=(q*(q+1)//2 if p%2==0 else (q*q+1)//2)
for q in range(1,500): assert q+q*q//4+(q+1)**2//4-q==q*(q+1)//2 and 2*((q+1)**2//4)-q==(q*q+1)//2
print("all bounds hold;  proof count at p = 20, 40, 100, 1000:",[D[(p-1)//2]+(p-1)//2+1+N(p//2-1) for p in (20,40,100,1000)])
