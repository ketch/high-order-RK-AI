"""Observed order on a nonlinear problem with known solution, in high precision. python3 convergence.py FILE DIGITS [2]
Problem: y1' = y2 y3, y2' = -y1 y3, y3' = -k^2 y1 y2 (Jacobi elliptic functions sn, cn, dn), k^2 = 1/2, t in [0,1]. Reference: mpmath.ellipfun.
Problem 2: y1' = y2 y3 - y1, y2' = 1/(1+y1^2) - y2, y3' = y1 y2 - y3/2. Reference: mpmath.odefun (Taylor series)."""
import sys
from verify_file import read
import mpmath as mp
s,a,b=read(sys.argv[1]); mp.mp.dps=int(sys.argv[2]); R=[[] for _ in range(s)]
for (i,j),x in a.items(): R[i-1].append((j-1,mp.mpf(x.numerator)/x.denominator))
B=[(i-1,mp.mpf(x.numerator)/x.denominator) for i,x in b.items()]; m=mp.mpf(1)/2
print("stages",s,"max |a| %.3g, max |b| %.3g, max row sum of |a| %.3g, sum |b| %.3g"%(max(abs(x) for r in R for _,x in r),max(abs(x) for _,x in B),max(sum(abs(x) for _,x in r) for r in R if r),sum(abs(x) for _,x in B)))
f=lambda y:(y[1]*y[2],-y[0]*y[2],-m*y[0]*y[1]); ex=[mp.ellipfun(q,1,m=m) for q in ('sn','cn','dn')]; old=None; y00=[mp.mpf(0),mp.mpf(1),mp.mpf(1)]
if len(sys.argv)>3:
    f=lambda y:(y[1]*y[2]-y[0],1/(1+y[0]**2)-y[1],y[0]*y[1]-y[2]/2); y00=[mp.mpf(1)/3,mp.mpf(1),mp.mpf(1)/2]; ex=mp.odefun(lambda t,y:list(f(y)),0,y00)(1)
for N in (4,8,16,32,64):
    h=mp.mpf(1)/N; y=y00[:]
    for _ in range(N):
        K=[]
        for r in R: K.append(f([y[c]+h*mp.fsum(x*K[j][c] for j,x in r) for c in range(3)]))
        y=[y[c]+h*mp.fsum(x*K[j][c] for j,x in B) for c in range(3)]
    e=max(abs(u-v) for u,v in zip(y,ex)); print(N,"error",mp.nstr(e,4),"observed order",mp.nstr(mp.log(old/e,2),5) if old else '',flush=True); old=e
