"""Tests of the structure used in Lemmas 1 and 2 on a stored tableau (numerical, 90 digits): dimensions of F_k, K^Z in F_6, F_7 = K^Z + <t,ct,k>,
t_20, sum b t^2, sum b c t^2, sum b t k. usage: structure.py FILE"""
import sys
from math import comb
from mpmath import mp, mpf, nstr
mp.dps=110; a={}; b={}; TOL=mpf(10)**-55
for l in open(sys.argv[1]):
    q=l.split()
    if q and q[0]=='a': a[int(q[1])-1,int(q[2])-1]=mpf(q[3])
    if q and q[0]=='b': b[int(q[1])-1]=mpf(q[2])
n=len(b); A=[[a[i,j] for j in range(i+1)] for i in range(n)]; c=[sum(r) for r in A]; Z=[1,2,3,5]; lo=[mpf(9)]; hi=[mpf(0)]
def reduce(v,B):
    for w,p in B: g=v[p]; v=[x-g*y for x,y in zip(v,w)] if g!=0 else v
    return v
def add(v,B):
    s=max(abs(x) for x in v)
    if s<TOL: hi[0]=max(hi[0],s); return False
    v=reduce([x/s for x in v],B); p=max(range(n),key=lambda i:abs(v[i])); m=abs(v[p])
    if m<TOL: hi[0]=max(hi[0],m); return False
    lo[0]=min(lo[0],m); B.append(([x/v[p] for x in v],p)); return True
def inside(v,B): s=max(abs(x) for x in v); r=max(abs(x) for x in reduce([x/s for x in v],B)); return nstr(r,2)
layer=[([mpf(1)]*n,mpf(1),0)]; F=[]; d=[]; S={}
for k in range(1,8):
    layer=[e for v,co,l in layer for e in (([sum(A[i][j]*v[j] for j in range(i+1)) for i in range(n)],co/(l+1),l+1),([c[i]*v[i] for i in range(n)],co,l+1))]
    for v,co,l in layer: add([x-co*y**l for x,y in zip(v,c)],F)
    d.append(len(F)); S[k]=F[:]
print('dim F_1..F_7',d,'smallest accepted pivot',nstr(lo[0],3),'largest rejected',nstr(hi[0],3))
e=lambda j:[mpf(int(i==j)) for i in range(n)]
print('F_5 on W: largest entry',nstr(max(abs(v[i]) for v,_ in S[5] for i in range(n) if i not in Z),3)); print('K^Z in F_6: residuals',[inside(e(j),S[6]) for j in Z])
t=next(v for v,_ in S[6] if max(abs(v[i]) for i in range(n) if i not in Z)>1e-20); t=[mpf(0) if i in Z else x/t[4] for i,x in enumerate(t)]
P7=[(-1)**(7+k)*comb(7,k)*comb(7+k,k) for k in range(8)]; K=lambda s: sum(k*P7[k]*s**k for k in range(1,8))
kk=[mpf(0) if i in Z else K(c[i])-(1/b[19] if i==19 else 0) for i in range(n)]; ct=[x*y for x,y in zip(c,t)]
print('t, ct, k in F_7: residuals',inside(t,S[7]),inside(ct,S[7]),inside(kk,S[7]),' t in F_6:',inside(t,S[6])); B=[(e(j),j) for j in Z]
print('K^Z, t, ct, k independent:',add(t,B),add(ct,B),add(kk,B)); s=lambda f: nstr(sum(b[i]*f(i) for i in range(n)),3)
print('t_20',nstr(t[19],3),' sum b t^2',s(lambda i:t[i]**2),' sum b c t^2',s(lambda i:c[i]*t[i]**2),' sum b t k',s(lambda i:t[i]*kk[i]),' k_20',nstr(kk[19],5)); print('nodes',[nstr(x,6) for x in c]); print('t',[nstr(x,4) for x in t])
