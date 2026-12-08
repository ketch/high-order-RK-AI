"""Calibration on the stored order-12 methods with 19 stages: the left-half program of this folder (hp13.left) is given p, q, a, c10, c11 read off the stored tableau
and must reproduce c9, the values t at stages 5,7,..,11 and rows 5, 7..11 of A.  s11 is found from the stored t_11.   usage: calibrate12.py FILE"""
import sys
from hp13 import *
mp.dps=80; a={};b={}
for l in open(sys.argv[1]):
    w=l.split()
    if not w or l[0]=='#': continue
    if w[0]=='a': a[int(w[1]),int(w[2])]=mpf(w[3])
    else: b[int(w[1])]=mpf(w[2])
A=Z(19,19)
for (i,j),v in a.items(): A[i-1,j-1]=v
c=A.sum(1); t=A.dot(c**4)-c**5/5; t=t/t[4]; B=arr([b.get(i,0) for i in range(1,20)]); aa=c[4]; W=[4,6,7,8,9,10]
f=lambda s:left(arr([c[6]/aa,c[7]/aa,aa,c[9]/aa,c[10]/aa,s]),c[1]/aa)
# t_11 is a fractional linear function of x = tan s11: t = (u + v x)/(1 + w x), from three values
X=[mpf(1)/3,mpf(-2)/5,mpf(7)/4]; T=[f(mp.atan(x))[1][10] for x in X]; u,v,w=solve(np.array([[mpf(1),x,-y*x] for x,y in zip(X,T)],dtype=object),arr(T)); best=mp.atan((u-t[10])/(w*t[10]-v))
H,tt,h,Phi,WW=f(best); print('c9: computed - stored',mp.nstr(H.c[8]-c[8],3)); print('t at stages 5,7,..,11',[mp.nstr(tt[i]-t[i],2) for i in W]); print('max difference of A, rows 1..11',mp.nstr(max(abs(H.A[i,j]-A[i,j]) for i in range(11) for j in range(11)),3),' max|A|',mp.nstr(max(abs(x) for x in A[:11].ravel()),4))
print('order-12 equations: t_19 %s, b t^2 %s, b c t^2 %s'%tuple(mp.nstr(x,2) for x in (t[18],sum(B[i]*t[i]**2 for i in range(19) if i not in (1,2,3,5)),sum(B[i]*c[i]*t[i]**2 for i in range(19) if i not in (1,2,3,5)))))
