"""NOTES.md, Section 7: values t_7, t_8 for Zhang's method of order 11 (17 stages), own evaluation (numerical), and its node pattern.
t_i: value at stage i >= 7 of the element y of F_5 normalized by u4 y = 1, where u4 (stages 4,5) annihilates F_4.   Run: python3 zhang_values.py"""
import os
import numpy as np
from mpmath import mp,mpf
mp.dps=40; f=os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../../search/solutions/s17_p11_zhang_rkresearch.txt")
A=np.array([[mpf(0)]*17 for _ in range(17)],dtype=object); b=[mpf(0)]*17
for l in open(f):
    w=l.split()
    if w and w[0]=='a': A[int(w[1])-1,int(w[2])-1]=mpf(w[3])
    elif w and w[0]=='b': b[int(w[1])-1]=mpf(w[2])
c=A.sum(axis=1); print("nodes",[mp.nstr(q,6) for q in c])
lv={}; new=[]; F=[]
for k in range(2,6): new=[A@v for v in new]+[c*v for v in new]+[A@c**(k-1)-c**k/k]; F+=new; lv[k]=list(F)
print("F_4 at stages >= 7: largest entry",mp.nstr(max(abs(q) for v in lv[4] for q in v[6:]),3))
m=lv[2][0]; s=m[4]/(m[4]-m[3]); n=max(lv[4],key=lambda v:abs(v[3])+abs(v[4])); s=n[4]/(n[4]-n[3]); u=lambda v:s*v[3]+(1-s)*v[4]
print("u4 F_4:",mp.nstr(max(abs(u(v)) for v in lv[4]),3)); y=max(lv[5],key=lambda v:abs(u(v))); t=y/u(y)
a,B=c[6]/c[3],c[7]/c[3]; print("t7,t8 =",mp.nstr(t[6],10),mp.nstr(t[7],10)," formulas:",mp.nstr(10*a**3-15*a**4+6*a**5,10),mp.nstr(B**2*(30*a*B**2-60*a*B+30*a-24*B**3+45*B**2-20*B),10))
