"""Identities for the F2 right-hand stages over the rational function field."""
from sympy import QQ
from sympy.polys.fields import field
from math import factorial
K,m=field('m',QQ)
zero,one=K.zero,K.one
def solve(M,r):
    n=len(M);t=[v[:]+[q] for v,q in zip(M,r)]
    for i in range(n):
        k=next(j for j in range(i,n) if t[j][i]);t[i],t[k]=t[k],t[i]
        t[i]=[v/t[i][i] for v in t[i]]
        for k in range(n):
            if k!=i:t[k]=[a-t[k][i]*b for a,b in zip(t[k],t[i])]
    return [r[-1] for r in t]
def pad(v):return v+[zero]*(8-len(v))
def shift(v):return [zero]+v[:-1]
def J(v):return [zero]+[v[i]/(i+1) for i in range(7)]
def apply(n,v):return sum((a*b for a,b in zip(n,v)),zero)
def minus(v,w,a):return [b-a*c for b,c in zip(v,w)]
def moment(i,d,end):
    return K(factorial(i)//factorial(i-d)) if i>=d and (end or i==d) else zero
b=(12*m**3-6*m*m-54*m+36)/(11*m*m-25*m+12);a=m*b
v=pad([zero,one,-b,2*a/3+b,-5*a/6-b/3,3*a/10]);h=pad([zero,zero,zero,one/3,-one/2,one/5])
om=J(v);sv=shift(v);basis=[h,v,sv,om]
g,*r=solve([[p[i] for p in basis] for i in (1,2,3,4)],[h[i-1] for i in (1,2,3,4)])
assert all(shift(h)[k]==sum((c*p[k] for c,p in zip([g]+r,basis)),zero) for k in range(8))
D=-sum(i*v[i] for i in range(8)); Z=-sum(i*(i-1)*v[i] for i in range(8))-2*D*v[2]
n7=[moment(i,1,1)+D*moment(i,1,0) for i in range(8)]
n9=[moment(i,2,1)+D*moment(i,2,0)+Z*moment(i,1,0) for i in range(8)]
sec=[moment(i,2,1) for i in range(8)]
for p in [v,h]: assert apply(n7,p)==apply(n9,p)==apply(sec,p)==zero
L=[om,J(h),minus(sv,v,g),minus(shift(h),h,g)]
n10=[zero]+solve([p[1:7] for p in L]+[[n9[i]/i**2 for i in range(1,7)],[one*(1+(i-1)%2)/i for i in range(1,7)]],[zero]*5+[one])+[zero]
L=[v,sv,shift(sv),om,shift(om),J(om)]
n11=[zero]+solve([p[1:] for p in L]+[[one*(1+(i-1)%3)/i for i in range(1,8)]],[zero]*6+[one])
for p in [v,sv,om]:
    assert apply(n9,p)==apply(n10,p)==apply(n11,p)==zero
qs=[n11[i+1]-g*n11[i] for i in range(1,7)]
assert all(vv*n9[1]==qs[0]*n9[i] for i,vv in enumerate(qs,1)) and n9[1]
qj=[n11[i+1]/(i+1) for i in range(1,7)]
u,w=solve([[n9[i],n10[i]] for i in (1,2)],qj[:2])
assert all(q==u*n9[i]+w*n10[i] for i,q in enumerate(qj,1))
print('exact in Q(m): shift of h, U5 generators, U6 generators, stage 11 multiplication without stage 10 and integration with stage 10')
