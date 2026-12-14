"""The reduced universal scale discriminant in five homogeneous shape coordinates."""
from discriminant_weights import *
from sympy.polys.rings import ring
R,*v=ring('x1,x2,x3,x4,x5',s.QQ)
col=[(0,lambda i:1),(1,lambda i:1),(2,lambda i:1),(1,lambda i:Fraction(1,i+1)),(2,lambda i:Fraction(1,i+1)),(2,lambda i:Fraction(1,(i+1)*(i+2)))]
ms=[]
for miss,k in enumerate([1,-27,225,-825,1485,-1287,429],1):
 ds=[d for d in range(1,8) if d!=miss];total=R.zero
 for perm in permutations(range(6)):
  value=R(k*(-1)**(miss-1+sum(i>j for a,i in enumerate(perm) for j in perm[a+1:])))
  for d,q in zip(ds,perm):
   shift,fn=col[q];i=d-shift
   if not 1<=i<=5:break
   value*=v[i-1]*fn(i)
  else:total+=value
 ms.append(total)
fac=s.Poly(s.discriminant(sum(y*z**j for j,y in enumerate(a)),z),*a)
powers=[[g**j for j in range(11)] for g in ms]
out=R.zero
for e,c in fac.terms():
 t=R(int(c))
 for i,k in enumerate(e):
  if k:t*=powers[i][k]
 out+=t
out=out.exquo(v[0]**10*v[-1]**5)
