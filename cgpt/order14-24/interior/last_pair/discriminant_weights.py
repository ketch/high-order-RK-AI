"""Exact support functions of the cofactor minors and the sextic discriminant."""
from itertools import permutations,combinations
from fractions import Fraction
from functools import reduce
import sympy as s
a=s.symbols('a:7');z=s.Symbol('z')
mon=s.Poly(s.discriminant(sum(v*z**j for j,v in enumerate(a)),z),*a).monoms()
def minors():
 # In row d col l, term proportional to f_{d-shift}.
 arr=[(0,lambda i:1),(1,lambda i:1),(2,lambda i:1),(1,lambda i:Fraction(1,i+1)),
 (2,lambda i:Fraction(1,i+1)),(2,lambda i:Fraction(1,(i+1)*(i+2)))]
 ans=[]
 for miss in range(1,8):
  row=[d for d in range(1,8) if d!=miss];coef={}
  for perm in permutations(range(6)):
   e=[0]*5;v=(-1)**sum(i>j for t,i in enumerate(perm) for j in perm[t+1:])
   for d,q in zip(row,perm):
    shift,fun=arr[q];i=d-shift
    if not 1<=i<=5:v=0;break
    e[i-1]+=1;v*=fun(i)
   t=tuple(e);coef[t]=coef.get(t,0)+v
  ans.append([t for t,v in coef.items() if v])
 return ans
m=tuple(minors())
def weight(w):
 vs=[min(sum(ei*wi for ei,wi in zip(e,w)) for e in co) for co in m]
 return min(sum(ei*wi for ei,wi in zip(e,vs)) for e in mon)-10*w[0]-5*w[4]
