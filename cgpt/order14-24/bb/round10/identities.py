"""Rational identities needed BEFORE reduction. Keep independent of all fitted norms."""
from al import *
from math import comb
import sympy as S
k,x,d,t,y=S.symbols('k x d t y')
F=inp(sys.argv[1])
a=[evalp(q,k,x) for q in F[:26]]
delta=a[25]
assert delta==6*k*x**2-15*k*x+10*k-4*x**3+9*x**2-5*x
def red(r,m):
 n,b=S.fraction(S.cancel(r))
 return S.rem(n*S.invert(b,m,k),m,k)
def leading(q,K,X,v,w,h,g):
 # k=K+t, X=X+v*t+y*t^w
 for order in range(h):
    for l in range(order//w+1):
       z=0
       for i,j,u in q:
          if j<l:continue
          for m in range(min(j-l,order-w*l)+1):
             e=order-w*l-m
             if e<=i:z+=u*comb(i,e)*comb(j,l)*comb(j-l,m)*K**(i-e)*X**(j-l-m)*v**m
       assert not (S.rem(z,g,k) if g is not None else z),(z,h,order)
for K,X,v,w,g,E,U,N,L in [(S.Rational(5,6),0,S.Rational(3,5),2,None,2,1,2,0),
    (1,0,-1,2,None,2,1,2,0),(S.Rational(3,2),2,0,1,None,3,3,1,1),
    (k,5-3*k,0,1,9*k*k-23*k+15,3,3,1,1)]:
 for i in [0,1,2,3,14,15,16,17,18,19,20,21,22,25]:
    leading(F[i],K,X,v,w,E if i<4 else U if i<17 else N if i<23 else L,g)
for wt,E,U,N,L in [(lambda i,j:i,9,7,4,1),(lambda i,j:j,7,7,4,3),(lambda i,j:i+j,13,11,7,3)]:
 for i in [0,1,2,3,14,15,16,17,18,19,20,21,22,25]:
    assert max(wt(l,m)for l,m,v in F[i])<=(E-(i==3 and L==3) if i<4 else U if i<17 else N if i<23 else L)
for i,j in [(3,3),(14,4),(15,3),(16,2),(22,5)]:assert min(u+v for u,v,_ in F[i])>=j
print('exact weight bounds including origin')
# Guards in the later-pivot argument
n=[0]+a[17:23]
M=S.Matrix([[k**j-k**3*(6*k*k-15*k+10),n[j],n[j+1]/(j+1)]for j in range(1,5)])
assert S.factor(S.gcd_list([M[[a for a in range(4)if i!=a],:].det() for i in range(4)]))==k**5*x**2*(k-1)
for f,X,r,H in [(6*k*k-15*k+10,k,k,1),
   (18*k**3-39*k*k+25*k-3,S.Rational(1,2),(36*k*k-63*k+45)/17,(-252*k*k+492*k-230)/17)]:
 def rem(z):return red(z.subs(x,X),f)
 for i in range(2,7):assert not rem(i*r*n[i-1]-(i-H)*n[i])
 for i in range(4):
    assert not rem(a[i])
    if H==1:assert not rem(a[i].diff(x))
 for i in [7,14]:
    u=sum(d**j*a[i+j] for j in range(3))
    assert not rem(u.subs(d,r)) and not rem(u.diff(d).subs(d,r))
    if H==1:assert not rem(u.diff(x).subs(d,r))
 if H==1:
    c=rem(n[2].diff(x)/n[2]-n[1].diff(x)/n[1])
    for i in range(2,7):assert not rem(n[i].diff(x)/n[i]-n[1].diff(x)/n[1]-(i-1)*c)
print('q and j recurrences, first variations and cofactor orders')
def residue(z):return S.rem(z,delta,k,x)
for i in range(2,7):assert not residue(n[i]-x*n[i-1])
T,B,U=[sum(d**j*a[i+j] for j in range(3)) for i in [4,7,14]]
for z in (T-x*U,B-2*U,U.subs(d,x),U.diff(d).subs(d,x)):assert not residue(z)
print('pure divisibility identities')
# Ensure that the arc input algebras really have the asserted geometric sizes.
for tag,degree in [('ct',18),('cn',9)]:
 it=iter(map(int,Path(tag+'.dat').read_text().split()))
 def get():return sum(S.Rational(next(it),next(it))*k**i for i in range(next(it)))
 f=get();K,X,D,s,b=[get()for i in range(5)]
 assert K==k and S.degree(f,k)==degree and S.Poly(f,k).is_irreducible
 for z in [k,k-1,X,D,delta.subs(x,X),n[1].subs(x,X)]:assert S.degree(S.gcd(z,f),k)==0
 print(tag,'guards and dimension',degree)

