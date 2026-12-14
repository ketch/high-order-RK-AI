"""Exact representatives for the two T=X centres in round seven."""
from pathlib import Path
import json
import sympy as sp

x, z = sp.symbols('x z')
p = 1000003
k = sp.Rational(1, 2)
q = 8*x*x-8*x-1
D = (24*x-sp.Rational(53, 2))/(20*x-24)
T, s, beta = x, 2, 12

def red(v):
    a, b = sp.fraction(sp.cancel(v))
    return sp.rem(a*sp.invert(b, q, x), q, x)

a, b = [0, 1], [0, 0]
for j in range(1, 6):
    a.append(x*a[-1])
    b.append(x*b[-1]+(k**(j-1)-k*k*(6*k*k-15*k+10))/(k-1))
def L(v):
    return 4*v[6]-(9+6*k)*v[5]+(5+15*k)*v[4]-10*k*v[3]
n = [red(A*L(b)-B*L(a)) for A,B in zip(a,b)]
assert n[1]==n[2]==0 and n[3]!=0
for j in range(3, 7):
    assert red(j*(j-1)*D*T*n[j-2]+j*(D*s-(j+1)*(D+T))*n[j-1]
               +((j+1)*(j+2-s)-beta)*n[j])==0
v = json.loads(Path('../round7/boundary.json').read_text())['third']
def rep(key):
    return sp.Poly.from_list(v[key][::-1], z, modulus=p)
h = rep('h')
factor = h.gcd(rep('T')-rep('x'))
assert factor.degree()==2
for name, value in zip(('k','x','D','T','s','beta'), (k,x,D,T,s,beta)):
    f, g = sp.fraction(sp.cancel(value))
    assert ((rep(name)*sp.Poly(g.subs(x,rep('x').as_expr()),z,modulus=p)-
             sp.Poly(f.subs(x,rep('x').as_expr()),z,modulus=p)) % factor).is_zero
assert ((8*rep('x')**2-8*rep('x')-1)%factor).is_zero
assert (rep('x')%factor).degree()==1
print('Exact two centres, T=X, projected factor mod',p,factor.as_expr())
