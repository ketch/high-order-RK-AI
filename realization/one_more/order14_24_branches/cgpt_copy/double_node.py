"""A--A, coupled equal middle node, four left columns dependent.
Univariate determinants over Q. The indeterminate is w or the ratio of
the two nonzero coefficients. All arrays use ordinary polynomial degrees.
"""
import itertools as it
from math import factorial
from fractions import Fraction as F
import sympy as S

P,z=S.polys.rings.ring('z',S.QQ)
zero=P.zero; one=P.one
def T(v):return [zero]+v
def J(v):return [zero]+[q*F(1,i+1) for i,q in enumerate(v)]
def node(v,w):return [a-w*b for a,b in it.zip_longest(T(v),v,fillvalue=zero)]
def det(A):
    if len(A)==1:return A[0][0]
    return sum(((-1)**i*a*det([r[:i]+r[i+1:] for r in A[1:]]) for i,a in enumerate(A[0]) if a),zero)
def bilinear(v):
    return [sum((v[i]*F(factorial(i)*factorial(j),factorial(i+j+1)) for i in range(len(v))),zero) for j in range(1,6)]
def conditions(f,w):
    ops=[f,T(f),J(f),T(T(f)),T(J(f))]
    return [bilinear(node(v,w)) for v in ops]+[bilinear(v) for v in [J(J(f)),T(J(J(f))),J(J(J(f)))]]
def gcd_add(g,b):
    if not b:return g
    b=b.monic()
    return g.gcd(b) if g else b
def strip(g):
    while g and not g.get((0,),0):g=g.exquo(z)
    return g.monic() if g else g
def shape(m,n,iszero):
    D=(n-m)*(n+2)
    f=[zero]*6; f[m]=one
    if iszero:
        f[n]=z; w=zero
    else:
        a=F(1); w=z
        for i in range(m,n+1):
            f[i]=a*z**(n-i)
            a*=F((i-m)*(i+2)-D,(i+1)*(i+1-m))
    return f,w

def forms(m,n,iszero):
    f,w=shape(m,n,iszero)
    return conditions(f,w)

def run(m,n,iszero):
    rows=forms(m,n,iszero); g=zero
    for ix in it.combinations(range(len(rows)),5):
        g=gcd_add(g,det([rows[i] for i in ix]))
        if strip(g)==one:break
    g=strip(g)
    print(("w=0" if iszero else "w!=0"),(m,n),"partner rank gcd",str(g),flush=True)
    return g
if __name__=='__main__':
    for iszero in (False,True):
        for m,n in it.combinations(range(1,6),2):
            g=run(m,n,iszero)

