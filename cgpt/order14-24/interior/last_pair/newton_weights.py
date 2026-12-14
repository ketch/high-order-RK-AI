"""Local Newton polygons of the shape curve and its five coordinate functions."""
from tangent_rank import initial,ev,native,partial,pol,Poly,pointer,factor_a,Fibre,valuation,rev,a,b,flags,mon
from fixed_bases import bases
from fractions import Fraction
from math import gcd,lcm,factorial
from pathlib import Path
import sys

def taylor(V,R,L,cap):
    out=[];M=L**cap;d=V.deg()[1]
    for j in range(d+1):
        v=ev(V,R,M)
        if v:
            n,unit=valuation(v,L)
            out.append((n,unit.rem(L)*Fraction(1,factorial(j))))
        else:out.append((cap,pol(0)))
        if j<d:V=Poly(partial(V.p,1))
    return out

def slopes(co,lower):
    # The sentinel cap is an exact lower bound on an unknown coefficient's order.
    hull=[]
    for j,(v,h) in enumerate(co):
        while len(hull)>=2:
            i,g=hull[-2];m,l=hull[-1]
            if (l-g)*(j-m)<(v-l)*(m-i):break
            hull.pop()
        hull.append((j,v))
    return [s for (i,g),(m,l) in zip(hull,hull[1:]) if (s:=Fraction(g-l,m-i))>lower and s>=0]

def face(co,s):
    n=min(v+s*j for j,(v,h) in enumerate(co))
    row=[(j,h) for j,(v,h) in enumerate(co) if v+s*j==n]
    if any(not z for j,z in row):return n,None
    return n,sum((b**j*z for j,z in row),pol(0))
