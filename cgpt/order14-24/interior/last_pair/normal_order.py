"""Divisor order from a common power in the seven cofactors on a local branch."""
from algebra import pol,qcols
from functools import cache
from fractions import Fraction
from itertools import combinations
from math import factorial
from sympy import Poly,discriminant, symbols

@cache
def sextic_terms():
    alpha=symbols('a:7');z=symbols('z')
    return Poly(discriminant(sum(v*z**i for i,v in enumerate(alpha)),z),*alpha).terms()

def order(units,w,base,precision):
    if w[0] or w[-1]:return 0
    mod=base**precision
    vals=[(v*base**j).rem(mod) for v,j in zip(units,w)]
    M=qcols(vals)
    @cache
    def det(cols):
        if not cols:return pol(1)
        row=M[6-len(cols)]
        return sum(((-1)**i*(row[j]*det(cols[:i]+cols[i+1:])).rem(mod) for i,j in enumerate(cols) if row[j]),pol(0)).rem(mod)
    raw=[(-1)**j*k*det(tuple(i for i in range(7) if i!=j)) for j,k in enumerate([1,-27,225,-825,1485,-1287,429])]
    def val(x):
        if not x:return precision
        n=0
        while not x.rem(base):n+=1;x=x/base
        return n
    shift=min(val(z) for z in raw)
    if shift==0:return 0
    if shift==precision:return 10*shift
    # After common division each coefficient is known modulo base^(precision-shift).
    q=precision-shift;mod=base**q
    co=[z/base**shift for z in raw]
    @cache
    def power(i,j):
        return (power(i,j-1)*co[i]).rem(mod) if j else pol(1)
    result=pol(0)
    for e,c in sextic_terms():
        v=pol(int(c))
        for i,j in enumerate(e):
            if j:v=(v*power(i,j)).rem(mod)
        result+=v
    return 10*shift+min(q,val(result.rem(mod)))
