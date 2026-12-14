"""Exact sextic discriminant in opening coordinates."""
from slices import pol
import sympy as S
def disc(v):
    # Coefficient circuit from a generic sextic; every coefficient is integral.
    x=S.Symbol('x');z=S.symbols('z:7')
    d=S.Poly(S.discriminant(sum(y*x**i for i,y in enumerate(z)),x),*z)
    def horner(terms,i):
        if i==7:return pol(terms[0][1])
        by={}
        for e,u in terms:by.setdefault(e[i],[]).append((e,u))
        high=max(by);low=min(by);res=pol(0)
        for j in reversed(range(low,high+1)):
            res=res*v[i]
            if j in by:res+=horner(by[j],i+1)
        return res*v[i]**low
    return horner(d.terms(),0)
