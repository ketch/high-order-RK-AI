"""Recover the generic scale on the I-alpha curve from two resultant derivatives."""
from fractions import Fraction

import sympy as sp

from ia_curve import curves
from algebra import grid_norm, pol, value
from shape import a,b


def run():
    P,Q,(curve,)=curves()
    assert len(P)==7 and len(Q)==8
    # For any polynomial of degree <=6 these weights give its derivative at 0
    # from values at 0,...,6. Each resultant has degree <=deg(P) in the shift.
    weights=[Fraction(-49,20),6,Fraction(-15,2),Fraction(20,3),Fraction(-15,4),Fraction(6,5),Fraction(-1,6)]
    assert all(sum(w*j**i for j,w in enumerate(weights))==int(i==1) for i in range(7))
    cvar=sp.Symbol('c')
    def base_value(poly):
        return Fraction(str(poly.rem(a-3).rem(b+2)))
    def base_row(row):
        return sp.Poly.from_list([base_value(v) for v in reversed(row)],cvar,domain=sp.QQ)
    baseP=base_row(P)
    assert baseP.degree()==6
    def derivative(index):
        result=pol(0)
        for j,w in enumerate(weights):
            perturbed=Q.copy()
            perturbed[index]+=j
            primitive=grid_norm(P,perturbed)
            # grid_norm drops the overall rational scalar. Restore it at
            # a full-degree rational opening before taking differences.
            baseQ=base_row(perturbed)
            assert baseQ.degree()==7
            norm=Fraction(baseP.resultant(baseQ))
            result+=w*norm/base_value(primitive)*primitive
        return result.rem(curve)
    first,constant=derivative(1),derivative(0)
    assert constant
    common=first.gcd(constant)
    A,B=first/common,constant/common
    assert A.deg()==B.deg()==(58,41)
    p,D,T=1009,2,802
    at=lambda f:value(f,D,T,p)
    assert not at(curve) and at(B)
    c=at(A)*pow(at(B),-1,p)%p
    def row(r):
        return sp.Poly.from_list([at(v) for v in reversed(r)],sp.Symbol('c'),modulus=p)
    gcd=row(P).gcd(row(Q))
    assert (row(P).degree(),row(Q).degree(),gcd.degree(),c)==(6,7,1,320)
    assert not gcd.eval(c)
    print('[P,X] I-alpha generic scale is rational in the bridge nodes; numerator and denominator bidegrees',A.deg(),B.deg(),'; place',p,D,T,'scale',c,flush=True)


if __name__=='__main__':
    run()
