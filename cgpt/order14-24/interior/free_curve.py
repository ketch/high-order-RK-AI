from fractions import Fraction
from math import factorial
from shapes import *
from algebra import value
from fiber import scale_test
from pencils import dd,interp
import sympy as S

def verify(curve,h,q):
    # D(l) has degree at most five: subtract l times the final J^2 q
    # from the J^2(h+lq) column before taking the determinant.
    vals=[tail_test(combine(h,q,1,j),q) for j in range(6)]
    coeff=[pol(0)]*6
    falling=[1]
    for i in range(6):
        for j,v in enumerate(falling):coeff[j]+=vals[0]*Fraction(v,factorial(i))
        vals=[y-x for x,y in zip(vals,vals[1:])]
        falling=[u-i*v for u,v in zip([0]+falling,falling+[0])]
    H,Q=-h[0],q[0]
    assert Q.rem(curve) and coeff[5].rem(curve)
    for k in (0,1):
        cleared=sum((coeff[j]*(j if k else 1)*H**(j-k)*Q**(5-j)
                     for j in range(k,6)),pol(0))
        assert not cleared.rem(curve)
    p,A,B=1009,6,159
    assert not value(curve,A,B,p)
    hc=[value(v,A,B,p) for v in h];qc=[value(v,A,B,p) for v in q]
    d=interp([dd(hc,qc,p,j) for j in range(6)],p)
    assert d.degree()==5
    scalar=S.Poly.from_list([qc[0],hc[0]],d.gens[0],modulus=p)
    e=d.exquo(scalar**2); roots=[i for i in range(p) if not e.eval(i)]
    assert len(roots)==e.degree()==3 and d.nth(5)
    for r in roots:
        assert scale_test([(u+r*v)%p for u,v in zip(hc,qc)],p,report=True)==(True,True)
    print('[X] free II-beta cubic: exact square factor is an inadmissible zero linear term;', 
          'three residual roots at',p,A,B,roots,'all fail both scale tests')

if __name__=='__main__':
    h,q,rc,pairs,_=regular('IIb','F2')
    curve,=[z for z in prim([v for l in pairs for v in l])[1].factors() if z.deg()==(3,3)]
    verify(curve,h,q)
