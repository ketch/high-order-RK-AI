"""A1 central nodes 0 and 1. Test the paired polynomial lines."""
import itertools as it
from math import factorial
from fractions import Fraction as F
import sympy as S

def shape(m,n,b):
    v=[0]*6
    v[m]=1
    for j in range(m,n):
        v[j+1]=v[j]*(j-n)*(j+n+3-b)*F(1,(j+1)*(j+1-m))
    return v

def tests(f,g):
    return [sum(x*y*F(factorial(i)*factorial(i+a+d)*factorial(j),
                      factorial(i+d)*factorial(i+j+a+d+1))
                for i,x in enumerate(f) for j,y in enumerate(g) if x and y)
            for d in range(1,4) for a in range(4-d)]


def primitive(expression, b, c):
    return S.Poly(expression,b,c,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()


def check():
    b,c=S.symbols('b c')
    ring=S.QQ.old_poly_ring(b,c)
    for m,n in ((1,1),(1,2),(2,2)):
        f,g=shape(m,5,b),shape(n,5,c)
        equations=[primitive(a,b,c) for a in tests(f,g)]
        def moment(a):
            return sum(v*w*F(factorial(i+a)*factorial(j),factorial(i+j+a+1))
                       for i,v in enumerate(f) for j,w in enumerate(g) if v and w)
        target=primitive(moment(1)*(moment(0)-moment(1)),b,c)
        coefficients=ring.ideal(*equations).in_terms_of_generators(target)
        polys=[S.Poly(ring.to_sympy(u),b,c,domain=S.QQ) for u in coefficients]
        den=S.ilcm(*(u.clear_denoms()[0] for u in polys))
        integers=[S.Poly(den*u.as_expr(),b,c,domain=S.ZZ) for u in polys]
        assert S.Poly(sum(u.as_expr()*e for u,e in zip(integers,equations))-den*target,
                      b,c,domain=S.ZZ).is_zero
        # Dropping the nonzero two-mass condition leaves these affine roots.
        B,C={(1,1):(1,9),(1,2):(0,10),(2,2):(1,10)}[m,n]
        assert all(e.subs({b:B,c:C})==0 for e in equations)
        assert target.subs({b:B,c:C})==0
        print('[X] central endpoints, valuation pair',m,n,'integer identity verified, multiplier',den,
              'cofactor bidegrees',[u.degree_list() for u in integers],
              'omit mass-product normalization, rational root',(B,C),flush=True)
        indices,drop,B,C={(1,1):((0,1,4),1,14,4),(1,2):((0,1,2),0,4,2),
                          (2,2):((0,1,2),1,5,9)}[m,n]
        full=primitive(target*f[5]*g[5],b,c)
        selected=[equations[i] for i in indices]
        co=ring.ideal(*selected).in_terms_of_generators(full)
        assert S.expand(sum(ring.to_sympy(u)*v for u,v in zip(co,selected))-full)==0
        values=[int(e.subs({b:B,c:C}))%17 for e in equations]
        nonzero=int(full.subs({b:B,c:C}))%17
        assert nonzero and values[drop] and all(values[i]==0 for i in indices if i!=drop)
        print('[X,M] reduced endpoint system',indices,'omit equation',drop,
              'root modulo 17',(B,C),'nonzero mass and leading-coefficient product',nonzero,flush=True)
if __name__=='__main__':check()
