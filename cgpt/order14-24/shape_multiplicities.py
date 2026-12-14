"""Lower bounds for rational linear factor multiplicities in the shape resultant."""
from fractions import Fraction
from math import comb
import sympy as S


def slopes(values):
    """Root valuations and their multiplicities from a lower Newton polygon."""
    hull=[]
    for point in sorted(values.items()):
        while len(hull)>=2:
            (a,u),(b,v)=hull[-2:]
            c,w=point
            if (v-u)*(c-b)<(w-v)*(b-a):
                break
            hull.pop()
        hull.append(point)
    assert hull[0][0]==0
    return [(Fraction(u-v,b-a),b-a) for (a,u),(b,v) in zip(hull,hull[1:])]


def local_orders(polys,variables,center):
    result=[]
    for poly in polys:
        coeffs={}
        for (*powers,i),a in S.Poly(poly,*variables).terms():
            coeffs.setdefault(tuple(powers),{})[i]=int(a)
        valued={}
        for monomial,a in coeffs.items():
            for d in range(max(a)+1):
                if sum(co*comb(i,d)*center**(i-d) for i,co in a.items() if i>=d):
                    valued[monomial]=d
                    break
        result.append(valued)
    return result


def coefficients(poly,index,weights):
    vals={}
    for exponents,v in poly.items():
        i=exponents[index]
        w=v+sum(a*b for a,b in zip(exponents,weights))
        vals[i]=min(vals.get(i,w),w)
    return vals


def norm_valuation(poly,degree,evaluate):
    return degree*poly[max(poly)]+sum(n*evaluate(v) for v,n in slopes(poly))


def multiplicity_bounds(W,D,T,V,variables):
    total=0
    for j in [*range(-5,3),9,10,11,12]:
        w,d,t,v=local_orders((W,D,T,V),variables,j)
        def at_c(c):
            def at_y(y):
                a=coefficients(t,0,(0,y,c))
                h=coefficients(v,0,(0,y,c))
                return norm_valuation(a,4,lambda x:min(n+i*x for i,n in h.items()))
            return norm_valuation(coefficients(d,1,(0,0,c)),18,at_y)
        val=norm_valuation(coefficients(w,2,(0,0,0)),228,at_c)
        assert val.denominator==1 and val>=0
        val=int(val);total+=val
        if val:print('[X] exponent at least',val,'for b minus',j,flush=True)
    print('[X] residual shape polynomial degree at most',5418-total,flush=True)
    return total
