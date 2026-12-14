"""Exclude all affine critical points of either coordinate on the moving I-alpha source curve."""
from functools import reduce
import sympy as sp

from ia_curve import build, curves
from ia_finite import normalize
from shape import a, b, pol
from algebra import deflate_norm, factor_a, linear_places, at_a, det, grid_norm
from algebraic import Fibre
from exceptional_elim import test_scale, value, polynomial


def clear(values):
    pairs=[normalize(v) for v in values]
    den=reduce(lambda d,z:d*z,[d for _,d in pairs],pol(1))
    return [v*(den/d) for v,d in pairs],den


def run():
    x,y=sp.symbols('a b')
    C,=curves()[2]
    # Exact partial derivatives with the original rational coefficients.
    expr=sp.sympify(str(C).replace('^','**'))
    partials=[pol(str(expr.diff(v)).replace('**','^')) for v in (x,y)]
    projected=[deflate_norm(C,v,[a,a-1])[0] for v in partials]
    mom,s,beta,P,Q,_,_=build()
    pars,pden=clear([y,s,beta]);pars.append(pden)
    n,nden=clear([mom[i] for i in range(7)])
    guard=a*b*(a-1)*(b-1)*(a-b)*pden*nden
    leading=pol(str(sp.Poly(expr,y).LC()).replace('**','^'))
    for axis,partial,projection in zip(('D','T'),partials,projected):
        factors=factor_a(projection)
        large=sorted((h.deg()[0],e) for h,e in factors if h.deg()[0]>2)
        expected=[(196,1),(196,2)] if axis=='D' else [(36,1),(162,1),(196,2)]
        assert large==expected
        assert sorted(h.deg()[0] for h,_ in factors if h.deg()[0]<=2)==[1,1,1,1,2,2]
        for H,e in factors:
            degree=H.deg()[0]
            if degree<=2:
                field=Fibre(H)
                nodes=field.strip(field.gcd([C,partial]),[guard])
                if nodes.degree()>0:
                    assert not (3*a*a-3*a-2).rem(H)
                    assert field.strip(nodes,[b+a-1]).degree()==0
                    print('[X] I-alpha critical',axis,str(H),'all guarded nodes have D+T=1')
                else:
                    print('[X] I-alpha critical',axis,str(H),'all nodes violate a guard')
                continue
            p=1009
            if degree==36:
                # Exactly one root at infinity is lost before reduction;
                # the true degree 17 over the number field is retained.
                d=474
                assert d in linear_places(H,p) and not leading.rem(H)
                f,g=[polynomial(at_a(z,d,p),p) for z in (C,partial)]
                assert f.degree()==17 and f.gcd(g).degree()==0
                print('[X] I-alpha degree-36 leading factor; no finite critical node')
                continue
            d,t={(196,2):(845,986),(196,1):(526,236),(162,1):(285,107)}[degree,e]
            assert d in linear_places(H,p)
            f,g=[polynomial(at_a(z,d,p),p) for z in (C,partial)]
            assert f.degree()==18
            node=f.gcd(g)
            assert node.degree()==1 and not node.eval(t)
            assert value(guard,d,t,p)
            scale_rows=[polynomial([value(v,d,t,p) for v in row],p) for row in (P,Q)]
            roots=scale_rows[0].gcd(scale_rows[1])
            assert roots.degree()==(2 if e==2 else 1) and roots.gcd(roots.diff()).degree()==0
            verdict=test_scale(p,d,t,n,P,Q,pars,node_value=d)
            assert verdict and verdict[0].startswith('trace nonzero') and verdict[-1]==roots.degree()
            print('[X] I-alpha critical',axis,'orbit',degree,'multiplicity',e,
                  'unique residue node, all scale roots excluded',p,d,t,verdict,flush=True)
    P,Q,(C,)=curves()
    R=grid_norm(P,Q)
    assert not R.rem(C) and (R/C).rem(C)
    assert all(not (a*b*(a-1)*(b-1)*(a-b)).rem(v) for v in (R/C).factors())
    print('[P,X] the moving scale resultant has multiplicity one off the guards; both partial derivatives are nonzero at all surviving I-alpha nodes, with at most one projective scale')

    # Complementary maximal minors in binary degree 11. Their kernel vector
    # starts with 1,c at every surviving affine common scale.
    rows=[[pol(0)]*i+row+[pol(0)]*(count-1-i)
          for row,count in [(P,6),(Q,5)] for i in range(count)]
    V,U=[(-1)**k*det([r[:k]+r[k+1:] for r in rows]) for k in (0,1)]
    common=V.gcd(U)
    assert all(not (a*b*(a-1)*(b-1)).rem(v) for v in common.factors())
    V,U=V/common,U/common
    assert U.deg()==V.deg()==(24,12)
    assert value(V,2,802,1009) and (value(U,2,802,1009)-320*value(V,2,802,1009))%1009==0
    print('[P,X] global affine scale on all surviving I-alpha fibres c=U/V, bidegrees (24,12), V nonzero; control scale 320')

    # Express the same scale rows in powers of the simple bridge node T,
    # with plane coordinates D,c instead of D,T.
    def in_T(row):
        terms={}
        for i,z in enumerate(row):
            for (d,t),coef in sp.Poly(str(z).replace('^','**'),x,y).terms():
                terms[t]=terms.get(t,pol(0))+pol(coef)*a**d*b**i
        return [terms.get(j,pol(0)) for j in range(max(terms)+1)]
    raw=grid_norm(in_T(P),in_T(Q))
    factors=raw.factors()
    (curve,)= [v for v in factors if v.deg()==(18,18)]
    assert all(v.deg()[0]*v.deg()[1]==0 for v in factors if (v-curve))
    assert not value(curve,2,320,1009)
    assert all(value(v,2,320,1009) for v in factors if (v-curve))
    print('[X] projection of the moving I-alpha curve to (D,c) lies on the irreducible bidegree-(18,18) factor')


if __name__=='__main__':
    run()
