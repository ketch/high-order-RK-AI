"""The eight simple branches at the double quartic direction of the opening (1,1)."""
from cluster_orders import coefficients
from tangent_rank import *
from math import comb

def trim(values):
    values=list(values)
    while values and not values[-1]:values.pop()
    return values

def scale_gcd(F,G,left,right):
    left,right=trim(left),trim(right)
    while right:
        inv,_,unit=right[-1].gcdex(G)
        assert unit==F.ring.one
        while len(left)>=len(right):
            n=len(left)-len(right);ratio=(left[-1]*inv)%G
            for j,v in enumerate(right):left[n+j]=(left[n+j]-v*ratio)%G
            left=trim(left)
        left,right=right,left
    return left

def root_of_linear(F,G,left):
    assert len(left)==2
    inv,_,unit=left[-1].gcdex(G);assert unit==F.ring.one
    return (-left[0]*inv)%G

def run():
    C,fs=initial()
    move=lambda v:subst(v,1+a,1+a*b)
    swap=lambda v:subst(v,b,a)
    _,strict=valuation(move(C),a)
    C=swap(strict);fs=[swap(move(v)) for v in fs]
    L=pol('4*a^4-8*a^3-3*a^2+7*a+1')
    (factor,mult),=[(h,e) for h,e in factor_a(swap(strict.rem(a))) if not h.rem(L)]
    assert mult==2 and factor.deg()[0]==4
    F=Fibre(L);root=pol(0)
    order,cone=initial_form(C,L,root)
    assert order==2
    # k=alpha+u instead of L=u differs by a unit in the initial parameter.
    c0,c1=[F.get(w) for w in coefficients(C,root,L,1,1,order,2)]
    (G,m),=c0.factor_list()[1]
    assert G.degree()==2 and m==1
    inv,_,unit=c0.diff(F.b).gcdex(G);assert unit==F.ring.one
    yp=(-c1*inv)%G
    ws=[initial_form(v,L,root)[0] for v in fs]
    assert len(set(ws))==1
    values=[];tangents=[]
    for v in fs:
        f0,f1=[F.get(w) for w in coefficients(v,root,L,1,1,ws[0],2)]
        val=f0%G
        assert val
        values.append(F.unpack(val))
        tangents.append(F.unpack((f1+f0.diff(F.b)*yp)%G))
    def scale(j):
        v=[r+j*t for r,t in zip(values,tangents)]
        return [(F.get(x)*F.field.convert(k))%G for x,k in zip(cof(qcols(v)),[1,-27,225,-825,1485,-1287,429])]
    def transform(co,v):
        return [sum((co[i]*F.field.convert(comb(6-i,j-i)*v**(j-i)) for i in range(j+1)),F.ring.zero)%G for j in range(7)]
    co=scale(0)
    v=next(v for v in range(8) if transform(co,v)[-1])
    co=transform(co,v)
    common=scale_gcd(F,G,co,[j*t for j,t in enumerate(co) if j])
    print('[X] binary scale gcd degree after unit-leading chart',v,len(common)-1,flush=True)
    if len(common)>=3:
        print('[X] extra discriminant degree at quartic direction',16)
        return
    z=root_of_linear(F,G,common)
    def evaluate(row):
        value=F.ring.zero
        for v in reversed(row):value=(value*z+v)%G
        return value
    assert not evaluate(co)
    # Interpolation at 0,...,6 differentiates the degree-six cofactor exactly.
    deriv=F.ring.zero
    for j in range(1,7):
        deriv+=evaluate(transform(scale(j),v))*F.field.convert(Fraction((-1)**(j+1)*comb(6,j),j))
    print('[X] quartic tangent degree 4 with two simple relative branches, quintic outer coefficients and transformed sextic leading coefficient units; scale gcd degree 1; first derivative at its root zero',not deriv%G,flush=True)
    assert not deriv%G
    print('[X] extra discriminant degree at quartic direction',16)
if __name__=='__main__':run()
