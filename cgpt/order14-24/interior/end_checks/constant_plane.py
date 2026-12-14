"""A whole shape pencil with fixed rank-six normal, using its physical partner."""
from rational import a,b,K,Fraction,pol,S,polynomial,linear_places,value,at_a
from algebra import jj,tt
from math import factorial

def test(p,n,h,q):
    # a is the physical scale, b is the physical central node.
    from itertools import combinations
    cscale=[K[j]*n[j]%p for j in range(7)]
    if not cscale[0] or not cscale[-1]:return False
    phi=polynomial(cscale,p)
    gram=S.Matrix(6,6,lambda i,j:S.Rational(factorial(i+1)*factorial(j+1),factorial(i+j+3)))
    I=gram.inv()
    assert all(z.q==1 for z in I)
    u=[sum((int(I[i,j])*n[j]%p*a**j for j in range(6)),pol(0)) for i in range(6)]
    # get residues of an a-polynomial, using a variable swap for the coefficient array
    def univ(v):
        return polynomial(at_a(pol(str(v).replace('a','b')),0,p),p)
    if phi.gcd(univ(u[-1])).degree()>0:return False
    g=[pol(0)]*5;g[4]=u[5]
    for i in range(4,0,-1):g[i-1]=u[i]+(1-b)*g[i]
    div=u[0]+(1-b)*g[0]
    def pairing(v):
        return sum((s*z*Fraction(factorial(i)*factorial(j),factorial(i+j+1))
                    for i,s in enumerate(v,1) for j,z in enumerate(g,1)),pol(0))
    def eqs(r):
        v=[y*a**(4-i) for i,y in enumerate(r)]
        def lin(x):return [z-b*t for z,t in zip(tt(x),x+[pol(0)])]
        return [pairing(x) for x in (lin(v),lin(tt(v)),lin(jj(v)),lin(tt(tt(v))),
                                      lin(tt(jj(v))),jj(jj(v)),tt(jj(jj(v))),jj(jj(jj(v))))]
    H,Q=eqs(h),eqs(q)
    common=phi
    for i,j in combinations(range(8),2):
        d=H[i]*Q[j]-H[j]*Q[i]
        if not d:continue
        common=common.gcd(univ(div.op(b'r',d)))
        if common.degree()==0:
            print('[X] fixed normal; two-column join minors through pair',i,j,'give unit scale gcd at',p,flush=True)
            return True
    return False

def verify(F,h,q,M):
    polys=[F.get(z.rem(F.L)) for z in M]
    G=F.gcd([F.unpack(z) for z in polys])
    normal=[F.unpack(z.exquo(G)) for z in polys]
    assert all(z.deg()[1]<=0 for z in normal)
    for pp in S.primerange(1009,2000):
        p=int(pp)
        for k in linear_places(F.L,p):
            vals=lambda v:[value(z,k,0,p) for z in v]
            if test(p,vals(normal),vals(h),vals(q)):
                print('[X] fixed-normal pencil over base degree',F.L.deg()[0],'simple place',p,k,flush=True)
                return
    raise ValueError('no unit fixed-normal place')
