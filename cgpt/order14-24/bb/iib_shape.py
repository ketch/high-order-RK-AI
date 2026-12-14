"""A cubic-node projection for the ordinary and six exceptional II-beta charts."""
from backward import *
from singular_b import scale_raw
from scales import ar,sp
from exceptional import charts
from algebra import value,linear_places
from orbits import places

def condition(nrow):
    # a denotes D in this one-variable evaluation.
    n=[pol(0)]+list(map(pol,nrow))
    M=matrix(n,a);t,s,be,u=cof(M)
    E=6*a*t*n[1]+3*(a*s-4*(a*u+t))*n[2]+(4*(5*u-s)-be)*n[3]
    den=2*a*t
    n0=2*(3*(a*u+t)-a*s)*n[1]+(be-3*(4*u-s))*n[2]
    nn=[n0]+[den*y for y in n[1:]]
    # Use the original scale polynomials; any content removal in scales()
    # is checked against the cubic on each witness.
    P,Q,content=scales(a,t,s,be,u,nn)
    return t,s,be,u,E,P,Q,content

def witness(st,n,p,A,B):
    from rational import polynomial,at_a
    from singular_b import polynomial as univariate
    nn=[value(y,A,B,p) for y in n];t,s,be,u,E,P,Q,cont=condition(nn)
    def mod(v):
        # polynomial in a; small exact integer interpolation is unnecessary
        from algebra import pol
        return polynomial(at_a(pol(str(v).replace('a','b')),0,p),p)
    e=mod(E)
    if e.degree()!=3 or not e.nth(0):return False
    if any(e.gcd(mod(v)).degree()>0 for v in [t,u,*cont,P[-1],Q[-1]]):return False
    # A common scale forces the fixed-degree c-resultant at this D to vanish.
    R=grid_norm(P,Q)
    if e.gcd(mod(R)).degree():return False
    print('[X]',st,'good chart witness',p,A,B,'full cubic, unit leading scale terms; projected gcd one')
    return True

def run():
    tests=[('ordinary',None,None)]+[(str(L)+'/'+str(e[1]),L,e) for L,e in charts()]
    for name,L,exc in tests:
        h,q,rc,n,_=stage('IIb',exc)
        for p0 in sp.primerange(1009,1050):
            p=int(p0)
            av=linear_places(L,p) if L else range(2,7)
            for A in av:
                for B in range(2,9):
                    if not value(rc,A,B,p) or not any(value(v,A,B,p) for v in q):continue
                    if witness(name,n,p,A,B):break
                else:continue
                break
            else:continue
            break
        else:raise AssertionError(name)
if __name__=='__main__':run()
