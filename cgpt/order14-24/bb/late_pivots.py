"""Prove finite fibres of the ordinary B bridge on the first pivot's boundary."""
from ordinary_rank import det, interpolate, matrix, reduce, stage, a, b, pol
from algebra import cof, grid_norm, value, at_a
from exceptional_elim import polynomial
from singular_b import scale_raw
from sympy import primerange
from itertools import combinations

def primitive(row):
    g=reduce(lambda f,h:f.gcd(h),row)
    return [v/g for v in row],g

def determinant_data():
    _,q,rc,n,ep=stage('IIb')
    guard=a*(a-1)*rc*ep[0]
    E, common=primitive(interpolate(lambda d:det(matrix(d)),3))
    U, content=primitive(interpolate(lambda d:cof(matrix(d)[1:])[-1],2))
    assert all(not guard.rem(v) for v in common.factors()+content.factors())
    H=grid_norm(E,U)
    curves=[L for L in H.factors() if guard.rem(L)]
    assert [L.deg() for L in curves]==[(18,14),(18,14)]
    return E,U,curves,n,guard

def residue(E,U,L,n,guard):
    """Find a simple place at which every possible node has no scale."""
    for p in primerange(1009,1250):
        for k in range(2,16):
            r=polynomial(at_a(L,k,p),p)
            for X, m in r.ground_roots().items():
                X=int(X)%p
                if m!=1 or not value(guard,k,X,p):continue
                spec=lambda f:polynomial([value(v,k,X,p) for v in f],p)
                e,u=spec(E),spec(U)
                if e.degree()!=3:continue
                g=e.gcd(u)
                if g.degree()!=1:continue
                d=-int(g.monic().nth(0))%p
                if d in (0,X):continue
                for rows in combinations(matrix(d),3):
                    v=[value(v,k,X,p) for v in cof(rows)]
                    t,s,be,h=v
                    if not h:continue
                    t,s,be=[z*pow(h,-1,p)%p for z in v[:3]]
                    if t in (0,d,X):continue
                    ns=[0]+[value(z,k,X,p) for z in n]
                    ns[0]=(2*(3*(d+t)-d*s)*ns[1]+(be-3*(4-s))*ns[2])*pow(2*d*t,-1,p)%p
                    P,Q,_=scale_raw(d,t,s,be,ns,p)
                    if P.degree()!=6 or Q.degree()!=7 or P.gcd(Q).degree()!=0:continue
                    assert all(any(part.nth(0) for part, _ in F.factor_list()[1]) for F in (P,Q))
                    print('[X] shape curve',L.deg(),'full cubic, linear common node and disjoint scales at',p,k,X,d,flush=True)
                    print('[M] deleting either scale equation leaves a nonzero geometric scale',flush=True)
                    return True
    return False
def inadmissible_curve(E,U,L):
    # Pseudoremainder of E by the quadratic U, in the node indeterminate.
    def reduce_L(f):return f.rem(L)
    u0,u1,u2=map(reduce_L,U);assert u2
    e=list(map(reduce_L,E)); assert e[-1]
    for j in (3,2):
        t=e[j]
        e=[reduce_L(x*u2-(t*U[i-j+2] if 0<=i-j+2<3 else 0))
           for i,x in enumerate(e[:j])]
    q,r=map(reduce_L,e);assert r
    root=-q
    def at_root(row):
        d=len(row)-1
        return reduce_L(sum(row[j]*root**j*r**(d-j) for j in range(d+1)))
    assert not at_root(E) and not at_root(U)
    for i in range(4):
        pivot=interpolate(lambda d:cof([row for j,row in enumerate(matrix(d)) if i!=j])[-1],2)
        assert not at_root(pivot)
    print('[X] one later-pivot curve: generic linear common node, all four affine pivots vanish over its exact function field',flush=True)
if __name__=='__main__':
    E,U,curves,n,guard=determinant_data()
    inadmissible_curve(E,U,curves[0])
    assert residue(E,U,curves[1],n,guard)
    print('[P,X] both later-pivot shape curves have at most finitely many admissible physical candidates',flush=True)
