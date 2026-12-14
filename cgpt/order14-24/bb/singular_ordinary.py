"""Factorwise small projections of the ordinary II-beta rank-two shape locus."""
from ordinary_rank import *
from algebra import linear_places,at_a,value
from rational import polynomial

def projection():
    h,q,rc,n,ep=stage('IIb');guard=a*(a-1)*rc*ep[0]
    M=[matrix(j) for j in range(4)];ms=[]
    for cols in combinations(range(4),3):
        for rows in combinations(range(4),3):
            v=interpolate(lambda j:det([[M[j][i][l] for l in cols] for i in rows]),3)
            if v:ms.append(v)
    ms.sort(key=lambda v:(len(v),sum(max(z.deg()[i] for z in v) for i in (0,1))))
    out=[r for v in ms[1:] if (r:=grid_norm(ms[0],v))]
    Z=reduce(lambda u,v:u.gcd(v),out)
    assert strip(Z,guard).deg()==(0,0)
    sets=[strip(r/Z,guard).factors() for r in out]
    return guard,ms,sets

def bases():
    guard,ms,sets=projection();allk={}
    # The 6 by 4 / 20 by 16 split gives one complete necessary union.
    split=next(row for row in sets if sorted(v.deg() for v in row)==[(6,4),(20,16)])
    for curve in split:
        rr=pol(0)
        for row in [sets[0],sets[2],sets[3]]:
            if any(not(v-curve) for v in row):continue
            R=pol(1)
            for v in row:
                z=curve.op(b'r',v)
                if not z:break
                R*=z
            else:rr=rr.gcd(R)
        assert rr
        fs=[v for v,_ in factor_a(rr) if guard.rem(v)]
        print('[X] singular shape chart',curve.deg(),'potential k degrees',[z.deg()[0] for z in fs],flush=True)
        for z in fs:allk[str(z)]=z
    return list(allk.values()),ms,sets,guard

def run():
    from algebraic import Fibre
    from sympy import primerange
    fs, minors, sets, guard = bases()
    assert sorted(L.deg()[0] for L in fs) == [1,1,2,2,3,79,133]
    for L in fs:
        degree = L.deg()[0]
        if degree > 3:
            # A full-degree row product makes any common point integral.
            # The residual gcd is taken before imposing any inequation.
            for p in primerange(1009,1200):
                for k in linear_places(L,p):
                    product_rows = []
                    full = False
                    for row in sets:
                        vals = [polynomial(at_a(v,k,p),p) for v in row]
                        product = reduce(lambda x,y:x*y, vals)
                        if product.degree() == sum(v.deg()[1] for v in row):
                            full = True
                        product_rows.append(product)
                    if full and reduce(lambda u,v:u.gcd(v),product_rows).degree() == 0:
                        print('[X] ordinary rank-two base degree',degree,'excluded by full-degree shape row and unguarded gcd one at',p,k)
                        break
                else:continue
                break
            else:raise AssertionError('no integral place')
            continue
        F = Fibre(L)
        products = [reduce(lambda u,v:u*v,(F.get(z) for z in row),F.ring.one) for row in sets]
        common = reduce(lambda x,y:x.gcd(y),products)
        assert common
        allowed = F.strip(common,[guard])
        for S,m in allowed.factor_list()[1]:
            assert S.degree() == 1
            at = lambda t:F.get(t)%S
            assert not any(at(v) for v in stage('IIb')[1])
            node_rows = [sum((at(v)*F.b**i for i,v in enumerate(minor)),F.ring.zero) for minor in minors]
            nodes = reduce(lambda u,v:u.gcd(v),node_rows)
            assert nodes.degree()>0
            print('[X] rank-deficient opening at base',L,'shape',F.unpack(S.monic()),'rank-two node locus nonempty on dropping opening rank, node gcd',F.unpack(nodes.monic()))
        print('[X] all ordinary rank-two fibres over base',L,'excluded')
    print('[P,X] every admissible ordinary II-beta B opening has affine rank three in rows 3 through 6')
if __name__=='__main__':run()
