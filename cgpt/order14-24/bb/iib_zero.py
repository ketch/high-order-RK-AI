"""II-beta zero-node projections, reducing whole fibres at simple places."""
from scales import *
from algebra import at_a,linear_places
from rational import polynomial
from functools import reduce

def high(w,L,eq,exc):
    # Cancel only the exact common boundary content, already accounted for.
    f,ct=prim(eq)
    q=[v.rem(L) for v in f if v.rem(L)]
    for prime in sp.primerange(1009,3000):
        p=int(prime)
        for k in linear_places(L,p):
            yy=[polynomial(at_a(v,k,p),p) for v in q]
            if not any(v.degree()==u.deg()[1] for v,u in zip(yy,q)):continue
            gg=reduce(lambda a,b:a.gcd(b),yy)
            if gg.degree()==0:
                return ('empty fibre',p,k)
            if gg.degree()!=1:continue
            x=-int(gg.monic().nth(0))%p
            out=test('IIb',w,None,None,exc,[(p,k,x)])
            if out:return out
    return None

def run(w):
    large=[]
    for L,eq,guard,exc in candidates('IIb',w):
        if L.deg()[0]<10:continue
        ans=high(w,L,eq,exc)
        print('[X]' if ans else '[open]',w,'whole base degree',L.deg()[0],ans,flush=True)
        assert ans
        large.append(L.deg()[0])
    assert large==([21] if w=='D' else [52])
    assert not list(orbits('IIb',w,lambda v:v.deg()[0]<10))
    print('[X] II-beta',w,'all lower-degree and exceptional fibres removed by opening rank, pure-direction and guard tests')
if __name__=='__main__':run(sys.argv[1])
