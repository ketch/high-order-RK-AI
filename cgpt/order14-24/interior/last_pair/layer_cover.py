"""The fixed base factors, the rank orbit and the simple layer partition the projection."""
from rank_locus import run as rank_orbit
from algebra import pol,at_a
import algebra_mod as ar
from rational import polynomial
from pathlib import Path
import json,sys
def run(projection,p):
    ff,*_=rank_orbit()
    rank,=[h for h,e in ff if h.deg()[0]==48 and e==1]
    shapes=list(map(pol,json.loads(Path(__file__).with_name('boundary-bases.json').read_text())['factors']))
    ar.init(p);H=ar.read(Path(projection).read_text().splitlines()[0])
    exps=[10,240,260,288,370,424,1360,1680,2655,3360,3700,5686,7468]
    layers={e:ar.E(ar.layer(H.p,e)) for e in exps}
    product=polynomial([1],p)
    degrees={e:0 for e in exps}
    for j,L in enumerate([rank,*shapes]):
        coeff=at_a(pol(str(L).replace('a','b')),0,p)
        F=polynomial(coeff,p)
        assert F.degree()==L.deg()[0] and product.gcd(F).degree()==0 and F.gcd(F.diff()).degree()==0
        product*=F
        r=ar.read(' '.join(map(str,coeff)))
        exp,=[e for e,layer in layers.items() if not ar.E(ar.op(b'%',layer.p,r.p))]
        if not j:assert exp==10
        degrees[exp]+=F.degree()
    assert all(d==ar.deg(layers[e].p) for e,d in degrees.items())
    simple=ar.E(ar.layer(H.p,1))
    assert ar.deg(simple.p)==1728
    assert ar.deg(H.p)==1728+sum(d*e for e,d in degrees.items())
    print('[X,M] all 16 fixed base polynomials and the degree-48 rank factor are squarefree, disjoint and full degree at',p,
          '; they exhaust all multiple layers exactly')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
