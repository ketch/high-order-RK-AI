"""Prove irreducibility of the remaining H factor and identify a simple place."""
from pathlib import Path
import collect
from critical import records, polynomial_a, setup, factor_a, a, sp, sys
import interpolation as ip


def special(state):
    _,_,_,P,Q,_=setup(state)
    fs=factor_a(P[0].op(b'r',Q[0]))
    def find(d):
        L,=[v for v,e in fs if v.deg()[0]==d and e==1]
        return L
    if state=='Ib':return [(a-1,2),(find(30),2),(find(12),1)]
    return [(a-1,4),(6*a*a-15*a+10,3),(find(9),2),(find(12),1)]

def residue(state,quotient,p):
    assert sp.isprime(p) and 6000<p<10**9
    ip.prime=p
    h=[v%p for v in quotient]
    assert h[-1]
    fac=ip.factors(h,p)
    assert all(e==1 for g,e in fac)
    degrees=sorted(len(g)-1 for g,e in fac)
    choices={0}
    for d in degrees:choices|={c+d for c in choices}
    roots=[(-g[0])%p for g,e in fac if len(g)==2]
    if p==1000033:
        assert (717269 if state=='Ib' else 180004) in roots
    return choices,degrees,roots

if __name__=='__main__':
    st=sys.argv[1];w=Path(sys.argv[2]);small=special(st)
    big=2335 if st=='Ib' else 2301
    factors=list(records(Path(__file__).with_name(st+'.small')))
    assert len(small)==len(factors)
    for (e,h),(L,mu) in zip(factors,small):assert mu==e and not L-polynomial_a(h)
    path=Path(__file__).with_name(st+'.header.gz')
    quotient=collect.check_identity(st,path,True)
    possible=set(range(big+1));found=False
    for p in map(int,sys.argv[3:]):
        choices,degrees,roots=residue(st,quotient,p)
        possible&=choices
        print(st,p,'degrees',degrees,'roots',roots,'remaining',len(possible)-2,sorted(possible)[:4],flush=True)
        if p==1000033:found=True
    assert possible=={0,big} and found
