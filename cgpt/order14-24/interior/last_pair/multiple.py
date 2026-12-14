"""Geometric affine test on every multiple layer of the A1 projection."""
from regular_fibre import *
from fractions import Fraction
import re
from functools import reduce

def by_x(s,p):
    terms={}
    for piece in s.replace(' - ',' + -').split(' + '):
        ci=Fraction(1);i=j=0
        if piece.startswith('-'):ci=-ci;piece=piece[1:]
        for f in piece.split('*'):
            if f.startswith('a'):i=int(f[2:]) if '^' in f else 1
            elif f.startswith('b'):j=int(f[2:]) if '^' in f else 1
            else:ci*=Fraction(f)
        term=ci.numerator*pow(ci.denominator,-1,p)%p
        terms.setdefault(j,{})[i]=term
    def poly(t):
        return read(' '.join(str(t.get(i,0)) for i in range(max(t,default=0)+1)))
    return [poly(terms.get(j,{})) for j in range(max(terms)+1)]

def monic(v):
    v=trim(v)
    return scale(v,elt(v[-1]).inv()) if v else []

def exact_div(a,b):
    b=monic(b);a=trim(a);q=[0]*max(0,len(a)-len(b)+1)
    while len(a)>=len(b):
        d=len(a)-len(b);v=a[-1];q[d]=v
        a=add(a,[0]*d+scale(b,-v))
    assert not a
    return monic(q)

def run(p,projection,normal,disc):
    init(p)
    h=read(Path(projection).read_text().splitlines()[0])
    L=Path(normal).read_text().splitlines()
    C=by_x(L[0],p);co=[by_x(z,p) for z in L[1:]]
    base=Path(__file__).resolve().parents[1]
    guards=[by_x(z,p) for z in json.loads((base/'end_checks/remaining.json').read_text())['regular']['nonzero']]
    D=[read(s) for s in Path(disc).read_text().splitlines()]
    def test():
        proj=lambda u:trim([reduced(z) for z in u])
        curve=proj(C)
        # At an entire vertical C fibre try the actual discriminant or guard.
        for G in guards:
            if not proj(G):return (0,'opening guard identically zero')
        assert curve
        g=gcd(curve,proj(D))
        if len(g)<=1:return (0,'no finite common shape')
        g=exact_div(g,gcd(g,[j*v for j,v in enumerate(g) if j]))
        for z in guards:
            g=exact_div(g,gcd(g,proj(z)))
            if len(g)==1:return (0,'opening/outer coefficient')
        multip=reduce(gcd,[proj(v) for v in co],g)
        g=exact_div(g,multip)
        if len(g)==1:return (0,'rank loss')
        raise AssertionError('an admissible rank-six shape survived')
    covered=deg(layer(h.p,1))
    for multiplicity in [10,240,260,288,370,424,1360,1680,2655,3360,3700,5686,7468]:
        m=E(layer(h.p,multiplicity));assert deg(m.p)>0
        covered+=multiplicity*deg(m.p)
        f=all_fibres(m,test)
        print('[M] regular multiple layer',multiplicity,'base-degree and finite surviving shape counts',f,flush=True)
    assert covered==deg(h.p)
    print('[M] all geometric points of the ordinary A1 regular/regular chart excluded over the algebraic closure at',p)
if __name__=='__main__':run(int(sys.argv[1]),*sys.argv[2:])
