"""Locate the only possible bad reductions of unexcluded A1 triples."""
from flags import initial,pol
from algebra import factor_a,at_a
from algebra_mod import init,read,E,op,layer,deg
from discriminant_weights import weight
from jet_total import rows
from pathlib import Path
from fractions import Fraction
from itertools import combinations
import json,sys

def run(path,projection,p):
    C,vs=initial()
    shape_file=Path(__file__).with_name('boundary-bases.json')
    Ls=list(map(pol,json.loads(shape_file.read_text())['factors']))
    K=max(v.deg()[0] for v in vs);X=max(v.deg()[1] for v in vs)
    assert (K,X)==(14,8)
    # Coefficient of the highest x power in the fixed-degree curve.
    curve_top=pol(0)
    for term in str(C).replace(' - ',' + -').split(' + '):
        factors=term.split('*')
        if 'b^29' in factors:
            curve_top+=pol('*'.join(y for y in factors if y!='b^29') or '1')
    assert curve_top
    full=frozenset(range(5))
    get=lambda i,z:sum((vs[v]*z**j for j,v in enumerate(sorted(i))),pol(0))
    def norm(f):
        r=C.op(b'r',f)*curve_top**(X-f.deg()[1])
        return r
    fixed={}
    for n in range(1,6):
        for seq in combinations(sorted(full),n):
            S=frozenset(seq)
            if not (S&{0,4}):continue
            first=norm(get(S,2));second=norm(get(S,3)) if n>1 else first
            # Common vanishing at infinity is the homogenized degree minus the
            # larger of the two sample degrees, at the universal bidegree.
            D=C.deg()[0]*X+C.deg()[1]*K
            R=first.gcd(second)
            vals={str(h):e for h,e in factor_a(R)}
            fixed[S]=[vals.get(str(L),0) for L in Ls]+[D-max(first.deg()[0],second.deg()[0])]
    content=fixed[full]; H1,H5=fixed[frozenset([0])],fixed[frozenset([4])]
    gains=rows(path)
    init(p);H=read(Path(projection).read_text().splitlines()[0])
    exps=[1,10,240,260,288,370,424,1360,1680,2655,3360,3700,5686,7468]
    fibres={e:E(layer(H.p,e)) for e in exps}
    raw=[0]*(len(Ls)+1)
    degree=lambda L:L.deg()[0]
    for i,L in enumerate(Ls):
        r=read(' '.join(map(str,at_a(pol(str(L).replace('a','b')),0,p))))
        assert deg(r.p)==degree(L)
        possible=[e for e,g in fibres.items() if not E(op(b'%',g.p,r.p))]
        assert len(possible)==1 and possible[0]!=1
        raw[i]=possible[0]
    raw[-1]=46820-deg(H.p)
    assert raw[-1]>=0
    field_indices={str(v):i for i,v in enumerate([L for L in Ls if degree(L)>1])}
    total=0
    for i,L in enumerate(Ls+[None]):
        degree_k=degree(L) if L else 1
        if L is None:label='inf';key=('rational',label)
        elif degree_k==1:
            import sympy as sp
            aa=sp.Symbol('a');q=sp.Poly(str(L).replace('^','**'),aa)
            label=str(-q.nth(0)/q.nth(1));key=('rational',label)
        else:
            label='factor '+str(i)+' degree '+str(degree_k)
            key=('algebraic',str(field_indices[str(L)]))
        masses={};charge=0
        for S in sorted(fixed,key=len,reverse=True):
            val=fixed[S][i]-content[i]-sum(v for T,v in masses.items() if T>S)
            assert val>=0
            masses[S]=val
            charge+=val*weight([int(j in S) for j in range(5)])
        minimum=10*H1[i]+5*H5[i]+45*content[i]+charge
        if label=='0':minimum-=20*29
        available=degree_k*(raw[i]-minimum)-gains.get(key,0)
        assert available>=0,(label,raw[i],minimum,gains.get(key,0))
        total+=available
        print('[P,X,M] possible degree of additional roots reducing above',label,
              'at',p,'at most',available,flush=True)
    assert total==1261-sum(gains.values()),(total,gains)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]))
