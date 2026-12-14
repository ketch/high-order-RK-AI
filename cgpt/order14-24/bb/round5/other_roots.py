"""Direct modular source and opposite tests on the two degree-54 projections."""
from eigenlines import *
from interpolation import read as samples,fit
from backward import setup,prim
from shape import stage

def run(state,wire,files):
    data=samples(files); x=data[0]
    assert len(x)>6600
    r=[fit(x,data[k],6000) for k in [1,53,54]]
    assert all(r)
    print('[M]',state,'inverse coordinate degrees',len(r[0][0])-1,len(r[0][1])-1,'matching fibres',len(x),flush=True)
    ff=factors(r[0][1]);ar.init(p)
    # Read the exact source table in a form whose coefficients can be evaluated
    # in the residue fields, without reparsing long multivariate expressions.
    rows=[]
    with open(wire) as src:
        for j in range(11):
            terms=[list(map(int,src.readline().split())) for _ in range(int(src.readline()))]
            co=[[] for _ in range(1+max(term[1] for term in terms))]
            for i,j,v,d in terms:
                co[j].extend([0]*max(0,i+1-len(co[j])))
                co[j][i]=v*pow(d,-1,p)%p
            rows.append(co)
    _,pars,n,P,Q,_=setup(state);I=inverse_pairing()
    opening=next(o for o in json.loads(Path(__file__).resolve().parents[1].joinpath('systems.json').read_text())['opening'] if o['state']==state and o['chart']=='ordinary')
    moments=stage(state,None)[3]
    for h,mult in sorted(ff,key=lambda el:len(el[0])):
        degree=len(h)-1
        if mult>1:
            print('[M]',state,'degree',degree,'multiplicity',mult,'reserved for jets/boundary',flush=True)
            continue
        ar.set_ring(read(h));var=ar.reduced(read([0,1]))
        def element(v):return ar.reduced(read(v or [0]))
        def at(row,d):
            v=ar.elt(0)
            for vj in row[::-1]:v=v*d+element(vj)
            return v
        if any(element(v[1]) for v in r[1:]):
            print('[M]',state,degree,'inverse top coefficient has no pole; reserved',flush=True);continue
        def residue(pair):
            den=read(pair[1]);fac=read(h)
            unit=ar.reduced(ar.E(ar.op(b'/',den.p,fac.p)))
            return element(pair[0])/unit
        D=residue(r[1])/residue(r[2])-element(rows[0][-2])/element(rows[0][-1])
        if at(rows[0],D):
            print('[M]',state,degree,'residue ratio is not a source node',flush=True);continue
        v=at(rows[2],D);u=ev(pars[-1],D)
        if not v or not u:
            print('[M]',state,degree,'zero scale or affine pivot denominator',flush=True);continue
        c=at(rows[1],D)/v;T=ev(pars[0],D)/u
        if not c or not D or not T or not (T-D):
            print('[M]',state,degree,'zero scale, zero node or coincident nodes',flush=True);continue
        assert all(not sum(ev(z,D)*c**i for i,z in enumerate(row)) for row in (P,Q))
        normalized=[ev(v,D) for v in n[1:]]
        zero=ar.elt(0);one=ar.elt(1)
        j=next(k for k in range(1,6) if ev(moments[k],zero))
        scale_factor=normalized[j]/ev(moments[j],zero)
        low0=ev(moments[0],zero);slope=ev(moments[0],one)-low0
        opening_b=(normalized[0]/scale_factor-low0)/slope
        assert all(not (normalized[j]-scale_factor*ev(v,opening_b)) for j,v in enumerate(moments))
        assert all(ev(pol(v),opening_b) for v in opening['nonzero'])
        assert any(ev(pol(v),opening_b) for v in opening['nonzero_vector'])
        if state=='Ib':assert D-var and T-var

        nn=[at(row,D)*c**j for j,row in enumerate(rows[5:])]
        f=[ar.elt(0)]+[sum(nn[j]*rat(I[i,j],p) for j in range(6)) for i in range(6)]
        z=1-c*T;y=1-c*D
        phi=plus(dop(f,z),scale(f,ev(pars[1],D)/u))
        assert f[1] and phi[1] and any(f[i]*phi[j]-f[j]*phi[i] for i,j in combinations(range(1,7),2))
        assert not any(plus(plus(dop(phi,y),phi),scale(f,-ev(pars[2],D)/u)))
        outcomes=list(assignments(f,phi,z,y,True))
        print('[M]',state,degree,'both lines: Ib and IIa cubics nonzero, IIb gcd one; opposite scalar rows',*[v['scalar'] for v in outcomes],flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3:])
