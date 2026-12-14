"""Eliminate on entire 54-sheet reductions of the two source curves."""
from modular import special
from critical import places,setup,sp,sys,at_a,b
from algebra import fibre_gcd
from critical import grid_norm,polynomial,value
from eigenlines import ar,read,rat,plus,scale,dop,assignments,quantities,inverse_pairing,coefficients
from interpolation import factors

def synth(row,k,p):return polynomial(at_a(row,k,p),p)
def coefficients_mod(row,p):return [int(z)%p for z in reversed(row.all_coeffs())]
def fit_scale(P,Q,k,D,p):
    return [polynomial([value(z,k,D,p) for z in f],p) for f in [P,Q]]

def fibre(state,setup_data,p,k,omit=None):
    _,pars,n,P,Q,C=setup_data
    ar.init(p)
    g=synth(C,k,p);assert g.degree()==54
    if omit is not None:
        d=synth(omit,k,p);assert d.degree()==1
        D=-int(d.monic().nth(0))%p
        scale0,scale1=fit_scale(P,Q,k,D,p)
        assert scale0.degree()==6
        common=scale0.gcd(scale1)
        assert common.degree()>=1 and common==common.monic() and common.as_expr()==common.gens[0]**common.degree()
        count=0
        while not g.rem(d):g=g.exquo(d);count+=1
        assert count==common.degree()
        print('  D',D,'multiplicity',count,'common scale polynomial',common.as_expr(),flush=True)
    assert g.gcd(g.diff()).degree()==0
    ar.set_ring(read(coefficients_mod(g.monic(),p)))
    def ev(z):return ar.reduced(read(at_a(z,k,p)))
    D=ev(b)
    t,s,be,u=[ev(z) for z in pars]
    c0=[ev(z) for z in P];c1=[ev(z) for z in Q]
    c0[-1].inv()
    div=ar.gcd(c0,c1)
    assert len(div)==2
    c=-div[0];c.inv();D.inv();t.inv();u.inv()
    I=inverse_pairing()
    f=[ar.elt(0)]+[sum(ev(n[j+1])*c**(j+1)*rat(I[i,j],p) for j in range(6)) for i in range(6)]
    z=1-c*t/u;y=1-c*D
    phi=plus(dop(f,z),scale(f,s/u))
    assert not any(plus(plus(dop(phi,y),phi),scale(f,-be/u)))
    mem,tr=quantities(f,z,0);assert not any(mem)
    gcd=ar.E(ar.op(b'g',tr.p,ar.current.p));d=ar.deg(gcd.p)
    print('  p,a',p,k,'regular D degree',g.degree(),'common scale linear, trace zeros',d,flush=True)
    if omit is not None:assert d==0;return
    assert d==1
    D=-coefficients(gcd)[0]%p;ar.set_ring(gcd)
    reduce=ar.reduced
    f,phi=[list(map(reduce,row)) for row in (f,phi)]
    z,y=map(reduce,(z,y))
    ops=list(assignments(f,phi,z,y,True));assert len(ops)==2
    print('  D,c',D,coefficients(reduce(c))[0], 'both assignments fail Ib, IIa and IIb, scalar passes',*[v['scalar'] for v in ops],flush=True)

def run(st):
    M,pars,n,P,Q,_=setup(st);C,=[v for v in grid_norm(P,Q).factors() if v.deg()==(90,54)]
    data=(M,pars,n,P,Q,C)
    p,k=(1000033,717269 if st=='Ib' else 180004)
    print(st,'main',flush=True)
    fibre(st,data,p,k)
    for L,mu in special(st):
        d=L.deg()[0]
        if d<3:continue
        print(st,'zero scale base degree',d,'power',mu,flush=True)
        G=fibre_gcd(L,P[0],Q[0])
        assert G.deg()[1]==1 and fibre_gcd(L,G,C).deg()[1]==1
        if d==12:
            assert all(fibre_gcd(L,G,v).deg()[1]==1 for v in [P[1],Q[1]])
            assert fibre_gcd(L,G**2,C).deg()[1]==2
        h=[0]*(d+1)
        for (j,),v in sp.Poly(str(L).replace('^','**'),sp.Symbol('a')).terms():h[j]=int(v)
        for p,k in places(h):
            if p<2000:continue
            if synth(C,k,p).degree()!=54:continue
            try:fibre(st,data,p,k,G)
            except (AssertionError,ar.Split,ZeroDivisionError):continue
            break
        else:raise AssertionError('no place')
if __name__=='__main__':run(sys.argv[1])
