"""Check every algebraic node and scale on three fibres of the finite B charts."""
from functools import reduce
from ia_finite import build, normalize
from exceptional_elim import (setup, pol, a, b, grid_norm, factor_a,
                              linear_places, sp, value, test_scale)


def run(st):
    if st == 'Ia':
        fixed=2
        moments,s,beta,P,Q,_,_=build()
        fr=[normalize(z) for z in [sp.Symbol('b'),s,beta]]
        fr += [normalize(moments[j]) for j in range(7)]
        fr=[(v.rem(a-fixed),d.rem(a-fixed)) for v,d in fr]
        def clear(fs):
            den=pol(1)
            for _,d in fs:den=den*d
            return [n*(den/d) for n,d in fs],den
        top,den=clear(fr[:3]);pars=top+[den]
        n,n_den=clear(fr[3:])
        guard=b*(b-1)*(b-fixed)*den*n_den
    else:
        fixed=3
        M,pars,n,P,Q,extra=setup(st)
        red=lambda v:pol(v).rem(a-fixed)
        all_cof=list(map(red,pars))
        assert reduce(lambda x,y:x.gcd(y),all_cof).deg()==(0,0)
        assert red(extra[1])
        pars,n=all_cof,list(map(red,n))
        t,s,beta,u=pars
        guard=b*t*u*(t-b*u)
        if st=='Ib':guard*= (b-fixed)*(t-fixed*u)
        # A zero content from the cleared scale or moment equations on this
        # slice is allowed only on a guard that is already excluded.
        for h in [extra[0],*extra[2:]]:
            assert all(not guard.rem(L) for L in red(h).factors())
    P,Q=([v.rem(a-fixed) for v in row] for row in [P,Q])
    move=lambda v:pol(str(v).replace('b','a'))
    R=move(grid_norm(P,Q))
    assert R
    factors=factor_a(R)
    for L,e in factors:
        if not move(guard).rem(L):continue
        found=None
        for p in sp.primerange(1009,6000):
            for t in linear_places(L,p):
                if not value(guard,0,t,p):continue
                res=test_scale(p,0,t,n,P,Q,pars,node_value=fixed if st=='Ia' else t)
                if res is not None:found=(int(p),t,res);break
            if found:break
        assert found,(st,L.deg())
        print('[X]',st,'source slice',fixed,'node degree, multiplicity',L.deg()[0],e,
              'place and scale verdict',found,flush=True)
    print('[X] full source slice excluded',st,fixed,flush=True)


if __name__=='__main__':
    import sys
    run(sys.argv[1])
