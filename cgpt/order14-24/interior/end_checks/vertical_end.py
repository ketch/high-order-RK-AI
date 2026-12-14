"""Retest the original chart above a fixed opening parameter."""
from orbits import *
from rational import certify_factor,check_place,K
from discriminant import disc
from good_fibre import scale_fibre
from algebra import prim
from pathlib import Path
def fixed_pencil(st,L,h,q,base,branches):
    F=Fibre(L)
    assert base.degree()==1
    root=b-F.unpack(base.monic())
    h=[subst_b(v,root,L) for v in h]
    q=[subst_b(v,root,L) for v in q]
    f=combine(h,q,1,b)
    D=tail_test(f,q).rem(L)
    if D:
        yield F,D,f
        return
    assert st=='IIa'
    assert L.deg()[0]==3
    normal=cof(qcols(f))
    if branches==(3,):
        from coupled_projection import coupled
        from algebra import grid_norm
        FF,H,content=coupled(f)
        rotate=lambda z:switch(z.rem(L))
        U=[rotate(z) for z in FF];V=[rotate(z) for z in H]
        R=grid_norm(U,V)
        assert R and rotate(FF[-1]) and rotate(content)
        D=switch(R*rotate(FF[-1])*rotate(content)).rem(L)
    else:D=disc([(v*k).rem(L) for v,k in zip(normal,K)]).rem(L)
    # Retain all roots of the true sextic discriminant, including points where
    # its leading or constant coefficient disappears.
    assert D
    yield F,D,f

def switch(v):
    return pol(str(v).translate(str.maketrans({'a':'b','b':'a'})))

def orbit(F,fac,f,branches):
    from rational import check_place
    ff=[F.unpack(F.get(v)%fac) for v in f]
    if not ff[0] or not ff[-1]:return
    normal=cof(qcols(ff))
    co=[F.get(v)%fac for v in normal]
    ix=[j for j,v in enumerate(co) if v]
    if not ix:return
    for p,x,y in places(F,fac,1009,6000):
        v=[value(t,x,y,p) for t in ff]
        k=[value(t,x,y,p)*u%p for t,u in zip(normal,K)]
        if not(v[0] and v[-1] and k[ix[0]] and k[ix[-1]]):continue
        results=[check_place(br,p,v,k[ix[0]:ix[-1]+1],[]) for br in branches]
        if all(z is not None for z in results):
            print('[X] vertical shape degree',fac.degree(),'place',p,x,y,'outcomes',results,flush=True)
            return
    raise ValueError(('unexcluded orbit',fac.degree()))

def vertical(st,flag,L,branches=(2,)):
    print('[X] original opening slice',st,flag,L,flush=True)
    if st=='IIa' and not (6*a*a-15*a+10).rem(L):return
    F=Fibre(L)
    for typ,_,g,h,q in decompose(st,flag,L,None):
        if typ=='pencil' and flag=='F4':continue
        assert typ in ('regular','pencil'),typ
        if typ=='regular':
            for z,e in F.get(g).factor_list()[1]:orbit(F,z,h,branches)
            continue
        for base,e in F.get(g).factor_list()[1]:
            for F,D,f in fixed_pencil(st,L,h,q,base,branches):
                # Use the scale condition of the requested branch in each fixed pencil.
                assert len(branches)==1
                ff=[switch(v) for v in f]
                C=switch(L);D=switch(D)
                norm=C.op(b'r',D)
                assert norm
                for factor in norm.factors():
                    print('[X] pencil norm factor degree',factor.deg()[0],flush=True)
                    if factor.deg()[0]>50:
                        from plane_fibres import lift_b
                        M,_=prim(cof(qcols(ff)))
                        out=lift_b(C,D,factor,ff,M,branches[0])
                        assert out is not None
                        print('[X] isolated-pencil residues',out,flush=True)
                    else:scale_fibre(st,branches[0],factor,C,D,ff)

if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    tests=['18*a^3-39*a^2+25*a-3','2*a-3','3*a-5','2*a-1','a-2','3*a^2-3*a-1','6*a^2-9*a+1','6*a^2-15*a+10']
    st=sys.argv[1]
    if st=='IIb':tests+=['2*a+1','6*a-5']
    for t in tests:vertical(st,'F2' if st=='IIa' else 'F4',pol(t))
