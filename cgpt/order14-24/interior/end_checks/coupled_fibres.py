"""Tests of the coupled projection, including its omitted pivot fibres."""
from coupled_projection import *
from flag_limits import flag_limits
from fixed import projection
from euler import factors
from plane_fibres import lift_b
from good_fibre import scale_fibre
from vertical_end import vertical
from algebra import grid_norm
def check(st,pars,R,outer):
    f,cs,A,B,pa,v,z,den,tests=pars
    C,=[u for u in cs if u.deg()[1]>0]
    M,raw=prim(cof(qcols(f)))
    FF,H,hc=coupled(f)
    guard=a*(a-1)
    fixed=[g for g in cs if not g.deg()[1]]
    fixed+=factors(A.op(b'r',B),guard)+factors(projection(prim(tests)[0]),guard)
    if st!='IIb':fixed+=flag_limits(st)
    verticals={str(v):v for v in fixed}
    # Cramer pivot and the content of H must be restored even though their
    # factors were divided out of the large resultant.
    critical=FF[-1]*hc
    face=C.op(b'r',critical)
    assert face
    extra=face.factors()
    combined={str(z):z for z,e in outer}
    for z in extra:combined[str(z)]=z
    for L in sorted(combined.values(),key=lambda z:-z.deg()[0]):
        if not guard.rem(L) or str(L) in verticals:continue
        n=L.deg()[0]
        if n<=4:verticals[str(L)]=L;continue
        is_new=any(not (f-L) for f in extra)
        S=R*critical if is_new else R
        print('[X] coupled first-coordinate degree',n,'includes pivot',is_new,flush=True)
        if n>50 and not is_new:
            res=lift_b(C,S,L,f,M,3)
            assert res is not None
            print('[X] all coupled residues',res,flush=True)
        else:scale_fibre(st,3,L,C,S,f)
    for L in verticals.values():
        if st=='Ib' and not (a*(a-1)*(2*a-1)).rem(L):continue
        vertical(st,'F4' if st=='IIb' else 'F2',L,(3,))
def run(st):
    from scale_projection import project
    from norm_interpolation import apply
    pars=data(st)
    f,cs,*_=pars
    C,=[v for v in cs if v.deg()[1]>0]
    R=project(st,pars)
    outer=apply(st,C,R,f,pars)
    check(st,pars,R,outer)

if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    run(sys.argv[1])
