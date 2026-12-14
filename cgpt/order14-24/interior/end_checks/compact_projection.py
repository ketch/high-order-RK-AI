"""Exact A1 projection on the reduced (11,7) opening curves."""
from compact_open import *
from fixed import projection
from discriminant import disc
from norms import norm_factors
from plane_fibres import lift_b
from flag_limits import flag_limits
from good_fibre import scale_fibre
from euler import factors
def cover(st):
    f,cs,R,D,pa,v,z,den,tests=data(st)
    C,=[g for g in cs if g.deg()[1]>0]
    guard=a*(a-1)
    fixed=[g for g in cs if not g.deg()[1]]
    fixed+=factors(R.op(b'r',D),guard)
    fixed+=factors(projection(prim(tests)[0]),guard)
    _,pivot=prim(next((m,n) for m,n in pa if n))
    assert not factors(pivot,guard)
    if st=='IIa':fixed+=flag_limits('IIa')
    M,_=prim(cof(qcols(f)))
    Dsc=disc([z*k for z,k in zip(M,K)])
    for h in (f[0]*f[4]).factors():
        while not Dsc.rem(h):Dsc=Dsc/h
    vals=norm_factors(C,Dsc)
    from records import record
    for L,e in vals:record(st+'-compact','a',factor=str(L),multiplicity=e)
    print('[X] compact projection degrees',sorted((h.deg()[0],e) for h,e in vals),flush=True)
    candidates={str(z):z for z in fixed}
    for L,e in vals:
        if str(L) in candidates or not guard.rem(L):continue
        if L.deg()[0]<=4:candidates[str(L)]=L;continue
        if L.deg()[0]>50:
            out=lift_b(C,Dsc,L,f,M);assert out is not None
            print('[X] entire compact fibre',L.deg()[0],out,flush=True)
        else:scale_fibre(st,2,L,C,Dsc,f)
    print('[X] remaining original verticals',[(L.deg()[0],str(L)[:70]) for L in candidates.values()],flush=True)
    return list(candidates.values())
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    from vertical_end import vertical
    st=sys.argv[1]
    for L in cover(st):vertical(st,"F2" if st=="IIa" else "F4",L)
