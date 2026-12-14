"""Exact tests on the isolated bases of the II-beta F2 flag pencil."""
from exceptional_f2 import *
from algebra import fibre_eval
from vertical_end import switch
from good_fibre import scale_fibre
from plane_fibres import lift_b
from discriminant import disc
from pathlib import Path
def test_base(F,Z,h,q,br):
    L=F.L
    assert Z.degree()==1
    x=b-F.unpack(Z.monic())
    h=[fibre_eval(L,z,x) for z in h]
    q=[fibre_eval(L,z,x) for z in q]
    # The pencil coordinate is free, so clear the leading nonzero quartic
    # coefficient in the field basis. h has unit leading coefficient.
    pivot=next(z for z in reversed(q) if z)
    q=[F.unpack(F.get(z).exquo(F.get(pivot))) for z in q]
    f=combine(h,q,1,b);T=tail_test(f,q).rem(L)
    C=switch(L);ff=[switch(z) for z in f]
    if T:
        D=switch(T)
    elif br==2:
        M=cof(qcols(f));D=switch(disc([(z*k).rem(L) for z,k in zip(M,K)]).rem(L))
    else:
        from constant_plane import verify
        verify(F,h,q,cof(qcols(f)))
        return
    assert D
    N=C.op(b'r',D)
    assert N
    M,_=prim(cof(qcols(ff)))
    for W in N.factors():
        print('[X] isolated base degree',L.deg()[0],'branch',br,'pencil factor degree',W.deg()[0],flush=True)
        if W.deg()[0]>50:
            out=lift_b(C,D,W,ff,M,br)
            assert out is not None
            print('[X] whole pencil orbit',out,flush=True)
        else:scale_fibre('IIb',br,W,C,D,ff)
def run(br):
    for F,Z,h,q in bases():test_base(F,Z,h,q,br)
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    run(int(sys.argv[1]))
