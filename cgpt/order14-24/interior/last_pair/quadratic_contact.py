"""The last weighted directions over 6*k^2-9*k+1."""
from tangent_rank import *
from fixed_bases import bases as base_factors

def run():
    C,fs=initial(); L=pol('6*a^2-9*a+1')
    assert not (base_factors(C,fs)[9]-L)
    F=Fibre(L)
    pieces=centre_factors(C,L,F,[fs[0]*fs[-1]])
    G,=pieces
    assert G.degree()==2
    # s=k+x, new second variable the old k. The closed point has degree four.
    change=lambda v:subst(v,b,a-b)
    A,B=change(L),change(F.unpack(G))
    (M,e),=factor_a(A.op(b'r',B))
    assert e==1 and M.deg()[0]==4
    K=Fibre(M);B0=fibre_gcd(M,A,B);assert B0.deg()[1]==1
    root=b-K.unpack(K.get(B0).monic())
    C=change(C);fs=list(map(change,fs))
    blow=lambda v:subst(v,a,root+M*b)
    degree,T=valuation(blow(C),M)
    assert degree==2
    (Y,m),=K.get(T.rem(M)).factor_list()[1]
    assert Y.degree()==1 and m==2
    centre=b-K.unpack(Y.monic())
    mult,cone=initial_form(T,M,centre)
    (H,m),=K.get(cone).factor_list()[1]
    assert mult==2 and m==1 and H.degree()==2
    forms=[initial_form(blow(z),M,centre) for z in fs]
    assert all(K.get(poly)%H for d,poly in forms)
    w=[d-min(i for i,f in forms) for d,f in forms]
    exact=min(sum(i*j for i,j in zip(e,w)) for e,c in mon)
    assert w==[1,0,2,2,2] and (exact,flags(w))==(40,38)
    extra=M.deg()[0]*H.degree()*(exact-flags(w))
    print('[X] quadratic-contact centre degree 4, quadratic squarefree tangent; eight places, normalized shape orders',w,
          'Newton charge',exact,'previous flag charge',flags(w),'additional boundary degree',extra)
    return extra
if __name__=='__main__':run()
