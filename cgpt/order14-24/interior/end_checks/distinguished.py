"""The distinguished quintic in the regular II-beta F2 plane."""
from hankel_faces import *
from vertical_end import orbit
def run():
    h,q,rc,pairs,old=regular('IIb','F2');(m,n),_=prim(old[:2])
    T=tail_test(h,q)
    guard=rc*n*h[0]*a*(a-1)*b*(b-1)*(a-b)
    W,=[v for v in T.factors() if guard.rem(v)]
    res=m.op(b'r',W);assert res
    from algebra import factor_a
    for L,e in factor_a(res):record('distinguished','k',factor=str(L),multiplicity=e)
    print('[X] distinguished shape: flag/tail bidegrees',m.deg(),W.deg(),'projected factor degrees',
          [v.deg()[0] for v in res.factors()],flush=True)
    for L in res.factors():
        if not (a*(a-1)).rem(L):continue
        if L.deg()[0]>4:
            from plane_fibres import lift_b
            M=cof(qcols(h))
            two=lift_b(m,W,L,h,M,2);three=lift_b(m,W,L,h,M,3)
            if two is not None and three is not None:
                print('[X] whole distinguished fibre',L.deg()[0],two,three,flush=True)
                continue
        F=Fibre(L);G=F.strip(F.gcd([m,W]),[guard])
        for Z,e in G.factor_list()[1]:orbit(F,Z,h,(2,3))
    # If rank three forces f to share the four roots of q_* with h and
    # f is independent of h, the entire plane is the common-quartic plane.
    qstar,C,_=curves();N=stage('IIb')[3]
    valid=[v for v in dot(qstar,N).gcd(dot(jj(qstar),N)).factors() if (a*b*(a-1)).rem(v)]
    assert len(valid)==1 and not valid[0].rem(C)
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]));run()
