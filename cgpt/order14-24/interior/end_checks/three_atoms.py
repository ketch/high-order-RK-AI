"""A rank-three stage-eleven moment matrix on the common-quartic curve."""
from hankel_faces import *
from free_shapes import interpolate
from algebra import grid_norm,tt
from orbits import places
from vertical_end import orbit
def at_t(f,t):return sum((u*t**j for j,u in enumerate(f,1)),pol(0))
def conditions():
    q,C,T=curves()
    nodes=[pol(1),a,b]
    N=stage('IIb')[3]
    # Recover the three weights by Cramer's rule, on distinct nonzero nodes.
    A=[[r**j for r in nodes] for j in (1,2,3)]
    weights=[det([row[:i]+[N[j]]+row[i+1:] for j,row in enumerate(A)]) for i in range(3)]
    weights,_=prim(weights)
    tests=[]
    for v in (jj(jj(q)),jj(jj(tt(q)))):
        co=[u*at_t(v,r) for u,r in zip(weights,nodes)]
        samples=[sum((y*product([r-t for j,r in enumerate(nodes) if j!=i]) for i,y in enumerate(co)),pol(0)) for t in (1,2,3)]
        co,content=prim(interpolate(samples))
        keep=a*b*(a-1)*(b-1)*(a-b)
        assert all(not keep.rem(z) for z in content.factors())
        tests.append(co)
    return C,T,q,tests
def run():
    C,T,q,(P,Q)=conditions()
    keep=a*b*(a-1)*(b-1)*(a-b)
    res=grid_norm(P,Q);a0=C.op(b'r',res);assert a0
    from algebra import factor_a
    for L,e in factor_a(a0):record('rank-three','k',factor=str(L),multiplicity=e)
    print('[X] three-atom projection degrees',res.deg(),[(s.deg()[0]) for s in a0.factors()],flush=True)
    for L in a0.factors():
        if not (a*(a-1)).rem(L):continue
        F=Fibre(L);X=F.strip(F.gcd([C,res]),[keep])
        for W,_ in X.factor_list()[1]:
            assert W.degree()==1
            x=b-F.unpack(W.monic())
            conv=lambda y:fibre_eval(L,y,x)
            G=F.gcd([sum((conv(y)*b**i for i,y in enumerate(rows)),pol(0)) for rows in (P,Q,T)])
            assert G
            G=F.strip(G,[b,b-1,b-a,b-x])
            for Z,_ in G.factor_list()[1]:
                orbit(F,Z,mulnode([conv(y) for y in q],b),(3,))
                print('[X] three-atom opening and third root degrees',L.deg()[0],Z.degree(),flush=True)
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]));run()
