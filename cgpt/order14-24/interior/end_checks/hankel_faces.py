"""Remove rank loss in the three-node Hankel system at stage nine."""
from free_slices import *
from algebra import fibre_gcd,fibre_eval
from good_fibre import strip,scale_fibre
from rational import certify_factor
def domain():
    h,q,rc,N,extras=stage('IIb')
    _,_,_,_,old=regular('IIb','F2');(m,n),_=prim(old[:2])
    f,ct=prim([n*u-m*v for u,v in zip(h,q)])
    forbid=product([rc,a,a-1,n,f[0],f[4]])
    C,=[v for v in tail_test(f,q).factors() if forbid.rem(v)]
    q3,C3,T=curves()
    N3=det([N[j:j+3] for j in range(3)])
    faces=[v for v in N3.factors() if (a*(a-1)*b).rem(v)]
    return f,forbid,C,q3,C3,T,faces
def run():
    f,guard,C,q,C3,T,faces=domain()
    for i,E in enumerate(faces):
        print('[X] stage-nine Hankel boundary',E,flush=True)
        # Use the parameter for which the boundary is linear, or the moving
        # node on the fixed quadratic boundary.
        rotate=(E.deg()[1]!=1)
        sub=lambda v:switch(v) if rotate else v
        V=sub(E);Fshape=[sub(v) for v in f];allow=sub(guard)
        for brc,curve in [('regular',C),('quartic',C3)]:
            H=sub(curve);U=H.op(b'r',V);assert U
            for L in U.factors():
                # On a genuine end both opening nodes are nonzero and distinct from 1.
                if not (a*(a-1)).rem(L):continue
                B=fibre_gcd(L,V,H)
                B=strip(L,B,allow if brc=='regular' else sub(a*(a-1)*b))
                if B.deg()[1]<=0:continue
                print('[X]',brc,'base and relative degrees',L.deg()[0],B.deg()[1],flush=True)
                if brc=='regular':
                    if B.deg()[1]==1:
                        root=b-B
                        ff=[fibre_eval(L,z,root) for z in Fshape]
                        M=[y.rem(L) for y in cof(qcols(ff))]
                        if not any(M):continue
                        ans=[certify_factor(j,L,ff,M) for j in (2,3)]
                        print('[X] both scale tests',ans,flush=True)
                    else:
                        for j in [2,3]:scale_fibre('IIb',j,L,B,pol(0),Fshape)
                else:
                    assert B.deg()[1]==1
                    root=b-B
                    fix=lambda y:fibre_eval(L,sub(y),root)
                    check_free('stage-nine Hankel',L,fix(a),fix(b),list(map(fix,T)),list(map(fix,q)))
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]));run()
