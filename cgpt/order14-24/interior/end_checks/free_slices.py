"""Free-quartic component on fixed opening-node equalities."""
from coincident import *
from free_shapes import interpolate, mulnode, jj, dot
from orbits import places
from rational import check_place
def curves():
    q=[pol(1)]
    for root in [1,a,b]:q=mulnode(q,root)
    N=stage('IIb')[3]
    C,=[v for v in dot(q,N).gcd(dot(jj(q),N)).factors() if v.deg()==(3,3)]
    T=interpolate([tail_test(mulnode(q,pol(z)),q)/(a*b*pol(z)**2) for z in range(1,7)])
    return q,C,T
def check_free(name,L,k,x,T,q):
    F=Fibre(L)
    # At this base the physical quintic is (t-z)q. Work over its actual
    # number field in the remaining root z, also when z is multiple.
    f=mulnode(q,b)
    G=F.get(sum((z*b**i for i,z in enumerate(T)),pol(0)))
    assert G and k.rem(L) and x.rem(L)
    for W,e in F.strip(G,[b]).factor_list()[1]:
        ff=[F.unpack(F.get(z)%W) for z in f]
        M=[F.get(y)%W for y in cof(qcols(ff))]
        support=[j for j,m in enumerate(M) if m]
        if not support:continue
        lo,hi=support[0],support[-1]
        for p,k0,z0 in places(F,W,1009,5000):
            f0=[value(v,k0,z0,p) for v in ff]
            co=[K[i]*value(F.unpack(M[i]),k0,z0,p)%p for i in range(7)]
            if not(f0[0] and f0[-1] and co[lo] and co[hi]):continue
            out=check_place(3,p,f0,co[lo:hi+1],[])
            if out is not None:
                print('[X] free node slice',name,'base and z degrees',L.deg()[0],W.degree(),'place',p,k0,z0,'A2',out,flush=True)
                record('free-node-slices',name,base=str(L),z_factor=str(F.unpack(W)))
                break
        else:raise ArithmeticError('no good place for a free node slice')
def run():
    q,C,T=curves()
    for name,node,v in [('x=k',a,False),('x=1',pol(1),False),
                 ('x=1/2',pol('1/2'),False),('k=1/2',pol('1/2'),True)]:
        sub=lambda z:substitute(z,node,v)
        cp=sub(C);assert cp
        k,x=sub(a),sub(b)
        for L in cp.factors():
            if not (k*(k-1)*x).rem(L):continue
            check_free(name,L,k,x,[sub(y).rem(L) for y in T],[sub(y).rem(L) for y in q])
    # Additional faces z=0 are inadmissible; z=k,x,1 or 1/2 reduce the tail
    # to a bivariate polynomial and the remaining projection to one coordinate.
    for name,z in [('z=k',a),('z=x',b),('z=1',pol(1)),('z=1/2',pol('1/2'))]:
        A=sum((co*z**i for i,co in enumerate(T)),pol(0))
        D=C.op(b'r',A);assert D
        for L in D.factors():
            if not (a*(a-1)).rem(L):continue
            F=Fibre(L);X=F.strip(F.gcd([C,A]),[b])
            for W,e in X.factor_list()[1]:
                from vertical_end import orbit
                orbit(F,W,mulnode(q,z),(3,))
                record('free-node-slices',name,base=str(L),x_factor=str(F.unpack(W)))
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]));run()
