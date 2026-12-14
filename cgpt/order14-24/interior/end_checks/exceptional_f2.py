"""Location of all ordinary II-beta F2 shapes outside the main curve and cubic."""
from compact_open import *
from shapes import regular
from fixed import residuals,projection
from algebra import jj
from orbits import subst_b
from good_fibre import strip
def bases():
    h,q,rc,pairs,old=regular('IIb','F2')
    m,n=old[:2];(m,n),_=prim([m,n])
    assert all(not (u*n-v*m) for u,v in pairs)
    gs=[v/n for _,v in pairs]
    assert all(not (g*m-u) for g,(u,v) in zip(gs,pairs))
    gs,C=prim(gs);assert C.deg()==(3,3)
    f,content=prim([n*u-m*v for u,v in zip(h,q)])
    tail=tail_test(f,q);guard=rc*a*(a-1)*f[0]*f[4]*n
    curves=[z for z in tail.factors() if guard.rem(z)]
    assert len(curves)==1 and curves[0].deg()==(48,29)
    print('[X] single regular chart; its one admissible tail factor has bidegree (48,29)',flush=True)
    keep=rc*a*(a-1)*C
    for group in (gs,[m,n]):
        test,_=residuals(group,keep)
        for L in projection(test).factors():
            if not keep.rem(L):continue
            F=Fibre(L);G=F.gcd(test)
            G=F.strip(G,[keep])
            if G.degree()<=0:continue
            for Z,e in G.factor_list()[1]:
                if all(not F.get(v)%Z for v in q):continue
                if all(not F.get(v)%Z for v in [q[0],h[0]]):continue
                print('[X] isolated base',L,'relative degree',Z.degree(),flush=True)
                yield F,Z,h,q
if __name__=='__main__':list(bases())
