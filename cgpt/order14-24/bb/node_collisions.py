"""Finite intersections when a bridge node equals an earlier normalized opening node."""
from late_pivots import *


def charge(f,guard):
    return [L for L in f.factors() if guard.rem(L)]

def at_node(E,root):
    return sum(z*root**i for i,z in enumerate(E))

def run():
    E,U,curves,n,guard=determinant_data()
    for node,label in [(pol(1),'1'),(a,'k')]:
        # Adjacent X is already forbidden for both bridge nodes.
        mask=guard*(node-b)
        cases=charge(at_node(E,node),mask)
        assert [L.deg() for L in cases]==([(9,7)] if label=='1' else [(10,6)])
        for L in cases:
            print('[X] D='+label,'curve',L.deg(),flush=True)
            assert residue(E,[-node,pol(1)],L,n,guard)
        def constraint(d):
            t,s,be,u=cof(matrix(d)[1:])
            return t-node*u
        R=interpolate(constraint,2)
        cases=charge(grid_norm(E,R),mask)
        assert sorted(L.deg() for L in cases)==([(18,14)]*2 if label=='1' else [(18,13),(18,14)])
        for L in cases:
            print('[X] T='+label,'curve',L.deg(),flush=True)
            assert residue(E,R,L,n,guard)
    print('[P,X] six opening-node coincidence components are finite over characteristic zero')
if __name__=='__main__':run()
