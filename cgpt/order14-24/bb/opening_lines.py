"""Exact proper scale intersections on four ordinary II-beta opening lines."""
from late_pivots import determinant_data, matrix, cof, value, polynomial, scale_raw
from itertools import combinations
from sympy import primerange

def try_place(E,n,guard,p,k,x,remove_adjacent=False):
    ev=lambda f:value(f,k,x,p)
    if not ev(guard):return
    cubic=polynomial(list(map(ev,E)),p)
    if cubic.degree()!=3:return
    if remove_adjacent:
        cubic=cubic.exquo(polynomial([-x,1],p))
    roots=cubic.ground_roots()
    if len(roots)!=cubic.degree():return
    for root in roots:
        d=int(root)%p
        if d==0:return
        for rows in combinations(matrix(d),3):
            t,s,be,u=map(ev,cof(rows))
            if not u:continue
            t,s,be=[v*pow(u,-1,p)%p for v in (t,s,be)]
            if not t:continue
            ns=[0]+list(map(ev,n))
            ns[0]=(2*(3*(d+t)-d*s)*ns[1]+(be-3*(4-s))*ns[2])*pow(2*d*t,-1,p)%p
            P,Q,_=scale_raw(d,t,s,be,ns,p)
            if (P.degree(),Q.degree(),P.gcd(Q).degree())==(6,7,0):
                if all(any(part.nth(0) for part, _ in F.factor_list()[1]) for F in (P,Q)):break
        else:return
    return sorted(int(r)%p for r in roots)

def run():
    E,_,_,n,guard=determinant_data()
    from node_collisions import at_node
    from shape import a,b
    assert not at_node(E,b).rem(a-b)
    lines=[('X=k',lambda v,p:(v,v),True),('X=1',lambda v,p:(v,1),False),
           ('X=1/2',lambda v,p:(v,pow(2,-1,p)),False),('k=1/2',lambda v,p:(pow(2,-1,p),v),False)]
    for label,node,remove in lines:
        for p in primerange(1009,1050):
            for v in range(2,100):
                k,x=node(v,p)
                roots=try_place(E,n,guard,p,k,x,remove)
                if roots:
                    print('[X] opening line',label,'prime, opening, all retained nodes',p,(k,x),roots,
                          'full scale degrees and gcd one at every node',flush=True)
                    print('[M] at each retained node, deleting either scale equation leaves a nonzero geometric scale',flush=True)
                    break
            else:continue
            break
        else:raise ArithmeticError(label)
if __name__=='__main__':run()
