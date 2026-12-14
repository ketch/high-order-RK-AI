"""Exact exclusion on the complete ordinary II-beta line k=2X+3."""
import sympy as sp

from late_pivots import determinant_data
from ordinary_rank import interpolate, matrix
from backward import scales
from exceptional_elim import test_scale, polynomial
from shape import a, b, pol
from algebra import cof, grid_norm, factor_a, fibre_gcd, at_a, value, linear_places
from scales import ar


def line(v):
    # Substitute k=2X+3; re-use a as X and b as D in the resulting plane.
    return pol(str(v.rem(a-2*b-3)).replace('b','a'))


def in_node(row):
    return sum((line(v)*b**i for i,v in enumerate(row)),pol(0))


def setup():
    E, _, _, moments, opening_guard = determinant_data()
    n = [line(v/(a*(a-1))) for v in moments]
    pivots = []
    for omit in range(4):
        def entry(d,j):
            rows = matrix(d)
            return cof(rows[:omit]+rows[omit+1:])[j]
        pars = [in_node(interpolate(lambda d:entry(d,j),3)) for j in range(4)]
        content = pars[0]
        for v in pars[1:]:
            content = content.gcd(v)
        pars = [v/content for v in pars]
        t,s,beta,u = pars
        nn = [2*(3*(b*u+t)-b*s)*n[0]+(beta-3*(4*u-s))*n[1]]
        nn += [2*b*t*v for v in n]
        P,Q,contents = scales(b,t,s,beta,u,nn)
        parts = [content,b,t,u,t-b*u,b-a,t-a*u]
        guard = sp.prod(parts)
        for v in contents:
            assert all(not guard.rem(h) or not line(opening_guard).rem(h) for h in v.factors())
        if omit == 0:
            projection = grid_norm(P,Q)*content*contents[0]*contents[1]
        pivots.append((pars,nn,P,Q,parts,guard))
    return in_node(E),projection,line(opening_guard),pivots


def small_place(L,g,guards,rows):
    # A squarefree full-degree specialization separates excluded roots from
    # all the residual roots. Strip only gcds already computed over Q[X]/L.
    for p in sp.primerange(1009,4000):
        p = int(p)
        for x in linear_places(L,p):
            try:
                spec = lambda h:polynomial(at_a(h,x,p),p)
                v = spec(g)
                if v.degree()!=g.deg()[1] or v.gcd(v.diff()).degree():
                    continue
                for h in guards:
                    v = v.exquo(v.gcd(spec(h)))
                for node,_ in v.factor_list()[1]:
                    ar.init(p)
                    ar.set_ring(ar.read(' '.join(str(int(c)%p) for c in reversed(node.monic().all_coeffs()))))
                    def element(h):
                        return ar.reduced(ar.read(' '.join(str(int(c)%p) for c in reversed(spec(h).all_coeffs()))))
                    A,B = [[element(h) for h in row] for row in rows]
                    if not A or not B or not (A[-1] or B[-1]):
                        break
                    A,B = ar.trim(A),ar.trim(B)
                    if len(A)<2 or len(B)<2 or len(ar.gcd(A,B))!=1:
                        break
                    # Deleting either scale equation leaves a nonzero geometric scale.
                    if not (any(A[:-1]) and any(B[:-1])):
                        break
                else:
                    return p,x,v.degree()
            except ArithmeticError:
                continue
    raise AssertionError(('missing unit place',L.deg()))


def run():
    e,projection,opening,pivots = setup()
    R = e.op(b'r',projection)
    assert R
    degrees = []
    for L,_ in factor_a(R):
        if not opening.rem(L):
            continue
        degree = L.deg()[0]
        degrees.append(degree)
        if degree == 612:
            p,x,d = 1009,7,463
            assert x in linear_places(L,p)
            F,G = [polynomial(at_a(z,x,p),p) for z in (e,projection)]
            g = F.gcd(G)
            assert F.degree()==3 and g.degree()==1 and not g.eval(d)
            pars,n,P,Q,_,guard = pivots[0]
            assert value(guard,x,d,p)
            trace = test_scale(p,x,d,n,P,Q,pars,node_value=d)
            assert trace and trace[0].startswith('trace nonzero')
            print('[X] II-beta line degree 612: unique node, every scale fails trace, deletion passes',trace)
            continue
        for k,(pars,n,P,Q,parts,guard) in enumerate(pivots):
            g = e.rem(L)
            for old in pivots[:k]:
                g = fibre_gcd(L,g,(old[0][-1]*old[4][0]).rem(L))
            if g.deg()[1]<=0:
                continue
            guards = [fibre_gcd(L,g,v.rem(L)) for v in parts]
            rows = [[v.rem(L) for v in row] for row in (P,Q)]
            for row in rows:
                while row and not row[-1]:
                    row.pop()
            place = small_place(L,g,guards,rows)
            print('[X] II-beta line base degree',degree,'pivot',k,'simple place and remaining node degree',place)
    assert sorted(degrees)==[3,11,22,25,612]
    print('[P,X] all four pivots on k=2X+3 excluded, including the lower-degree boundary orbits')


if __name__=='__main__':
    run()
