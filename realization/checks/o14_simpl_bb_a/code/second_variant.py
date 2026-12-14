"""Bidegree of the variant of the second scale equation in which theta is replaced by the
value n0 forced by row E1 in the terms (s-2)*theta and -2*T*theta of row E6 (this is how the
round-6 'second' polynomial is described; own implementation from the formulas)."""
import sys
import sympy as sp
from sources import derive, opening, single_rows, primitive_in_c, bidegree_fixed_c, c, D, T, s, beta

for st in sys.argv[1:] or ['Ia', 'Ib', 'IIa']:
    d = derive(st)
    x, y = d['x'], d['y']
    n = opening(st)
    _, loc = single_rows(n)
    n1, n2 = n[0], n[1]
    n0f = -(2*(D*s - 3*(D + T))*n1 + (3*(4 - s) - beta)*n2) / (2*D*T)
    E6v = D*(c*T*loc['J1'] + (s - 2)*n0f + (1 - c*T)*loc['f1']/56) - 2*T*n0f - (2*(s - 3) + beta)*n1
    Qv = sp.together(E6v.subs(d['sol']))
    Qvp, g = primitive_in_c(Qv, x, y)
    print(st, 'variant second equation: deg_c', sp.Poly(Qvp.as_expr(), c).degree(),
          'bidegree', bidegree_fixed_c(Qvp, x, y), '| content removed', sp.factor(g.as_expr()))
    (r, s_), (u_, v_) = bidegree_fixed_c(d['P'], x, y), bidegree_fixed_c(Qvp, x, y)
    print('   rv+su with P =', r*v_ + s_*u_)
    sys.stdout.flush()
