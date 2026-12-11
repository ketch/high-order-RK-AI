"""lines_check.py (checker B): exact check over Q of obstruction (ii) of certified_numerics/NOTES.md, Section 4.2:
the five generators W, Ds, Es, Xr, V of branch 1 (order 14, 24 stages) vanish identically in X on the lines
(b, c, Y) = (5, 1, 1) and (6, 1, 1).  Input: the author's copy data/b1_polys.txt (compared with the original in
one_more/order14_24_branches/b1/ by the caller).  Also: are there other such lines with Y = c?  (resultant test)"""
import sympy as S
X, Y, c, b = S.symbols('X Y c b')
P = {}
for l in open('b1_polys.txt'):
    nm, ex = l.split(None, 1); P[nm] = S.Poly(S.sympify(ex.replace('^', '**')), X, Y, c, b)
gens = ['W', 'Ds', 'Es', 'Xr', 'V']
for bv in (5, 6):
    print('(b,c,Y) = (%d,1,1):' % bv, {g: S.expand(P[g].as_expr().subs({b: bv, c: 1, Y: 1})) for g in gens})
# On Y = c: which (b, c) make every coefficient in X of every generator vanish?
cond = []
for g in gens:
    q = S.Poly(P[g].as_expr().subs(Y, c), X)
    cond += [S.expand(co) for co in q.all_coeffs()]
cond = [S.Poly(e, b, c) for e in cond if e != 0]
G = S.groebner([e.as_expr() for e in cond], b, c, order='lex')
print('on Y = c, common zeros (b, c) of all X-coefficients: lex basis', [S.factor(e) for e in G.exprs])
