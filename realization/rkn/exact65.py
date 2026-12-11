"""Try to build an exact (rational or algebraic) explicit RKN method of order 6 with 5 stages, in the START-and-END
structure that Theorem 2 forces (NOTES.md Section 3.5): c_1 = 0, c_5 = 1, A1 = c^2/2, b = d(I-C), dA = d(I-C)^2/2.
Nodes c_2, c_4 rational (chosen), c_3 from the orthogonality int t(t-c2)(t-c3)(t-c4)(t-1) dt = 0, d from quadrature.
Then solve all order conditions for the 10 entries of A with sympy (Groebner basis over Q).
Usage: python3 exact65.py c2 c4    (rationals like 1/4)
"""
import sys
import sympy as sp
from fractions import Fraction
from rkn_trees import trees_upto, rho, rhs_d, rhs_b, make_phi, order_of

c2 = sp.Rational(sys.argv[1]); c4 = sp.Rational(sys.argv[2])
t, c3s = sp.symbols('t c3')
c3 = sp.solve(sp.integrate(t * (t - c2) * (t - c3s) * (t - c4) * (t - 1), (t, 0, 1)), c3s)[0]
c = [sp.Integer(0), c2, c3, c4, sp.Integer(1)]
print('nodes', c)
s = 5
dsym = sp.symbols('d1:6')
sol = sp.solve([sum(dsym[i] * c[i] ** k for i in range(s)) - sp.Rational(1, k + 1) for k in range(6)], dsym, dict=True)
assert len(sol) == 1, sol
d = [sp.nsimplify(sol[0][x]) for x in dsym]
print('d', d)
b = [d[i] * (1 - c[i]) for i in range(s)]
a = {}
A = [[sp.Integer(0)] * s for _ in range(s)]
for i in range(s):
    for j in range(i):
        a[(i, j)] = sp.Symbol(f'a{i+1}{j+1}')
        A[i][j] = a[(i, j)]
phi = make_phi(A, c, one=sp.Integer(1))
eqs = []
for tr in trees_upto(6):
    v = phi(tr)
    eqs.append(sp.expand(sum(d[i] * v[i] for i in range(s)) - sp.Rational(rhs_d(tr).numerator, rhs_d(tr).denominator)))
    if rho(tr) <= 5:
        eqs.append(sp.expand(sum(b[i] * v[i] for i in range(s)) - sp.Rational(rhs_b(tr).numerator, rhs_b(tr).denominator)))
eqs = [e for e in set(eqs) if e != 0]
print(len(eqs), 'nonzero equations in', len(a), 'unknowns')
G = sp.groebner(eqs, *a.values(), order='lex')
print('Groebner basis:')
for g in G.exprs:
    print('  ', g)
sols = sp.solve(G.exprs, list(a.values()), dict=True)
print(len(sols), 'solutions')
for so in sols:
    Ae = [[sp.nsimplify(A[i][j].subs(so)) if j < i else sp.Integer(0) for j in range(s)] for i in range(s)]
    free = [x for x in a.values() if x not in so]
    print('solution', so, ' free:', free)
    if free:
        continue
    Af = [[Fraction(str(Ae[i][j])) if Ae[i][j].is_Rational else None for j in range(s)] for i in range(s)]
    if all(Af[i][j] is not None for i in range(s) for j in range(s)) and all(x.is_Rational for x in c + d):
        cf = [Fraction(str(x)) for x in c]; df = [Fraction(str(x)) for x in d]; bf = [Fraction(str(x)) for x in b]
        print('  exact order (Fractions):', order_of(Af, cf, df, bf, pmax=8))
