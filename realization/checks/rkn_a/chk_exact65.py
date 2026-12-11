"""Checker A: exact 5-stage RKN methods of order 6 (NOTES.md Sections 4.2, 5), with my own tree code (chk_trees.py).

1. The stored methods realization/rkn/methods/s5_p6_exact_q1{2,3,4,5}.txt: all SN-tree conditions of order <= 6 hold
   exactly; some condition of order 7 fails.
2. Nodes 0, 1/4, 1/2, 3/4, 1, d = Boole weights (7, 32, 12, 32, 7)/90, b = d(1-c): solve ALL order-6 conditions for
   the 10 entries of abar (nothing else imposed, in particular not abar 1 = c^2/2), Groebner basis over Q.
3. Two-parameter family: c2 = x, c4 = y symbolic, c1 = 0, c5 = 1, c3 from int t(t-x)(t-c3)(t-y)(t-1) = 0,
   d from the quadrature conditions of degree <= 5, b = d(1-c); solve the order-6 conditions for abar over Q(x, y).
"""
import sys
import sympy as sp
from fractions import Fraction as Fr
from chk_trees import fat_trees, gamma_fat, phi as phi_fr

sys.setrecursionlimit(10000)


def phi_sym(F, A, c):
    s = len(c)
    v = [sp.Integer(1)] * s
    for m in F:
        if m == 'L':
            v = [v[i] * c[i] for i in range(s)]
        else:
            u = phi_sym(m[1], A, c)
            v = [v[i] * sum(A[i][j] * u[j] for j in range(s)) for i in range(s)]
    return v


def conds(A, c, d, b, p):
    eqs = []
    for n in range(1, p + 1):
        for F in fat_trees(n):
            v = phi_sym(F, A, c)
            g = gamma_fat(F)
            eqs.append(sum(d[i] * v[i] for i in range(len(c))) - sp.Rational(1, g))
            if n <= p - 1:
                eqs.append(sum(b[i] * v[i] for i in range(len(c))) - sp.Rational(1, (n + 1) * g))
    return eqs


def read(fn):
    A, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        x = line.split()
        if x[0] == 'a':
            A[(int(x[1]) - 1, int(x[2]) - 1)] = sp.Rational(x[3])
        else:
            {'c': c, 'd': d, 'b': b}[x[0]][int(x[1]) - 1] = sp.Rational(x[2])
    s = len(c)
    return ([[A.get((i, j), sp.Integer(0)) for j in range(s)] for i in range(s)], [c[i] for i in range(s)],
            [d[i] for i in range(s)], [b[i] for i in range(s)])


if __name__ == '__main__':
    mdir = sys.argv[1]
    print('Part 1: stored exact methods')
    for q in (12, 13, 14, 15):
        A, c, d, b = read(f'{mdir}/s5_p6_exact_q{q}.txt')
        e6 = [sp.nsimplify(e) for e in conds(A, c, d, b, 6)]
        e7 = [sp.nsimplify(e) for e in conds(A, c, d, b, 7)]
        print(f'  q{q}: c = {c}; order-6 conditions all zero: {all(e == 0 for e in e6)} ({len(e6)} conditions);'
              f' nonzero order-7 residuals: {sum(e != 0 for e in e7)}')
    print('Part 2: nodes 0,1/4,1/2,3/4,1, Boole weights, b = d(1-c), abar free')
    s = 5
    c = [sp.Integer(0), sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4), sp.Integer(1)]
    d = [sp.Rational(x, 90) for x in (7, 32, 12, 32, 7)]
    b = [d[i] * (1 - c[i]) for i in range(s)]
    asyms = []
    A = [[sp.Integer(0)] * s for _ in range(s)]
    for i in range(s):
        for j in range(i):
            A[i][j] = sp.Symbol(f'a{i+1}{j+1}'); asyms.append(A[i][j])
    eqs = [sp.expand(e) for e in conds(A, c, d, b, 6)]
    eqs = [e for e in set(eqs) if e != 0]
    G = sp.groebner(eqs, *asyms, order='lex')
    print('  Groebner basis (lex):')
    for g in G.exprs:
        print('    ', g)
    sols = sp.solve(G.exprs, asyms, dict=True)
    print('  solutions:', sols)
    for so in sols:
        Ae = [[A[i][j].subs(so) for j in range(s)] for i in range(s)]
        print('  row sums abar 1 - c^2/2:', [sp.simplify(sum(Ae[i]) - c[i] ** 2 / 2) for i in range(s)])
        e7 = [sp.nsimplify(e) for e in conds(Ae, c, d, b, 7)]
        print('  order 7 fails (nonzero residuals):', sum(e != 0 for e in e7))
    print('Part 3: symbolic nodes c2 = x, c4 = y')
    x, y, t, z = sp.symbols('x y t z')
    c3 = sp.solve(sp.integrate(t * (t - x) * (t - z) * (t - y) * (t - 1), (t, 0, 1)), z)[0]
    c = [sp.Integer(0), x, sp.simplify(c3), y, sp.Integer(1)]
    print('  c3 =', c[2])
    ds = sp.symbols('d1:6')
    dsol = sp.solve([sum(ds[i] * c[i] ** k for i in range(s)) - sp.Rational(1, k + 1) for k in range(5)], ds, dict=True)[0]
    d = [sp.factor(dsol[v]) for v in ds]
    chk = sp.simplify(sum(d[i] * c[i] ** 5 for i in range(s)) - sp.Rational(1, 6))
    print('  degree-5 quadrature residual:', chk)
    b = [d[i] * (1 - c[i]) for i in range(s)]
    eqs = [sp.together(sp.expand(e)) for e in conds(A, c, d, b, 6)]
    eqs = [sp.numer(e) for e in eqs]
    eqs = [sp.expand(e) for e in eqs if sp.expand(e) != 0]
    print(' ', len(eqs), 'nonzero equations (numerators) in abar over Q(x,y)')
    sols = sp.solve(eqs, asyms, dict=True)
    print('  number of solutions:', len(sols))
    for so in sols:
        print('  free abar entries:', [v for v in asyms if v not in so])
        for v in asyms:
            if v in so:
                print('    ', v, '=', sp.factor(so[v]))
        Ae = [[sp.simplify(A[i][j].subs(so)) for j in range(s)] for i in range(s)]
        res = [sp.simplify(e) for e in conds(Ae, c, d, b, 6)]
        print('  all order-6 conditions vanish identically in x, y:', all(r == 0 for r in res))
        print('  row sums abar 1 - c^2/2:', [sp.simplify(sum(Ae[i]) - c[i] ** 2 / 2) for i in range(s)])
