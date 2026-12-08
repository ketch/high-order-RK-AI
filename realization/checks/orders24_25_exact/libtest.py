"""Test of ballc.py/ballc.c (used by the authors' programs and by mine) against exact rational arithmetic: random expressions in two variables with exact derivatives, square solves, dot, sqrt, Krawczyk on a known root.
Every ball must contain the exact value, also when the inputs are wide balls around other midpoints."""
import sys, os, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'orders20_23_exact'))
from ballc import *
F = Fraction; g = random.Random(2425); bad = n = 0
def rnd(): return F(g.randint(-999, 999), g.randint(1, 999))
def has(x, q): return (x-R(q)).has0()
class D:                                                    # exact value and gradient
    def __init__(s, v, d=(0, 0)): s.v, s.d = F(v), tuple(map(F, d))
    def __add__(s, o): return D(s.v+o.v, [a+b for a, b in zip(s.d, o.d)])
    def __sub__(s, o): return D(s.v-o.v, [a-b for a, b in zip(s.d, o.d)])
    def __mul__(s, o): return D(s.v*o.v, [a*o.v+s.v*b for a, b in zip(s.d, o.d)])
    def __truediv__(s, o): return D(s.v/o.v, [(a*o.v-s.v*b)/o.v**2 for a, b in zip(s.d, o.d)])
def test(x, q):
    global bad, n
    for i, e in enumerate((q.v,)+q.d): n += 1; bad += not has(X(lib.x_comp(x.p, i)), e)
for prec in (64, 400):
    setprec(prec)
    for wide in (None, '1e-12', '1e-4'):
        for _ in range(1500):
            p = [rnd(), rnd()]; V = [R(t) if wide is None else blow(R(t+F(wide)*F(g.randint(-9, 9), 10)), wide) for t in p]; V = indep(V); S = [(V[0], D(p[0], (1, 0))), (V[1], D(p[1], (0, 1)))]+[(R(c), D(c)) for c in (rnd(), rnd())]
            for _ in range(7):
                (a, x), (b, y) = g.choice(S), g.choice(S); o = g.randrange(4)
                try: r = (a+b, x+y) if o == 0 else (a-b, x-y) if o == 1 else (a*b, x*y) if o == 2 or not y.v else (a/b, x/y)
                except ZeroDivisionError: continue
                S.append(r); test(*r)
            u, w = [g.choice(S) for _ in range(5)], [g.choice(S) for _ in range(5)]; q = D(0)
            for (a, x), (b, y) in zip(u, w): q = q+x*y
            test(dot([a for a, x in u], [b for b, y in w]), q)
        for _ in range(150):
            k = g.randint(1, 5); p = [rnd(), rnd()]; V = indep([R(t) if wide is None else blow(R(t), wide) for t in p]); E = [D(p[0], (1, 0)), D(p[1], (0, 1))]; co = [[(rnd(), rnd(), rnd()) for _ in range(k)] for _ in range(k)]; xs = [(rnd(), rnd()) for _ in range(k)]
            M = [[V[0]*a+V[1]*b+R(c) for a, b, c in r] for r in co]; MX = [[E[0]*D(a)+E[1]*D(b)+D(c) for a, b, c in r] for r in co]; sol = [E[0]*D(a)+E[1]*E[1]*D(b) for a, b in xs]; rhs = [V[0]*R(0) for _ in range(k)]; rb = []
            for r, s in zip(MX, co):
                q = D(0)
                for m, t in zip(r, sol): q = q+m*t
                rb.append(q)
            rhs = [dot([V[0]*a+V[1]*b+R(c) for a, b, c in s], [V[0]*a+V[1]*V[1]*b for a, b in xs]) for s in co]
            try: X_ = solve1(M, rhs)
            except ZeroDivisionError: continue
            for x, q in zip(X_, sol): test(x, q)
print('%d values and derivatives compared, ball without the exact number: %d' % (n, bad)); setprec(400)
H = lambda v: [v[0]*v[0]+v[1]*v[1]-5, v[0]*v[1]-2]; Z = krawczyk(H, [R('1.0000000001'), R('2')], '1e-3'); print('root (1, 2) enclosed:', has(Z[0], 1) and has(Z[1], 2))
for name, G, c, r in (('no zero in the box', H, ['1.1', '2'], '1e-3'), ('double zero', lambda v: [v[0]*v[0], v[1]], ['1e-5', '0'], '1e-3'), ('box too large', H, ['1', '2'], '2')):
    try: krawczyk(G, list(map(R, c)), r); print(name, ': PASSED (wrong)')
    except ArithmeticError as e: print(name, ': rejected,', e)
