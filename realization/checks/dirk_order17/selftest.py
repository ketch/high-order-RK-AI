"""Tests of interval.py, trees.py and of identities used in CHECK.md.   python3 selftest.py     (parts 1 to 3 copied from ../dirk_order16/selftest.py)"""
import random, itertools
from stages import *
from trees import residuals
random.seed(16); rnd = lambda: Fr(random.randint(-10**6, 10**6), random.randint(1, 10**6)); cont = lambda I, x: abs(Fr(I.m, ONE)-x) <= Fr(I.r, ONE)
# 1. interval operations with wide and narrow operands against exact rational arithmetic; gradients against exact derivatives
count = 0
for _ in range(20000):
    rad = random.choice([0, 1, ONE >> 600, ONE >> 40]); a, b = rnd(), rnd(); I = [Num(num(v).m, num(v).r+rad) for v in (a, b)]; a2, b2 = [v+Fr(random.randint(-rad, rad), ONE) for v in (a, b)]
    for op in (lambda x, y: x+y, lambda x, y: x-y, lambda x, y: x*y, lambda x, y: x*7-y*Fr(3, 11)): assert cont(op(*I), op(a2, b2)); count += 1
    if not I[1].has0(): assert cont(I[0]/I[1], a2/b2); count += 1
for _ in range(300):
    x, y = rnd(), rnd()
    if x == 0 or y == 0 or x+y == 0: continue
    X, Y = variables([num(x), num(y)]); f = (X*X*Y-3*X)/(X+Y)+2/Y; d = x+y; n = x*x*y-3*x
    assert cont(f, n/d+2/y) and cont(f.g[0], (2*x*y-3)/d-n/d**2) and cont(f.g[1], x*x/d-n/d**2-2/y**2); count += 3
print('interval operations and derivatives checked against rational arithmetic:', count)
# 2. solve and determinant
M = [[rnd() for _ in range(5)] for _ in range(5)]; v = [rnd() for _ in range(5)]; S = solve([[num(x) for x in r] for r in M], [[num(sum(a*b for a, b in zip(r, v)))] for r in M]); assert all(cont(s[0], x) for s, x in zip(S, v))
M[4] = [a+2*b-c for a, b, c in zip(M[0], M[1], M[2])]
for f in (lambda A: solve(A, [[UNIT]]*5), determinant):
    try: f([[num(x) for x in r] for r in M]); raise SystemExit('a singular matrix was accepted')
    except ZeroDivisionError: pass
for rhs, want in ((Fr(2), 'PASSED'), (Fr(2)+Fr(1, 10**40), 'NO ZERO IN THE BOX')):
    r2 = num(Fr(14142135623730950488, 10**19)); F = lambda z: [z[0]*z[0]-2]; x = newton(F, [r2], 6, lambda *_: None); assert krawczyk(lambda z: [z[0]*z[0]-rhs], x, ONE//10**70, lambda *_: None)[0] == want
assert krawczyk(lambda z: [z[0]*z[0]], [num(Fr(1, 10**80))], ONE//10**70, lambda *_: None)[0] != 'PASSED'
print('singular matrices rejected; Krawczyk: sqrt(2) accepted, shifted equation refused, double zero not accepted')
# 3. trees.py against an independent exact evaluation (recursive, rational) on random tableaux
def trees(n):
    """rooted trees as sorted tuples of subtrees"""
    T = {1: [()]}
    for o in range(2, n+1):
        S = set()
        def rec(m, cur):
            if m == 0: S.add(tuple(sorted(cur))); return
            for k in range(1, m+1):
                for t in T[k]:
                    if not cur or t <= cur[-1]: rec(m-k, cur+[t])
        rec(o-1, []); T[o] = sorted(S)
    return T
TT = trees(8)
def size(t): return 1+sum(map(size, t))
def gamma(t):
    g = size(t)
    for s in t: g *= gamma(s)
    return g
def product(A, t):
    v = [Fr(1)]*len(A)
    for s in t: u = product(A, s); v = [a*sum(x*y for x, y in zip(row, u)) for a, row in zip(v, A)]
    return v
for trial in range(3):
    n = 4; A = [[Fr(random.randint(-5, 5), random.randint(1, 4)) if j <= i else Fr(0) for j in range(n)] for i in range(n)]; b = [Fr(random.randint(-5, 5), 3) for _ in range(n)]
    if trial == 2: A = [[Fr(0)]*4, [Fr(1, 2), Fr(0), Fr(0), Fr(0)], [Fr(0), Fr(1, 2), Fr(0), Fr(0)], [Fr(0), Fr(0), Fr(1), Fr(0)]]; b = [Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 6)]
    r = residuals([[num(x) for x in row] for row in A], [num(x) for x in b], 8)
    for o in range(1, 9):
        ex = [gamma(t)*sum(x*y for x, y in zip(b, product(A, t)))-1 for t in TT[o]]; assert r[o][0] == len(ex) and r[o][1] == sum(x != 0 for x in ex) and abs(Fr(r[o][2], 1 << 560)-max(map(abs, ex))) < Fr(1, 10**100)
print('trees.py agrees with exact evaluation: numbers of trees', [len(TT[o]) for o in range(1, 9)], '(classical 4-stage method of order 4: exactly the orders 1..4 hold)')
# 4. identities of Sections 4 and 5 of CHECK.md at random nodes (with interval arithmetic: the enclosures contain 0 and are narrow)
small = lambda x: x.has0() and x.r < ONE//10**300; n1 = n2 = 0; zero = lambda f: all(small(x) for x in f)
for _ in range(20):
    c = [num(x) for x in random.sample([Fr(i, 97) for i in range(1, 97)], 8)]; a = num(rnd()); D = left_live(c[:5], a, *[num(rnd()) for _ in range(3)], *c[5:]); CHOICE.clear(); A, Bq, t, y, F = D['A4'], D['B12'], D['t'], D['y'], D['F']; e = D['eq'][0]
    f = [ZERO]+[num(rnd()) for _ in range(7)]; Jf = integ(f); assert small(total(A[i]*value(f, c[i])+Bq[i]*value(Jf, c[i]) for i in range(4)))
    assert not e.has0() and small(total(Bq[i]*t[i] for i in range(4))) and small(total(Bq[i]*c[i]*t[i] for i in range(4))+e) and small(total(Bq[i]*y[i] for i in range(4))+e); n1 += 1
    p5 = [ZERO, UNIT]
    for x in c[:5]: p5 = T_(p5, x)
    I = [UNIT, -UNIT]; J2F = integ(D['JF']); assert zero(comb([UNIT, -a, -UNIT, -UNIT], [up(D['JF']), D['JF'], D['JG'], J2F])) and zero(comb([UNIT, -UNIT, UNIT], [integ(up(p5)), up(F), D['JF']]))
    assert zero(comb([UNIT, -UNIT, num(2), num(-2)], [integ(up(up(p5))), up(up(F)), up(D['JF']), J2F])) and zero(comb(I+[c[5]], [D['p6'], up(p5), p5]))
    g = [ZERO]+[num(rnd()) for _ in range(6)]; assert small(B(Jf, g)-B(f, integ(g))) and small(B(f, up(g))-B(f, g)+B(up(f), g)); n2 += 6
print('residue identity, sum B t = 0 and sum B c t = sum B y = -sum A t at %d random node sets; %d polynomial identities of Section 5' % (n1, n2))
