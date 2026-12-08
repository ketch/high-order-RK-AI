"""Tests of interval.py, trees.py and of identities used in CHECK.md.   python3 selftest.py"""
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
# 4. identities of Section 4 of CHECK.md at random nodes (with interval arithmetic: the enclosures contain 0 and are narrow)
small = lambda x: x.has0() and x.r < ONE//10**300; n4 = n5 = 0
for _ in range(20):
    c = random.sample([Fr(i, 97) for i in range(1, 97)], 5); D = left_live([num(x) for x in c], num(Fr(1, 7)), num(Fr(50, 49)), num(Fr(1, 3))); t = D['t']; q = [1/(x-c[4]) for x in c[:4]]
    f = [ZERO]+[num(rnd()) for _ in range(7)]; F = integ(f); cc = [num(x) for x in c]; assert small(total(D['A4'][i]*value(f, cc[i])+D['B12'][i]*value(F, cc[i]) for i in range(4)))
    A13 = [a*x for a, x in zip(D['A4'], q)]; assert small(total(a*value(f, x) for a, x in zip(A13, cc))+total(a*value(F, x) for a, x in zip(D['B13'], cc))); n4 += 2
    e1 = D['eq'][0]; assert not e1.has0() and small(total(D['B13'][i]*t[i] for i in range(5))) and small(total(D['B13'][i]*(c[i]-c[4])*t[i] for i in range(4))+e1); n5 += 1; CHOICE.clear()
print('residue identities on tP_6: %d tests; sum B13 c t = -e1 at %d random node sets (so the second equation follows from e1 = 0)' % (n4, n5))
