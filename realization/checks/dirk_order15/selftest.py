"""Tests of ball.py, alltrees.py and of identities used in CHECK.md.   python3 selftest.py"""
import random
from fractions import Fraction as Fr
import ball, alltrees
from ball import *
from halves import J, T, pair, mon, opening, ap
random.seed(15); n = 0
def rball(scale=40):
    m = random.randrange(-1 << P+scale, 1 << P+scale) >> random.randrange(0, P); r = random.randrange(0, 1 << random.randrange(1, P)); f = Fr(random.randrange(-1000, 1001), 1000)
    return B(m, r), (Fr(m)+f*r)/ONE                                          # ball and a rational point in it
inside = lambda b, x: abs(x*ONE-b.m) <= b.r
for _ in range(40000):
    (a, x), (b, y) = rball(), rball(); assert inside(a+b, x+y) and inside(a-b, x-y) and inside(a*b, x*y); n += 3
    if not b.has0(): assert inside(a/b, x/y); n += 1
print(n, 'random ball operations contain the rational result')
for M in ([[1, 2], [2, 4]], [[Fr(1, 3), Fr(2, 3)], [1, 2]]):
    try: solve([[Q(v) for v in r] for r in M], [[Q(1)], [Q(1)]]); raise SystemExit('singular matrix accepted')
    except ZeroDivisionError: print('singular matrix rejected')
# alltrees.evaluate against exact rational arithmetic, tableau = random point in random balls
q = lambda: Fr(random.randrange(-99, 100), 50); s = 4; tot = 0
def exact(A, b, top):
    """list by order of all residuals, trees as canonical nested tuples"""
    from itertools import combinations_with_replacement as cw
    trees = {1: [()]}; val = {}
    def parts(m, hi):
        if m == 0: yield []; return
        for k in range(min(m, hi), 0, -1):
            for r in parts(m-k, k): yield [k]+r
    for o in range(2, top+1):
        S = set()
        for p in parts(o-1, o-1):
            L = [()]
            for k in p: L = [x+(t,) for x in L for t in trees[k]]
            S |= {tuple(sorted(x)) for x in L}
        trees[o] = sorted(S)
    size = lambda t: 1+sum(map(size, t))
    gam = lambda t: size(t)*__import__('math').prod(map(gam, t))
    def phi(t):
        v = [Fr(1)]*s
        for c in t: w = phi(c); v = [x*sum(a*y for a, y in zip(r, w)) for x, r in zip(v, A)]
        return v
    return {o: sorted(gam(t)*sum(x*y for x, y in zip(b, phi(t)))-1 for t in trees[o]) for o in trees}
for rad in (0, 60, 300):                                                   # radius 2^-rad (0: exact tableau)
    A = [[q() if j <= i else Fr(0) for j in range(s)] for i in range(s)]; b = [q() for _ in range(s)]; w = lambda x: B(Q(x).m+(random.randrange(-(ONE >> rad), ONE >> rad) if rad else 0), (ONE >> rad)+1 if rad else 1)
    R = alltrees.evaluate([[w(x) for x in r] for r in A], [w(x) for x in b], P, 8); Ex = exact(A, b, 8)
    for o in R: assert R[o][0]+R[o][2] == len(Ex[o]) and max(map(abs, Ex[o])) <= Fr(R[o][4], 1 << 640) and R[o][1]+R[o][3] <= sum(x != 0 for x in Ex[o]); tot += len(Ex[o])
    if rad != 60: assert all(R[o][1]+R[o][3] == sum(x != 0 for x in Ex[o]) for o in R) and all(abs(max(map(abs, Ex[o]))-Fr(R[o][4], 1 << 640)) < Fr(1, 10**30) for o in R)
print(tot, 'tree residuals of random lower triangular tableaux agree with exact arithmetic; numbers of trees', [len(Ex[o]) for o in Ex])
# identities: exact polynomials, exact zero up to the rounding of 1/(i+1)
tiny = lambda v: v.has0() and v.r < ONE >> 1500
for _ in range(50):
    u = [Q(0)]+[Q(q()) for _ in range(6)]; v = [Q(0)]+[Q(q()) for _ in range(6)]; su = [Q(0)]+u; sv = [Q(0)]+v; BB = lambda f, g: pair(g, f)
    assert tiny(BB(J(u), v)-BB(u, J(v))) and tiny(BB(u, sv)-BB(u, v)+BB(su, v)) and tiny(BB(J(u), sv)-BB(J(u), v)+BB(su, J(v))+BB(J(u), J(v)))
    xi, th, k3, k4 = [Q(q()+Fr(1, 7)) for _ in range(4)]; nu, x, k = opening(xi, th, k3, k4, Q(1)); n2, n3, n4, n5 = nu[1:]
    for j in (1, 2, 3, 4):
        f = mon(j); assert tiny(ap(n5, J(f))-ap(n4, f)) and tiny(ap(n5, T(f, xi))-th*ap(n4, f))
        if j < 4: assert tiny(ap(n4, J(f))-k4*ap(n4, f)-ap(n3, f)) and tiny(ap(n4, T(f, x[3]))-(th-1)*ap(n3, f))
        if j < 3: assert tiny(ap(n3, J(f))-k3*ap(n3, f)-ap(n2, f))
    assert tiny(ap(n2, J(mon(1)))-k[1]*n2[1]) and tiny(ap(n2, T(mon(1), x[1])))
print('identities for the pairing (Section 4) and for the opening (Section 3): 50 random rational instances')
