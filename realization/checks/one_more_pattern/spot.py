"""Spot checks (numerical, 60 digits) of NOTES.md: dimensions of F_k and hat-F_k, trees up to order 7, and the order 8 example (exact).   python3 spot.py"""
import itertools, sympy as sp, mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps = 60; R = '../../../'
def load(fn):
    a, b = {}, {}
    for l in open(R+fn):
        w = l.split()
        if w and w[0] in 'ab' and len(w[0]) == 1: v = Fr(w[-1]); v = mp.mpf(v.numerator)/v.denominator; (a if w[0] == 'a' else b)[tuple(int(q)-1 for q in w[1:-1])] = v
    n = 1+max(i for i, _ in a); return [[a.get((i, j), mp.mpf(0)) for j in range(n)] for i in range(n)], [b.get((i,), mp.mpf(0)) for i in range(n)]
def dims(A, b, p, dual):
    """dim F_k, k = 1..p-1, with F_k spanned by A F_{k-1}, C F_{k-1}, F_{k-1} and mu_k z; dual: the same for the reflected tableau"""
    n = len(b); c = [mp.fsum(r) for r in A]
    if dual: A, c, z = [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [1-x for x in reversed(c)], b[::-1]
    else: z = [mp.mpf(1)]*n
    # mu_1 z is included: for the reflected tableau it vanishes only if D(1) holds
    basis, out, acc, rej = [], [], mp.inf, mp.mpf(0); new = []
    mvv = lambda v: [mp.fsum(a*x for a, x in zip(r, v)) for r in A]; cv = lambda v: [a*x for a, x in zip(c, v)]; pw = z; todo = []
    for k in range(1, p):
        q = cv(pw); todo = [f(v) for v in new for f in (mvv, cv)]+[[x-y/k for x, y in zip(mvv(pw), q)]]; pw = q; new = []
        for v in todo:
            s = mp.norm(v)
            if s < mp.mpf(10)**(-TOL): rej = max(rej, s); continue
            v = [x/s for x in v]; r = v
            for _ in range(2):
                for e in basis: d = mp.fdot(e, r); r = [x-d*y for x, y in zip(r, e)]
            s = mp.norm(r)
            if s < mp.mpf(10)**(-TOL): rej = max(rej, s); continue
            acc = min(acc, s); basis.append([x/s for x in r]); new.append(basis[-1])
        out.append(len(basis))
    return out, 'accepted >= %s, rejected <= %s' % (mp.nstr(acc, 2), mp.nstr(rej, 2))
TOL = 24
S = [('Khashin (9,13)', 'data/khashin13_order9_refined_S1.txt', 9), ('typeA (9,13)', 'search/solutions/s13_p9_typeA_fixed_mp1500.txt', 9),
     ('rational (8,11)', 'realization/nonlinear/build/methods/order8_s11.txt', 8), ('cert13_s22', 'realization/checks/one_more_pattern/cert13_s22.txt', 13)]
for nm, fn, p in S:
    A, b = load(fn); print(nm, 'd', *dims(A, b, p, False)); print(nm, 'dh', *dims(A, b, p, True))
TOL = 14; A, b = load('search/solutions/s17_p11_zhang_rkresearch.txt'); print('Zhang (11,17) d', *dims(A, b, 11, False)); print('Zhang (11,17) dh', *dims(A, b, 11, True))
# rooted trees as sorted tuples of subtrees
T = {1: [()]}
def forests(n, mx):
    if n == 0: yield (); return
    for k in range(min(n, mx[0]), 0, -1):
        for i, t in enumerate(T[k]):
            if (k, i) <= mx:
                for f in forests(n-k, (k, i)): yield ((k, i),)+f
for n in range(2, 8): T[n] = [f for f in forests(n-1, (n-1, 10**9))]
print('numbers of trees', [len(T[n]) for n in range(1, 8)])
for nm in ('cert13_s22', 'cert14_s25'):
    A, b = load('realization/checks/one_more_pattern/%s.txt' % nm); n = len(b); phi = {}; fail = []
    for k in range(1, 8):
        for i, t in enumerate(T[k]):
            v, g = [mp.mpf(1)]*n, k
            for s in t: u = [mp.fdot(r, phi[s][0]) for r in A]; v = [x*y for x, y in zip(v, u)]; g *= phi[s][1]
            phi[k, i] = v, g; fail += [k]*(abs(mp.fdot(b, v)-mp.mpf(1)/g) > mp.mpf(10)**(-30))
    print(nm, 'trees that fail, by order:', {k: fail.count(k) for k in range(1, 8)})
t = sp.symbols('t'); al, be, p, q = sp.Rational(1, 2), sp.Rational(4, 5), sp.Rational(2, 5), sp.Rational(53, 44); u = t*(t-al)*(t-be); uh = (1-t)*(t-p)*(t-q); J = sp.integrate(sp.expand(u), t); I = lambda f: sp.integrate(sp.expand(f), (t, 0, 1))
print('order 8 example: <uh Ju> =', I(uh*J), ' y =', I(t*u*uh)/I(u*uh))
