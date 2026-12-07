"""Extrapolated methods of orders 3 to 16, exact modulo the prime 2^31-1 (weights by Lagrange interpolation in h or h^2).  python3 test_extrap.py"""
from lib import *
import sys
P = 2**31-1; inv = lambda a: pow(a % P, -1, P)
def chain(kind, m):
    h = inv(m); H = h*inv(2) % P
    if kind == 'midpoint': return [[h if j < i else H if j == i else 0 for j in range(m)] for i in range(m)], [h]*m
    if kind == 'implicit Euler': return [[h if j <= i else 0 for j in range(m)] for i in range(m)], [h]*m
    if kind == 'explicit Euler': return [[h if j < i else 0 for j in range(m)] for i in range(m)], [h]*m
    if kind == 'trapezoidal': return [[0 if i == 0 or j > i else H if j in (0, i) else h for j in range(m+1)] for i in range(m+1)], [H] + [h]*(m-1) + [H]
    assert 0
def extrap(kinds, steps, e):
    """kinds: one kind per entry of steps; h^e is the first error power and the step of the powers"""
    A, b = [], []; x = [pow(inv(m), e, P) for m in steps]; N = sum(len(chain(k, m)[1]) for k, m in zip(kinds, steps))
    for l, (k, m) in enumerate(zip(kinds, steps)):
        w = 1
        for i, y in enumerate(x):
            if i != l: w = w*y % P*inv(y - x[l]) % P
        B, be = chain(k, m); o = len(A); A += [[0]*o + r + [0]*(N-o-len(r)) for r in B]; b += [w*t % P for t in be]
    return A, [sum(r) % P for r in A], b
if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    for q in range(2, pmax//2+1):
        for kind in ('midpoint', 'trapezoidal'): check('extrapolated ' + kind, *extrap([kind]*q, range(1, q+1), 2), 2*q, P)
    for p in range(3, min(pmax, 14)+1):
        for kind in ('implicit Euler', 'explicit Euler'): check('extrapolated ' + kind, *extrap([kind]*p, range(1, p+1), 1), p, P)
    print('all assertions hold')
