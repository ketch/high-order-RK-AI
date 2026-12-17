"""p-adic lifting of F_p-rational solutions of the middle system (5 equations E2, E3, M1..M3 in v6, v8, a, v10, d,
middle_flint.py) by Newton's method modulo p^(2^k), and rational reconstruction of symmetric functions of chosen
subsets of the lifted solutions (to detect factors of small degree over Q).
python3 padic.py PRIME OUT_FILE NSTEPS"""
import sys, pickle
from fractions import Fraction as Fr
import flint
from middle_flint import *
import msparse, exact_halves as H, fields
from point1 import left_x, full_point
def system():
    B = build()
    E2, _ = strip(B['E2'], [2]); E3, _ = strip(B['E3'], [3])
    cs = B['f5'][1:]; g = cs[0]
    for c in cs[1:]: g = g.gcd(c)
    cs = [c/g for c in cs]
    from math import factorial
    fc = [zero]+[cs[k-1]*a**(5-k) for k in range(1, 6)]
    JFc = [zero]+[fc[k]*flint.fmpq(1, k+1) for k in range(len(fc))]
    beta = lambda i, j: flint.fmpq(factorial(i)*factorial(j), factorial(i+j+1))
    def pr(gc, coeffs):
        r = zero
        for i, gi in enumerate(gc):
            for j, fj in enumerate(coeffs): r = r+gi*fj*beta(i, j)
        return r
    q = [zero, -d, one]; q2 = pmul(q, q); sq2 = [zero]+q2; w1 = [zero, zero, zero, 10*d**2, -15*d, 6*one]
    return [E2, E3]+[pr(w, JFc) for w in (q2, sq2, w1)]
def intpoly(e):
    """integer terms of a constant multiple of e"""
    import math
    tl = list(e.terms()); den = 1
    for mon, c in tl: den = den*int(c.q)//math.gcd(den, int(c.q))
    return [(mon, int(c.p)*(den//int(c.q))) for mon, c in tl]
def dterms(terms, i):
    """derivative of an integer term list with respect to variable i"""
    out = []
    for mon, c in terms:
        if mon[i]:
            mm = list(mon); mm[i] -= 1; out.append((tuple(mm), c*mon[i]))
    return out
def ev(terms, x, m):
    r = 0
    for mon, c in terms:
        t = c
        for xi, k in zip(x, mon):
            if k: t = t*pow(xi, k, m) % m
        r = (r+t) % m
    return r
def jac(dterms, x, m): return [[ev(t, x, m) for t in row] for row in dterms]
def solve_mod(Mx, b, m):
    n = len(b); A = [row[:]+[b[i]] for i, row in enumerate(Mx)]
    for c in range(n):
        k = next(i for i in range(c, n) if A[i][c] % m and __import__('math').gcd(A[i][c], m) == 1)
        A[c], A[k] = A[k], A[c]; inv = pow(A[c][c], -1, m)
        A[c] = [v*inv % m for v in A[c]]
        for i in range(n):
            if i != c and A[i][c]:
                f = A[i][c]; A[i] = [(u-f*v) % m for u, v in zip(A[i], A[c])]
    return [A[i][n] for i in range(n)]
def lift(sys_terms, dterms, x, p, nsteps):
    m = p
    for _ in range(nsteps):
        m = m*m
        f = [ev(t, x, m) for t in sys_terms]; J = jac(dterms, x, m)
        dx = solve_mod(J, f, m); x = [(xi-di) % m for xi, di in zip(x, dx)]
    assert all(ev(t, x, m) == 0 for t in sys_terms)
    return x, m
def ratrec(u, m):
    """rational reconstruction of u mod m with |num|, den <= sqrt(m/2)"""
    import math
    r0, r1, s0, s1 = m, u % m, 0, 1
    B = math.isqrt(m//2)
    while r1 > B: q = r0//r1; r0, r1, s0, s1 = r1, r0-q*r1, s1, s0-q*s1
    if s1 == 0 or abs(s1) > B: return None
    return Fr(int(r1), int(s1))
