"""Explicit methods built exactly over prime fields, as data for core.analyze."""
import numpy as np, random

def padd(P, f, g):
    n = max(len(f), len(g)); f = f+[0]*(n-len(f)); g = g+[0]*(n-len(g)); return [(a+b) % P for a, b in zip(f, g)]
def pmul(P, f, g):
    r = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = (r[i+j]+a*b) % P
    return r
def trim(f):
    while f and f[-1] == 0: f = f[:-1]
    return f
def pmod(P, f, g):
    f = trim(list(f)); iv = pow(g[-1], -1, P)
    while len(f) >= len(g):
        q = f[-1]*iv % P; s = len(f)-len(g)
        for i, a in enumerate(g): f[s+i] = (f[s+i]-q*a) % P
        f = trim(f)
    return f
def peval(P, f, x):
    r = 0
    for a in reversed(f): r = (r*x+a) % P
    return r
def pgcd(P, f, g):
    while g: f, g = g, pmod(P, f, g)
    return f
def ppow(P, f, e, g):
    r = [1]
    while e:
        if e & 1: r = pmod(P, pmul(P, r, f), g)
        f = pmod(P, pmul(P, f, f), g); e >>= 1
    return r
def splits(P, f):
    d = ppow(P, [0, 1], P, f); d = trim(padd(P, d, [0, P-1])); return d == []
def roots(P, f, rng):
    f = trim(f)
    if len(f) <= 1: return []
    if len(f) == 2: return [(-f[0]*pow(f[1], -1, P)) % P]
    while True:
        g = ppow(P, [rng.randrange(P), 1], (P-1)//2, f); g = trim(padd(P, g, [P-1]))
        g = pgcd(P, f, g) if g else f
        if 1 < len(g) < len(f): break
    # quotient
    q = []; r = list(f); iv = pow(g[-1], -1, P)
    qq = [0]*(len(f)-len(g)+1)
    while len(r) >= len(g) and r:
        t = r[-1]*iv % P; s = len(r)-len(g); qq[s] = t
        for i, a in enumerate(g): r[s+i] = (r[s+i]-t*a) % P
        r = trim(r)
    assert r == []
    return roots(P, g, rng)+roots(P, qq, rng)

def isprime(n):
    if n < 2: return False
    i = 2
    while i*i <= n:
        if n % i == 0: return False
        i += 1
    return True

def orth(P, s, a, b):
    """monic polynomial of degree s orthogonal to degree < s for the weight t^a (1-t)^b on [0,1], coefficients mod P"""
    from fractions import Fraction as Q
    from math import factorial as f
    mom = lambda m: Q(f(m+a)*f(b), f(m+a+b+1))
    M = [[mom(i+j) for j in range(s)]+[-mom(i+s)] for i in range(s)]
    for i in range(s):
        pv = next(r for r in range(i, s) if M[r][i] != 0); M[i], M[pv] = M[pv], M[i]
        M[i] = [x/M[i][i] for x in M[i]]
        for r in range(s):
            if r != i and M[r][i] != 0: M[r] = [x-M[r][i]*y for x, y in zip(M[r], M[i])]
    c = [M[i][s] for i in range(s)]+[Q(1)]
    return [int(x.numerator*pow(x.denominator, -1, P) % P) for x in c]

def intweights(P, nodes, x):
    """weights w_i with sum w_i f(nodes_i) = int_0^x f for deg f < len(nodes)"""
    out = []
    for i, ni in enumerate(nodes):
        L = [1]
        for j, nj in enumerate(nodes):
            if j != i: L = pmul(P, L, [(-nj*pow(ni-nj, -1, P)) % P, pow(ni-nj, -1, P)])
        F = [0]+[a*pow(k+1, -1, P) % P for k, a in enumerate(L)]
        out.append(peval(P, F, x))
    return out

def extrapolation(P, p, steps=None):
    """explicit Euler extrapolation of order p, first stage shared"""
    steps = steps or list(range(1, p+1)); assert len(steps) == p
    n = 1+sum(m-1 for m in steps); A = np.zeros((n, n), dtype=np.int64); b = np.zeros(n, dtype=np.int64); pos = 1
    for m in steps:
        g = 1
        for l in steps:
            if l != m: g = g*m % P*pow(m-l, -1, P) % P
        im = pow(m, -1, P); st = [0]+list(range(pos, pos+m-1)); pos += m-1
        for i in range(1, m):
            for j in range(i): A[st[i], st[j]] = im
        for j in st: b[j] = (b[j]+g*im) % P
    assert pos == n
    return A % P, A.sum(1) % P, np.ones(n, dtype=np.int64), b

def picard(P, blocks, last=None):
    """blocks: lists of nonzero nodes.  Stages of block l integrate the interpolant on {0} and block l-1 (block 0 = stage 1)"""
    off = [None]; pos = 1; c = [0]
    for B in blocks: off.append(list(range(pos, pos+len(B)))); pos += len(B); c += list(B)
    n = pos; A = np.zeros((n, n), dtype=np.int64)
    prev = [0]; pn = [0]
    for B, idx in zip(blocks, off[1:]):
        for x, i in zip(B, idx):
            for j, w in zip(prev, intweights(P, pn, x)): A[i, j] = w
        prev = [0]+idx; pn = [0]+list(B)
    b = np.zeros(n, dtype=np.int64)
    for j, w in zip(prev, intweights(P, pn, 1)): b[j] = w
    c = np.array(c, dtype=np.int64) % P; assert ((A.sum(1)-c) % P == 0).all()
    return A, c, np.ones(n, dtype=np.int64), b

def quad_nodes(kind, s, rng, start=2**24):
    """prime P and s nonzero nodes that with 0 form a Radau (order 2s+1) or Lobatto (order 2s, contains 1) formula"""
    P = start+rng.randrange(2**23)
    while True:
        P += 1
        if not isprime(P): continue
        f = orth(P, s, 1, 0) if kind == 'radau' else orth(P, s-1, 1, 1)
        if splits(P, f): break
    r = sorted(roots(P, f, rng)); assert all(peval(P, f, x) == 0 for x in r)
    if kind == 'lobatto': r = r+[1]
    assert len(set(r)) == s
    return P, r
