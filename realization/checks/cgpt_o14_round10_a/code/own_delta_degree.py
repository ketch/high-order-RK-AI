"""Own check (check A): the number of zeros of delta on the curve at finite k, counted with
multiplicity, equals deg_k Res_X(delta, C) (delta has constant leading coefficient -4 in X,
so no intersection escapes to X = infinity at finite k). Modulo primes [M].
Round 10 predicts: (sum of the listed positive delta orders at places with finite k) + 264.
Usage: python3 own_delta_degree.py curveq p
"""
import sys
import numpy as np
p = int(sys.argv[2])
vals = [int(x) % p for x in open(sys.argv[1]).read().split()]
C = np.array(vals, dtype=np.int64).reshape(325, 421)   # C[X-degree, k-degree]
inv = lambda a: pow(a % p, p - 2, p)
def powers(k, n):
    out = np.ones(n, dtype=np.int64)
    for i in range(1, n): out[i] = out[i-1] * k % p
    return out
def ev(k): return [int(x) for x in (C.dot(powers(k, 421)) % p)]
def trim(f):
    f = list(f)
    while f and f[-1] % p == 0: f.pop()
    return f
def pmod(f, g):
    f = trim(f); g = trim(g); li = inv(g[-1])
    while len(f) >= len(g):
        q = f[-1]*li % p; s = len(f) - len(g)
        for i, c in enumerate(g): f[s+i] = (f[s+i] - q*c) % p
        f = trim(f)
    return f
def res(g, f, n):
    g = trim(g); m = len(g) - 1
    r = pmod(f, g)
    if not r: return 0
    d = len(r) - 1; out = pow(g[-1], n - d, p)
    if d == 0: return out * pow(r[0], m, p) % p
    return out * (-1)**(m*d) * res(r, g, m) % p
def delta(k): return [(10*k) % p, (-15*k - 5) % p, (6*k + 9) % p, (-4) % p]
DEG = 3*420 + 324
xs = list(range(1, DEG + 12)); ys = [res(delta(k), ev(k), 324) for k in xs]
# Newton interpolation on the first DEG+1 points, check on the rest
n = DEG + 1; c = ys[:n]
for j in range(1, n):
    for i in range(n-1, j-1, -1):
        c[i] = (c[i] - c[i-1]) * inv(xs[i] - xs[i-j]) % p
poly = [0]
for i in range(n-1, -1, -1):
    new = [0]*(len(poly)+1)
    for t, a in enumerate(poly):
        new[t+1] = (new[t+1] + a) % p; new[t] = (new[t] - a*xs[i]) % p
    new[0] = (new[0] + c[i]) % p; poly = new
poly = trim(poly)
evalp = lambda f, x: sum(a*pow(x, i, p) for i, a in enumerate(f)) % p
assert all(evalp(poly, x) == y for x, y in zip(xs[n:], ys[n:]))
print('p', p, 'deg_k Res_X(delta, C) =', len(poly) - 1, '(bound', DEG, ')')
# Local intersection numbers I_P(C, delta) at the pure recurrence centres P = (K(X0), X0):
# B (15 values of X0, 6 places each with v(delta) = 1, expected 6) and C (8 values, 6 places each
# with v(delta) = 2, expected 12), provided no other place passes through P.
B15 = [[5, -6, 2], [50, -180, 225, -120, 24],
       [-5000, 32550, -95250, 164075, -183240, 137623, -69552, 22824, -4416, 384]]
C8 = [[1000, -6050, 15900, -23730, 22050, -13093, 4860, -1032, 96]]
def roots(f): return [x for x in range(p) if evalp([a % p for a in f], x) == 0]
def pgcd(f, g):
    f, g = trim(f), trim(g)
    while g: f, g = g, pmod(f, g)
    return f
def order_at(f, x0):
    o = 0; f = trim(f)
    while f and evalp(f, x0) == 0:
        q = [0]*(len(f)-1); acc = 0
        for i in range(len(f)-1, 0, -1):
            acc = (acc*x0 + f[i]) % p; q[i-1] = acc
        f = trim(q); o += 1
    return o
for name, polys, expect in [('Bpure', B15, 6), ('Cpure', C8, 12)]:
    for f in polys:
        for X0 in roots(f):
            den = (6*X0*X0 - 15*X0 + 10) % p
            k0 = (4*X0**3 - 9*X0**2 + 5*X0) * inv(den) % p
            g = pgcd(ev(k0), delta(k0))
            a = len(g) - 1
            gm = [c*inv(g[-1]) % p for c in g]
            tgt = [1]
            for _ in range(a): tgt = [((tgt[i-1] if i else 0) - X0*(tgt[i] if i < len(tgt) else 0)) % p for i in range(len(tgt)+1)]
            print(f'{name}: X0 = {X0}, k0 = {k0}, deg gcd(C(k0,X), delta(k0,X)) = {a}, gcd = (X - X0)^deg: {gm == tgt},'
                  f' order of Res at k0 = {order_at(poly, k0)}, expected {expect} if only the listed places pass through P')
