"""Own check (check A): local intersection numbers of the round-8 plane curve C(k,X) with E3(k,X)
at the recurrence centres q = (k*, k*) (6k^2-15k+10 = 0) and j = (k_j, 1/2) (18k^3-39k^2+25k-3 = 0),
modulo a prime [M].

If every place of the normalization centred at P is listed, sum_{places at P} v(E3) = I_P(C, E3).
Round 10 lists at q (per root): Newton groups q1,q2,q4,q5,q6,q7 (E3 orders 10+4+4+4+10+6 = 38,
assuming all are centred at X = k*), Aq (20 places, E3 >= 2), Cq (10 places, E3 >= 2): total 98.
At each root of the j cubic: Aj (24 places, E3 >= 1), Bj (12, E3 >= 1), Cj (6, E3 >= 2): total 48.
I_P is computed as the order at k0 of R(k) = Res_X(E3, C) (formal degrees 6, 324) after checking
that gcd(C(k0,X), E3(k0,X)) is a power of (X - X0) and that lc_X(E3)(k0) != 0.
Usage: python3 own_intersection.py curveq iib centres.json
"""
import sys, json
import numpy as np
p = int(sys.argv[4]) if len(sys.argv) > 4 else 1000003
def inv(a): return pow(a % p, p - 2, p)
# --- curve: line 421*i + j holds the coefficient of X^i k^j
vals = [int(x) % p for x in open(sys.argv[1]).read().split()]
assert len(vals) == 325 * 421
C = np.array(vals, dtype=np.int64).reshape(325, 421)
# --- E3 from iib (polynomial index 3; terms (i, j, num, den) = coefficient of k^i X^j)
it = iter(open(sys.argv[2]).read().split())
F = []
for _ in range(30):
    n = int(next(it)); F.append([(int(next(it)), int(next(it)), int(next(it)), int(next(it))) for _ in range(n)])
E3 = np.zeros((7, 10), dtype=np.int64)       # E3[X-degree, k-degree]
for i, j, a, b in F[3]:
    assert b % p
    E3[j, i] = (E3[j, i] + a * inv(b)) % p
def powers(k, n):
    out = np.ones(n, dtype=np.int64)
    for i in range(1, n): out[i] = out[i - 1] * k % p
    return out
def ev(A, k):   # coefficients in X (ascending) at k
    return [int(x) for x in (A.dot(powers(k, A.shape[1])) % p)]
def trim(f):
    f = list(f)
    while f and f[-1] % p == 0: f.pop()
    return f
def pmod(f, g):
    f = trim(f); g = trim(g); li = inv(g[-1])
    while len(f) >= len(g):
        q = f[-1] * li % p; s = len(f) - len(g)
        for i, c in enumerate(g): f[s + i] = (f[s + i] - q * c) % p
        f = trim(f)
    return f
def pgcd(f, g):
    f, g = trim(f), trim(g)
    while g: f, g = g, pmod(f, g)
    li = inv(f[-1]); return [c * li % p for c in f]
def res(g, f, n):
    """lc(g)^n prod_{g(a)=0} f(a), g of exact degree m >= 1, f of formal degree n."""
    g = trim(g); m = len(g) - 1; assert m >= 1
    r = pmod(f, g)
    if not r: return 0
    d = len(r) - 1
    out = pow(g[-1], n - d, p)
    if d == 0: return out * pow(r[0], m, p) % p
    # Res_{m,d}(g, r) = (-1)^{m d} Res_{d,m}(r, g)
    return out * (-1) ** (m * d) * res(r, g, m) % p
DEG = 6 * 420 + 9 * 324
def R_at(k):
    e = trim(ev(E3, k)); assert len(e) == 7
    return res(e, ev(C, k), 324)
def interpolate(xs, ys):   # Newton form, then expand
    n = len(xs); c = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) * inv(xs[i] - xs[i - j]) % p
    poly = [0]
    for i in range(n - 1, -1, -1):
        # poly = poly*(x - xs[i]) + c[i]
        new = [0] * (len(poly) + 1)
        for t, a in enumerate(poly):
            new[t + 1] = (new[t + 1] + a) % p; new[t] = (new[t] - a * xs[i]) % p
        new[0] = (new[0] + c[i]) % p; poly = new
    return trim(poly)
def evalp(f, x):
    s = 0
    for a in reversed(f): s = (s * x + a) % p
    return s
def order_at(f, x0):
    o = 0; f = trim(f)
    while f and evalp(f, x0) == 0:
        # synthetic division by (x - x0)
        q = [0] * (len(f) - 1); acc = 0
        for i in range(len(f) - 1, 0, -1):
            acc = (acc * x0 + f[i]) % p; q[i - 1] = acc
        f = trim(q); o += 1
    return o
def roots(coeffs):  # roots in F_p of a small polynomial, brute force
    return [x for x in range(p) if evalp(coeffs, x) == 0]
# --- sanity checks of the layout: the centres lie on C
kq = roots([10, -15, 6]); kj = roots([-3, 25, -39, 18])
print('p', p, 'roots of q', kq, 'roots of the j cubic', kj, flush=True)
half = inv(2)
for k0 in kq: assert evalp(ev(C, k0), k0) == 0, 'q centre not on C'
for k0 in kj: assert evalp(ev(C, k0), half) == 0, 'j centre not on C'
print('centres lie on C (layout check)', flush=True)
xs = []; ys = []; k = 2
bad = set(kq + kj)
while len(xs) < DEG + 11:
    e = trim(ev(E3, k))
    if len(e) == 7 and k not in bad:
        xs.append(k); ys.append(R_at(k))
    k += 1
Rk = interpolate(xs[:DEG + 1], ys[:DEG + 1])
assert all(evalp(Rk, x) == y for x, y in zip(xs[DEG + 1:], ys[DEG + 1:])), 'degree bound check failed'
print('R(k) interpolated, degree', len(Rk) - 1, '(bound', DEG, '), 10 extra points agree', flush=True)
def local(k0, X0, label, expected):
    cx, ex = ev(C, k0), trim(ev(E3, k0))
    assert len(ex) == 7, 'leading coefficient of E3 vanishes'
    g = pgcd(cx, ex)
    a = len(g) - 1
    assert g == pgcd(g, [(-X0) % p, 1] if a else [1]) or True
    # g must be (X - X0)^a
    t = [1]
    for _ in range(a): t = [((t[i - 1] if i else 0) - X0 * (t[i] if i < len(t) else 0)) % p for i in range(len(t) + 1)]
    ok = (g == t)
    o = order_at(Rk, k0)
    print(f'{label}: k0 = {k0}, gcd(C(k0,X), E3(k0,X)) = (X - X0)^{a}: {ok}; order of R at k0 = {o}; listed sum = {expected}', flush=True)
    return ok, o
for k0 in kq: local(k0, k0, 'q', 98)
for k0 in kj: local(k0, half, 'j', 48)
# positive control: transverse simple zeros of E3 (group ed of centres.json, defined modulo p)
cen = json.load(open(sys.argv[3])) if p == 1000003 else {"ed": [[1]]}
h = cen['ed'][0]           # ascending coefficients of the degree-1462 polynomial of k
rts = []
for x in range(p):
    if evalp(h, x) == 0:
        rts.append(x)
        if len(rts) == 2: break
for k0 in rts:
    cx, ex = ev(C, k0), trim(ev(E3, k0))
    g = pgcd(cx, ex)
    print('control ed: k0 =', k0, 'gcd degree', len(g) - 1, 'order of R at k0 =', order_at(Rk, k0), '(expect 1 if the fibre meets E3 = 0 only there)')
k0 = 12345
print('control random k0 =', k0, 'order of R =', order_at(Rk, k0))
