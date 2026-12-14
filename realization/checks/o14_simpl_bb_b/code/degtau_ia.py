"""Control for claims 4-5 on I-alpha (check B, own code): deg tau modulo a prime.

On the I-alpha source curve C(D, T) = 0 the verified identity tau U = H(D) C_T gives
tau = H C_T / U as a rational function.  For a generic constant lam, the points with tau = lam are
the common zeros of C and W_lam = lam U - H C_T that are not base points (common zeros of C, U and
H C_T, independent of lam); no such point lies over D = oo or T = oo for generic lam.  So
deg tau = number of moving roots of R_lam(D) = Res_T(C, W_lam), if their D values are distinct.
We compute R_lam for two lam by evaluation at points with full T-degrees and interpolation, and
count moving roots.  The claimed bound is deg tau <= 5214 (the round-5 bound was 11,700).

Usage: python3 degtau_ia.py IA_JSON IA_IDENTITY
"""
import json
import random
import re
import sys
import time

p = 2147483647


def parse_curve(s):
    """terms of an expanded polynomial in a, b written as 'k*a^i*b^j' (no parentheses)."""
    assert '(' not in s
    s = s.replace(' ', '').replace('-', '+-')
    terms = {}
    for t in s.split('+'):
        if not t:
            continue
        sign = 1
        if t.startswith('-'):
            sign, t = -1, t[1:]
        coef, i, j = 1, 0, 0
        for f in t.split('*'):
            if f.startswith('a'):
                i = int(f[2:]) if '^' in f else 1
            elif f.startswith('b'):
                j = int(f[2:]) if '^' in f else 1
            else:
                coef *= int(f)
        terms[(i, j)] = terms.get((i, j), 0) + sign * coef
    return terms


def horner(cs, x):
    v = 0
    for co in reversed(cs):
        v = (v * x + co) % p
    return v


def polymod(f, g):
    f = f[:]
    inv = pow(g[-1], -1, p)
    while len(f) >= len(g):
        q = f[-1] * inv % p
        sh = len(f) - len(g)
        for k in range(len(g)):
            f[sh + k] = (f[sh + k] - q * g[k]) % p
        f.pop()
        while f and f[-1] == 0:
            f.pop()
    return f


def res(f, g):
    """Resultant of f, g (ascending lists with nonzero leading coefficients) mod p."""
    m, n = len(f) - 1, len(g) - 1
    if n == 0:
        return pow(g[0], m, p)
    r = polymod(f, g)
    if not r:
        return 0
    k = len(r) - 1
    s = -1 if (m * n) % 2 else 1
    return s * pow(g[-1], m - k, p) * res(g, r) % p


def interp(xs, ys):
    n = len(xs)
    coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * pow(xs[i] - xs[i - j], -1, p) % p
    poly = [0]
    for i in range(n - 1, -1, -1):
        new = [0] * (len(poly) + 1)
        for k, v in enumerate(poly):
            new[k + 1] = (new[k + 1] + v) % p
            new[k] = (new[k] - xs[i] * v) % p
        new[0] = (new[0] + coef[i]) % p
        poly = new
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def pgcd(f, g):
    while g:
        f, g = g, polymod(f, g)
    inv = pow(f[-1], -1, p)
    return [x * inv % p for x in f]


def deriv(f):
    return [i * f[i] % p for i in range(1, len(f))] or [0]


def pdiv(f, g):
    f = f[:]
    q = [0] * (len(f) - len(g) + 1)
    inv = pow(g[-1], -1, p)
    while len(f) >= len(g):
        c = f[-1] * inv % p
        sh = len(f) - len(g)
        q[sh] = c
        for k in range(len(g)):
            f[sh + k] = (f[sh + k] - c * g[k]) % p
        f.pop()
    assert all(x == 0 for x in f)
    return q


def sqfree_deg(f):
    return len(f) - 1 - (len(pgcd(f, deriv(f))) - 1)


def main():
    t0 = time.time()
    Cs = json.load(open(sys.argv[1]))['curve']
    Ct = parse_curve(Cs)
    dD = max(i for i, j in Ct)
    dT = max(j for i, j in Ct)
    print('C bidegree (D, T):', dD, dT, 'terms', len(Ct))
    Crow = [[0] * (dD + 1) for _ in range(dT + 1)]  # Crow[j][i]: coefficient of D^i T^j
    for (i, j), co in Ct.items():
        Crow[j][i] = co % p
    CTrow = [[(j + 1) * x % p for x in Crow[j + 1]] for j in range(dT)]
    lines = open(sys.argv[2]).read().split('\n')
    lines = [l for l in lines if l.strip()]
    H = [int(x) % p for x in lines[0].split()]
    U = [[int(x) % p for x in l.split()] for l in lines[1:]]
    assert len(U) == dT  # deg_T U = 17
    dU = len(U[0]) - 1
    bound = (dT - 1) * dD + dT * max(dU, len(H) - 1 + dD)
    print('formal degree bound for R(D):', bound)
    random.seed(5214)
    lams = [random.randrange(2, p) for _ in range(2)]
    xs, Cv, Wv = [], [], {l: [] for l in lams}
    D0 = 1
    need = bound + 1 + 8
    while len(xs) < need:
        D0 += 1
        c = [horner(Crow[j], D0) for j in range(dT + 1)]
        if c[-1] == 0:
            continue
        u = [horner(U[j], D0) for j in range(dT)]
        ct = [horner(CTrow[j], D0) for j in range(dT)]
        h = horner(H, D0)
        ws = {}
        ok = True
        for l in lams:
            w = [(l * u[j] - h * ct[j]) % p for j in range(dT)]
            if w[-1] == 0:
                ok = False
            ws[l] = w
        if not ok:
            continue
        xs.append(D0)
        for l in lams:
            Wv[l].append(res(c, ws[l]))
    print('points', len(xs), 'time', round(time.time() - t0))
    Rs = []
    for l in lams:
        R = interp(xs[:bound + 1], Wv[l][:bound + 1])
        for x, y in zip(xs[bound + 1:], Wv[l][bound + 1:]):
            assert horner(R, x) == y, 'interpolation check failed'
        Rs.append(R)
        print(f'lam={l}: deg R = {len(R) - 1}, squarefree degree {sqfree_deg(R)}; time',
              round(time.time() - t0))
    g = pgcd(Rs[0], Rs[1])
    print('fixed part (gcd) degree', len(g) - 1, 'squarefree', sqfree_deg(g))
    for l, R in zip(lams, Rs):
        mov = pdiv(R, g)
        # remove any remaining multiplicity shared with g
        print(f'lam={l}: moving part degree with multiplicity {len(mov) - 1}; squarefree moving roots '
              f'{sqfree_deg(R) - sqfree_deg(g)}; gcd(moving, fixed) degree {len(pgcd(mov, g)) - 1}; '
              f'moving part squarefree degree {sqfree_deg(mov)}')
    print('claimed trace bound 5214; time', round(time.time() - t0))


if __name__ == '__main__':
    main()
