"""Claim (B), predictor: own test of the exact 26-stage predictor modulo primes [M]: spans of forests, all trees through order 10, dense rows and marks.
The field polynomial has a root modulo the chosen primes, so each test is a necessary condition for the exact identities. usage: pred21.py PREDICTOR.json"""
import sys, json
from fractions import Fraction as F
from flint import nmod_poly, fmpz_poly
f8 = [21904, 0, -42784, 0, 25816, 0, -5880, 0, 441]; print('field polynomial irreducible over Q:', [(g.degree(), e) for g, e in fmpz_poly(f8).factor()[1]]); AA, BB = json.load(open(sys.argv[1]))
ratios = [F(304823048393590868188211, 10**24), F(24809986290903856787429, 25*10**22), F(276339330160250703014761, 10**24)]
from flint import fmpz
def span_add(basis, vecs, p):
    for v in vecs:
        v = [x % p for x in v]
        for piv, b in basis:
            if v[piv]: q = v[piv]; v = [(x-q*y) % p for x, y in zip(v, b)]
        j = next((j for j, x in enumerate(v) if x), None)
        if j is not None: i = pow(v[j], -1, p); basis.append((j, [x*i % p for x in v]))
p = 2**61+20; done = 0
while done < 3:
    p += 1
    if not fmpz(p).is_prime(): continue
    rts = [(-int(g[0])*pow(int(g[1]), -1, p)) % p for g, e in nmod_poly([x % p for x in f8], p).factor()[1] if g.degree() == 1]
    if not rts: continue
    th = rts[0]; r = lambda s: F(s).numerator*pow(F(s).denominator, -1, p) % p; ev = lambda l: sum(r(s)*pow(th, i, p) for i, s in enumerate(l)) % p
    A = [[ev(x) for x in row] for row in AA]; B = [[ev(x) for x in row] for row in BB]; n = len(A); A = [row+[0]*(n-len(row)) for row in A]; c = [sum(x) % p for x in A]; tri = all(A[i][j] == 0 for i in range(n) for j in range(i, n))
    marks = {15: 1, 23: r(ratios[0]), 24: r(ratios[1]), 25: r(ratios[2])}; ok_nodes = all(c[s] == x for s, x in marks.items()); S = {1: [c+[1]]}; bad = []; mul = lambda M, v: [sum(a*b for a, b in zip(row, v) if a) % p for row in M]
    def test(k, V):                                    # (u, kappa) in S_k: dense rows: B_d u = kappa (d = k), else 0; marks: (A u)_s = kappa x^(k+1)/(k+1)
        for v in V:
            if any((t-(v[-1] if d == k else 0)) % p for d, t in enumerate(mul(B, v[:-1]))): bad.append(('dense', k))
            if any((sum(a*b for a, b in zip(A[s], v))-v[-1]*pow(x, k+1, p)*pow(k+1, -1, p)) % p for s, x in marks.items()): bad.append(('marks', k))
    test(0, [[1]*n+[1]]); dims = []
    for k in range(1, 11):
        if k > 1:
            bs = []; span_add(bs, [mul(A, v[:-1])+[v[-1]*pow(k, -1, p) % p] for v in S[k-1]], p)
            for j in range(1, k//2+1): span_add(bs, [[a*b % p for a, b in zip(u, v)] for u in S[k-j] for v in S[j]], p)
            S[k] = [b for _, b in bs]
        dims.append(len(S[k])); nb = len(bad)
        test(k, S[k])
        if k == 9: good9 = not bad
    print('prime', p, 'strictly lower triangular', tri, 'nodes of the marks', ok_nodes, 'dim S_1..S_10', dims, '| all trees, forests with <= 9 vertices (order <= 10): dense rows and marks exact:', good9, '| 10 vertices (control, must fail):', sorted(set(bad))); done += 1
