"""Test of claim (C): for every rooted tree t of order q, the elementary weight phi_t(n) of the midpoint value y_n
(Euler start, n steps of size 1/n) is, on even n >= 2, a polynomial in 1/n^2 of degree <= floor((q-1)/2), and on odd
n >= 1 a polynomial in 1/n^2 of degree <= floor(q/2), with value 1/gamma(t) at 0. (The odd bound is the one needed
for order 2r-1 from the odd steps 1, 3, ..., 2r-1; the first version tested floor((q-1)/2) for odd n too, which
fails already at q = 2: phi(n) = (1 - 1/n^2)/2.) Exact: fit the polynomial through the first deg+1 admissible n and check it on NEXTRA more n.
Usage: python3 poly_claim.py QMAX NEXTRA"""
import sys, skel
from fractions import Fraction as Fr
qmax = int(sys.argv[1]); nextra = int(sys.argv[2])
T = skel.trees_upto(qmax)


def weights(n):
    """elementary weights of y_n for all trees: y_n = y0 + sum_j beta_j k_j over the chain stages."""
    if n == 1:
        A = [[Fr(0)]]; b = [Fr(1)]
    else:
        A, _ = skel.build_A([('mid', Fr(1, n), n - 1)])
        s = len(A)
        # y_n = y_(n-2) + 2H k_(n-1): row of y_n from chain_rows with m = n
        r = skel.chain_rows('mid', Fr(1, n), n)[-1]
        b = [Fr(0)] * s
        for off, v in r.items():
            b[0 if off == 0 else off] += v
    s = len(A)
    APhi = {}; out = []
    for t, (o, ch, g) in enumerate(T):
        v = [Fr(1)] * s
        for c in ch:
            v = [x * y for x, y in zip(v, APhi[c])]
        APhi[t] = [sum((A[i][j] * v[j] for j in range(i)), Fr(0)) for i in range(s)]
        out.append(sum(bi * vi for bi, vi in zip(b, v)))
    return out


def lagrange_eval(xs, ys, x):
    tot = Fr(0)
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        term = yi
        for j, xj in enumerate(xs):
            if j != i:
                term *= (x - xj) / (xi - xj)
        tot += term
    return tot


for parity, first in (('odd', 1), ('even', 2)):
    degf = (lambda o: (o - 1) // 2) if parity == 'even' else (lambda o: o // 2)
    maxdeg = degf(qmax)
    ns = [first + 2 * k for k in range(maxdeg + 1 + nextra)]
    W = {n: weights(n) for n in ns}
    bad = []
    for t, (o, ch, g) in enumerate(T):
        d = degf(o)
        xs = [Fr(1, n * n) for n in ns[:d + 1]]
        ys = [W[n][t] for n in ns[:d + 1]]
        for n in ns[d + 1:]:
            if lagrange_eval(xs, ys, Fr(1, n * n)) != W[n][t]:
                bad.append((o, t, n)); break
        # limit value must be 1/gamma
        if lagrange_eval(xs, ys, Fr(0)) != Fr(1, g):
            bad.append((o, t, 'limit'))
    print(f'{parity} n = {ns}: trees of order <= {qmax}: {len(T)}; violations of (C): {len(bad)}', bad[:5])
