"""Exact check of the functionals of the terminal chain (hypotheses H1, H2 of Theorem E).

rho = signed row of correction stage 125 (one-based).  Checked over Q:
  f_125 = eta on P_25, with eta(t^j) = d^{-j} int_0^1 pi(1-s) s^j ds, pi = prod over the 20 pool nodes;
  for i = 125..121: degree 25 and m-combination = (row i-1, weight 1), and
  f_{i-1} = eta * prod_{u=i}^{125} (t - x_u) on P_{k_{i-1}} (the full stored moment row);
  row 120 has degree 24.
With Lemma A (linear form) this gives r_i (C - x_i) = r_{i-1}, so rho prod_{u>=i}(C - x_u) = r_{i-1}:
rho C^j lies in the span of r_125..r_{125-j}, which have order 25 for j <= 4 and order >= 24 for j = 5.

Usage: python3 chaincheck.py predictor.json correction.json
"""
import json
import sys

from flint import fmpq as Q

from engine import eta_moments
from verify import Stages, tmul

pj = json.load(open(sys.argv[1]))
cj = json.load(open(sys.argv[2]))
C = Stages(cj['stages'])
pool = [Q(x) for x in pj['pool']]
d, e, chain = Q(cj['scale']), cj['degree'], cj['chain']
assert d == Q(23, 25) and e == 24 and chain == 5 and len(pool) == 20 and pool[0] == 0
eta = eta_moments(pool, d, e + chain)
# independent recomputation of eta: expand pi(1-s) by direct polynomial multiplication
W = [Q(1)]
for x in pool:            # multiply by (1 - s - x)
    new = [Q(0)] * (len(W) + 1)
    for j, w in enumerate(W):
        new[j] += w * (1 - x)
        new[j + 1] -= w
    W = new
eta2 = [sum((w / (i + j + 1) for j, w in enumerate(W)), Q(0)) / d ** i for i in range(e + chain + 1)]
assert eta == eta2
end = 124                 # zero-based
expected = eta
for i in range(end, end - chain - 1, -1):
    k = C.k[i]
    assert C.f[i] == expected[:k + 1], i
    if i > end - chain:
        assert k == e + 1 and C.m[i] == [(i - 1, Q(1))], i
        expected = tmul(expected, C.x[i])
assert C.k[end - chain] == e
print('chain rows 120..125 (one-based): degrees', [C.k[i] for i in range(end - chain, end + 1)],
      '; functionals eta * prod (t - x_u) and unit m-combinations hold exactly over Q [X]')
