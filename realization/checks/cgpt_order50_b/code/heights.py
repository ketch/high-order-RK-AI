"""Exact heights of the first predictor rows (Lemma A over Q), to explain where rational
reconstruction from 410 digits must fail.  A row whose entries have a common denominator q
can be recovered from the decimals only if q is well below 10^205 (one entry) or, using
lattice reduction over a row, below roughly 10^410.

Usage: python3 heights.py predictor.json NSTAGES
"""
import json
import sys

from verify import Stages, assemble
from math import lcm

recs = json.load(open(sys.argv[1]))['stages'][:int(sys.argv[2])]
A, r, z = assemble(Stages(recs), check_moments=False)
for i, row in enumerate(A):
    if not row:
        continue
    dens = [int(t.q) for t in row if t != 0]
    nums = [abs(int(t.p)) for t in row if t != 0]
    L = 1
    for q in dens:
        L = lcm(L, q)
    print(f'row {i + 1}: max digits of a denominator {max(len(str(q)) for q in dens)}, '
          f'of a numerator {max(len(str(p)) for p in nums)}, common denominator {len(str(L))} digits')
