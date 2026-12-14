"""Exact checks of the side statements of the README about the stage data (ranks, counts, nodes).

Usage: python3 claims.py predictor.json correction.json
"""
import json
import sys

from flint import fmpq as Q, fmpq_mat as Mat

P = json.load(open(sys.argv[1]))
C = json.load(open(sys.argv[2]))['stages']
S = P['stages']


def rank(rows):
    return Mat(rows).rank() if rows else 0


def span_rank(stages, upto, deg, vmin):
    rows = [[Q(t) for t in s['f'][:deg + 1]] for s in stages[:upto] if s['k'] >= deg and s['v'] >= vmin]
    return rank(rows)


print('predictor stages', len(S), '; seed stages incl. origin', 8)
print('after 33 rows: rank on P_10 of rows of degree >= 10 =', span_rank(S, 33, 10, 0), '(11 means dense order 11 by Lemma B)')
print('after 32 rows: rank on P_10 =', span_rank(S, 32, 10, 0))
print('before stage 115 (first 114 rows), valuation >= 12: rank on P_22 of rows of degree >= 22 =',
      span_rank(S, 114, 22, 12), '; on P_23 of rows of degree >= 23 =', span_rank(S, 114, 23, 12))
print('all 124 rows: rank on P_23 of rows of degree >= 23 =', span_rank(S, 124, 23, 0), '(24 means dense order 24)')
ev = [(i, s['x'], s['k'], s['v']) for i, s in enumerate(S) if s['v'] >= 25]
print('stages with valuation bound >= 25 (zero-based, node, degree, v):', ev)
print('correction stages', len(C))
print('correction rows 120..125 (one-based) degrees:', [C[i]['k'] for i in range(119, 125)])
print('correction: rank on P_24 of rows of degree >= 24, rows 1..125 and 1..128:',
      span_rank(C, 125, 24, 0), span_rank(C, 128, 24, 0))
print('pool nodes:', P['pool'])
