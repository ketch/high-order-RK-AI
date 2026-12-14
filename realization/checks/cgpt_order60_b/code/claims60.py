"""Checks of the README's side statements on the stage data (counts, nodes, ranks), and a summary of
the preparation certificates.  Ranks of exact rows are computed over Q [X]; ranks that involve
preparation rows (defined implicitly) are computed modulo the selection prime 1000000007: full rank
modulo a prime implies full rank over Q [X].   Usage: python3 claims60.py data60.json"""
import json
import sys

from flint import fmpq as Q, fmpq_mat as Mat

from verify60 import St, realize
from verify_gen import ModP
from ringla import rmat

D = json.load(open(sys.argv[1]))
lo, up, co = St(D['lower']), St(D['upper']), St(D['correction'])
R = ModP(1000000007)
Fl = realize(R, lo, 13, 7, dict(D['lower_block']), None)[0]
Fu = realize(R, up, 28, 15, dict(D['upper_block']), None)[0]
Fc = realize(R, co, 29, 0, None, {'sources': D['chain_sources'], 'rep': [{D['bottom']: R.one}], 'chain': D['chain']})[0]


def rank_q(S, upto, deg, vmin=0):
    rows = [S.f[i][:deg + 1] for i in range(upto) if S.k[i] >= deg and S.v[i] >= vmin]
    assert all(r is not None for r in rows)
    return Mat(rows).rank() if rows else 0


def rank_p(S, F, upto, deg, vmin=0):
    rows = [F[i][:deg + 1] for i in range(upto) if S.k[i] >= deg and S.v[i] >= vmin]
    return rmat(R, rows).rank()


print('lower: stages', lo.n, '; seed rows incl. origin: 15, nodes', [str(x) for x in lo.x[:15]])
print('  first 11 stages: rank over Q on P_5 / P_6 of rows of degree >= 5 / >= 6:', rank_q(lo, 11, 5), rank_q(lo, 11, 6))
print('  first 41 stages: rank over Q on P_13 (degree >= 13, v >= 7):', rank_q(lo, 41, 13, 7))
print('  kinds 41..48:', lo.kind[41:], 'nodes', [str(x) for x in lo.x[41:]])
print('  all 49: rank mod p on P_13 of rows of degree >= 13 =', rank_p(lo, Fl, 49, 13), '(14 = full: dense order 14)')
print('  stages with v >= 15:', [(i, str(lo.x[i]), lo.v[i]) for i in range(lo.n) if lo.v[i] >= 15])
print('upper: stages', up.n, '; 49..60 are six layers; rank over Q on P_28 (degree >= 28, v >= 15) after 152 rows:',
      rank_q(up, 152, 28, 15))
print('  kinds 152..165:', up.kind[152:], 'nodes', [str(x) for x in up.x[152:]])
print('  all 166: rank mod p on P_28 of rows of degree >= 28 =', rank_p(up, Fu, 166, 28), '(29 = full: dense order 29)')
print('  stages with v >= 30:', [(i, str(up.x[i]), up.v[i]) for i in range(up.n) if up.v[i] >= 30])
print('  smallest valuation bound of the upper stages 49..165:', min(up.v[49:]))
print('correction: stages', co.n, '; after the 152-row prefix: rank over Q on P_28 of rows of degree >= 28 =',
      rank_q(co, 152, 28), '(codimension', 29 - rank_q(co, 152, 28), ')')
print('  kinds 152..166:', co.kind[152:])
print('  nodes 152..166:', [str(x) for x in co.x[152:]])
print('  degrees 159..166:', co.k[159:])
print('  all 167: rank mod p on P_29 of rows of degree >= 29 =', rank_p(co, Fc, 167, 29), '(30 = full)')
print('pool (23):', D['pool'])
for part in ('lower', 'upper', 'correction'):
    for c in D['certificates'][part]:
        print('certificate', part, c)
