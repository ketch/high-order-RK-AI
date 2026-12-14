"""Row sums of the decimal tableau (ball arithmetic) compared with the nodes of check B's construction.

Usage: python3 rowsums.py predictor.json correction.json DECIMALS
"""
import json
import sys

from flint import arb, fmpq as Q, ctx

ctx.prec = 3000
P = json.load(open(sys.argv[1]))
C = json.load(open(sys.argv[2]))
pool = [Q(x) for x in P['pool']]
nodes = [Q(s['x']) for s in P['stages']]
marks = [i for i, s in enumerate(P['stages']) if s['v'] >= 25]
marknodes = [nodes[i] for i in marks]
nodes += [x for x in pool if x not in marknodes]
d = Q(C['scale'])
cx = [Q(s['x']) for s in C['stages']]
nodes += [1 - d * cx[127 - s] for s in range(128)]
sums = [arb(0) for _ in range(266)]
for line in open(sys.argv[3]):
    if line.startswith('a '):
        t = line.split()
        sums[int(t[1]) - 1] += arb(t[3])
bad = []
for i in range(266):
    diff = sums[i] - arb(int(nodes[i].p)) / arb(int(nodes[i].q))
    if abs(diff) > arb('1e-300'):
        bad.append(i + 1)
print('rows whose decimal row sum differs from the node of check B (by more than 1e-300):', bad)
