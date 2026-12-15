"""Row sums of the decimal file against the exact nodes (from o100.py's JSON output), in arb.
Usage: python3 decrows.py DECIMALS NODES_JSON PREC"""
import json
import sys
from flint import arb, ctx, fmpq

ctx.prec = int(sys.argv[3])
nodes = [fmpq(t) for t in json.load(open(sys.argv[2]))["nodes"]]
c = [arb(0) for _ in nodes]
for line in open(sys.argv[1]):
    p = line.split()
    if p and p[0] == "a":
        c[int(p[1]) - 1] += arb(p[3])
worst = max((abs(ci - arb(x)) for ci, x in zip(c, nodes)), key=lambda t: t.upper())
print("decimal file: max |sum_j a_ij - c_i| over the 769 rows (c_i = exact node of my rebuild) =", worst.str(6))
