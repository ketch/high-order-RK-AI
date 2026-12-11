"""Rerun growth_measure/beam3.py unchanged and dump the best system's nodes, orders and functionals
(rows.System: c, h, NU), for realize.py.

usage: python3 rec_beam3.py ORIGDIR out.json  k B seed lam nrep pairs clo chi [their_out.json]
"""
import sys
import json
import runpy

orig, out = sys.argv[1], sys.argv[2]
sys.path.insert(0, orig)
sys.argv = ["beam3.py"] + sys.argv[3:]
g = runpy.run_path(orig + "/beam3.py", run_name="__main__")
best = g["best"]
import rows
moves = []
for s in range(len(best.c)):
    h = int(best.h[s])
    moves.append({"x": int(best.c[s]) % rows.P, "h": h, "nus": {str(h): [int(a) for a in best.NU[s]]}})
json.dump({"k": best.k, "P": rows.P, "nodes": [int(x) % rows.P for x in best.c], "orders": [int(o) for o in best.h],
           "d": best.d(), "moves": moves}, open(out, "w"))
