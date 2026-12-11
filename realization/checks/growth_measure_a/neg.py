"""Negative controls for realize.py: (a) add 1 to the top moment nu(t^h) of one stage of order h >= 2;
(b) replace the node of one stage of order >= 2 by a fresh value. Either should make the realization fail at that
stage (alpha or sigma missing) or change the counts.

usage: python3 neg.py play.json outprefix
"""
import sys
import json

d = json.load(open(sys.argv[1]))
pre = sys.argv[2]
P = d["P"]
ms = [i for i, mv in enumerate(d["moves"]) if 2 <= mv["h"] < d["k"]]
m = ms[len(ms) // 2]
a = json.loads(json.dumps(d))
h = a["moves"][m]["h"]
a["moves"][m]["nus"][str(h)][h] = (a["moves"][m]["nus"][str(h)][h] + 1) % P
json.dump(a, open(pre + "_nu.json", "w"))
b = json.loads(json.dumps(d))
b["moves"][m]["x"] = 123456789
json.dump(b, open(pre + "_x.json", "w"))
print("perturbed stage", m + 1, "of order", h)
