"""For a result json (search.py), list each stage: node class, order, and the levels at which it was useful
(the levels j where it enlarged M_j when it was added), and the dims u_j after each move.
usage: python analyze.py res.json"""
import sys
import json
import numpy as np
from linalg import rank

d = json.load(open(sys.argv[1]))
k, NU, h, nodes = d["k"], np.array(d["NU"], dtype=np.int64), d["orders"], d["nodes"]
cls = {}
lab = []
for y in nodes:
    if y not in cls:
        cls[y] = len(cls)
    lab.append(cls[y])
n = len(h)
rk = [[0] * (k + 1)]
for s in range(n):
    rk.append([rank(NU[[t for t in range(s + 1) if h[t] >= j], :j + 1].copy()) if any(h[t] >= j for t in range(s + 1)) else 0
               for j in range(k + 1)])
moves = [m for m in d["log"] if m[0] == "chain"]
mi = []
for m in moves:
    mi += [f"{m[5]}{m[2]}"] * m[2]
print(f"k {k} stages {n} d {d['d']}")
print("stage node order useful-levels  move")
for s in range(n):
    lv = [j for j in range(k + 1) if rk[s + 1][j] > rk[s][j]]
    iv = f"[{lv[0]},{lv[-1]}]" if lv else "-"
    gaps = "" if not lv or len(lv) == lv[-1] - lv[0] + 1 else " (gaps)"
    print(f"{s+1:3d} {lab[s]:3d} {h[s]:3d}  {iv}{gaps} n={len(lv)}  {mi[s-1] if s else 'start'}")
