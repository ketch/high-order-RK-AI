"""print the best first parts per K (and second parts per e) from parts.json. python3 show_parts.py first K [n] | second e [n]"""
import json, sys
P = json.load(open("parts.json")); kind, k = sys.argv[1], sys.argv[2]; n = int(sys.argv[3]) if len(sys.argv) > 3 else 12
L = P[kind][k]
if kind == "first": L = sorted(L, key=lambda r: (not r["bounds_ok"], r["X1"], -r["surplus"]))
else: L = sorted(L, key=lambda r: (r["R0"], -(r["params"]-r["triples"])))
for r in L[:n]: print(r)
