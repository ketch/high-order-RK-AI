"""python3 coin.py NAME MARKS K: coinciding chain nodes and marks at the points of data/NAME.pool.jsonl (false branches, NOTES.md, Section 3); last column: number of points"""
import json, sys, collections
mk = [float(x) for x in next(l for l in open(sys.argv[2]) if l.startswith(sys.argv[3]+" ")).split()[1:]]; I = int(sys.argv[3])-len(mk); C = collections.Counter()
for l in open("data/%s.pool.jsonl" % sys.argv[1]):
    D = json.loads(l); v = D["v"]; d, a = v[:2]; x = {"x%d" % (k+2): t for k, t in enumerate(v[2:1+I])}; m = {"m%d" % i: (1-t)/d for i, t in enumerate([0, a]+[a*s for s in mk])}; n = list(x)
    s = [(p, q) for i, p in enumerate(n) for q in n[i+1:] if abs(x[p]-x[q]) < 1e-5]+[(p, q) for p in n for q in m if abs(x[p]-m[q]) < 1e-5]; C[D["j"], " ".join("=".join(t) for t in s) or "none"] += 1
for k in sorted(C): print(k[0], k[1], C[k])
