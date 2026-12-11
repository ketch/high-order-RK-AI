# clus.py ZEROS.jsonl [dist]: single-linkage clusters of the zeros (vector v), cluster sizes and member lines
import json, sys, math
L = [json.loads(l)["v"] for l in open(sys.argv[1])]; d0 = float(sys.argv[2]) if len(sys.argv) > 2 else .2
n = len(L); par = list(range(n))
def f(i):
    while par[i] != i: par[i] = par[par[i]]; i = par[i]
    return i
for i in range(n):
    for j in range(i):
        if math.dist(L[i], L[j]) < d0: par[f(i)] = f(j)
C = {}
for i in range(n): C.setdefault(f(i), []).append(i+1)
for k, m in sorted(C.items(), key=lambda a: -len(a[1])): print(len(m), "lines", m[:8], "..." if len(m) > 8 else "")
