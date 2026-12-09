"""Krull dimension and (if 0) number of standard monomials of the ideal given by an msolve output file (-g 2, grevlex)."""
import sys, re
from itertools import combinations
t = open(sys.argv[1]).read()
V = [x.strip() for x in re.search(r'variable order:\s*(.*)', t).group(1).split(',')]
body = re.sub(r'#.*', '', t); body = body[body.index('[')+1:body.rindex(']')]
lead = []
for p in body.split(','):
    p = p.strip()
    m = [0]*len(V)
    mo = re.match(r'[+-]?\d*((?:\*?[A-Za-z]\w*\^\d+)*)', p).group(1)
    for v, e in re.findall(r'([A-Za-z]\w*)\^(\d+)', mo): m[V.index(v)] = int(e)
    lead.append(tuple(m))
if any(sum(m) == 0 for m in lead): print('EMPTY'); sys.exit()
n = len(V); dim = 0
for k in range(n, 0, -1):
    if any(not any(all(m[i] == 0 for i in range(n) if i not in S) for m in lead) for S in combinations(range(n), k)):
        dim = k; break
if dim: print('dimension', dim); sys.exit()
cnt = 0; cur = {tuple([0]*n)}
byfirst = lead
while cur:
    cnt += len(cur); nx = set()
    for m in cur:
        for i in range(n):
            q = m[:i]+(m[i]+1,)+m[i+1:]
            if q not in nx and not any(all(a <= b for a, b in zip(l, q)) for l in lead): nx.add(q)
    cur = nx
print('zeros with multiplicity', cnt)
