"""Check an example printed by stages.cpp directly from the definitions.  usage: stages ... | python3 verify_example.py"""
import sys, re
L = sys.stdin.read().split('\n'); P = int(next(l for l in L if l.startswith('P ')).split()[1])
i = next(i for i, l in enumerate(L) if l.startswith('example')); ty = re.search('types (\\w+),', L[i])[1]; c = list(map(int, L[i].split('nodes')[1].split())); n = len(c)
W = []
for l in L[i+1:]:
    if 'A:' not in l: break
    a, b = l.split('A:'); W.append((l.split()[0], [int(x) for x in a.split('row')[1].split()], [int(x) for x in b.split()]))
last = lambda v: max([j for j in range(n) if v[j] % P], default=-1)
def coords(v):                                         # coordinates in the basis of W (different last stages), or None
    v = [x % P for x in v]; co = [0]*len(W)
    for q in range(len(W)-1, -1, -1):
        w = W[q][1]; e = last(w); f = v[e]*pow(w[e], -1, P) % P; co[q] = f; v = [(x-f*y) % P for x, y in zip(v, w)]
    return None if any(v) else co
A = lambda co: [sum(f*w[2][j] for f, w in zip(co, W)) % P for j in range(n)]
C = lambda v: [x*y % P for x, y in zip(v, c)]
add = lambda u, v: [(x+y) % P for x, y in zip(u, v)]
ok = [last(w[1]) for w in W] == [j for j in range(n) if ty[j] != 'a'] and [w[0] for w in W] == [{'b': 'beta', 'r': 'rho'}[t] for t in ty if t != 'a']
ok &= all(last(a) < last(v) for _, v, a in W)          # A strictly lowers the last stage
M = [w[2][:] for w in W]; r = 0                        # A injective
for j in range(n):
    p = next((i for i in range(r, len(M)) if M[i][j] % P), None)
    if p is None: continue
    M[r], M[p] = M[p], M[r]; f = pow(M[r][j], -1, P)
    for i in range(r+1, len(M)): g = M[i][j]*f; M[i] = [(x-g*y) % P for x, y in zip(M[i], M[r])]
    r += 1
ok &= r == len(W)
for t, v, a in W:
    if t == 'rho':
        ca, cv = coords(a), coords(C(v)); ok &= ca is not None and cv is not None and A(cv) == add(C(a), A(ca))
print('P', P, 'rows', n, 'types', ty, 'all relations hold:', ok)
