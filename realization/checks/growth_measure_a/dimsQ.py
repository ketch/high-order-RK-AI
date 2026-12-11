"""dim E_j modulo a prime for a system stored over Q (game_search res/qr*.json). The rank mod p is a lower bound
for the rank over Q; together with the stored orders (an upper bound on d_j) this can fix d_j exactly."""
import sys, json
from fractions import Fraction
d = json.load(open(sys.argv[1])); P = int(sys.argv[2]) if len(sys.argv) > 2 else 2147483629
k = d['k']; n = len(d['c'])
def red(s):
    f = Fraction(s); return f.numerator * pow(f.denominator, P - 2, P) % P
A = [[red(x) for x in row] for row in d['A']]; c = [red(x) for x in d['c']]; eta = [red(x) for x in d['eta']]
def rank(vs):
    rows = {}; r = 0
    for v in vs:
        v = v[:]
        for p, w in rows.items():
            if v[p]:
                f = v[p]; v = [(a - f * b) % P for a, b in zip(v, w)]
        nz = next((i for i, a in enumerate(v) if a), None)
        if nz is None: continue
        iv = pow(v[nz], P - 2, P); v = [a * iv % P for a in v]
        for p in list(rows):
            if rows[p][nz]:
                f = rows[p][nz]; rows[p] = [(a - f * b) % P for a, b in zip(rows[p], v)]
        rows[nz] = v
    return rows
cur = [eta]; allv = [eta]; dims = []
B = rank(allv)
dims.append(len(B))
for j in range(1, k + 1):
    new = []
    for x in list(B.values()):
        new.append([sum(A[i][l] * x[l] for l in range(n)) % P for i in range(n)])
        new.append([c[i] * x[i] % P for i in range(n)])
    B = rank(list(B.values()) + new)
    dims.append(len(B))
orders = d['orders']
print(sys.argv[1], 'dimE mod p', dims, 'd mod p', [dims[j] - j - 1 for j in range(k + 1)],
      'd from orders', [sum(1 for o in orders if o < j) for j in range(k + 1)])
