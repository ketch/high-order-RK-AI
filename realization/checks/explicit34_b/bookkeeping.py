"""Check B, order 34: structure and block bookkeeping of a stored 131-stage tableau (own code).
python3 bookkeeping.py TABLEAU SEED ZERO.json FIRST.json
Checks: strictly lower triangular, no duplicates; rows 1-47 = a * (seed rows) with a = first mark of the zero (the join scaling);
nodes of stages 48-76 = a * (seed endpoint 1, nodes of the 21 first-part stages, 7 marks); 131 - 76 = 55 = 45 + I stages after the
first part; which stages are used (b and the columns of A)."""
import sys, json
from mpmath import mp, mpf, nstr
mp.dps = 150
def read(fn):
    A, b, seen = {}, {}, set()
    for l in open(fn):
        w = l.split()
        if not w or w[0].startswith('#'): continue
        if w[0] == 'a':
            i, j = int(w[1]), int(w[2]); assert 1 <= j < i, (i, j); assert (i, j) not in seen; seen.add((i, j)); A[(i, j)] = mpf(w[3])
        else:
            assert w[0] == 'b'; i = int(w[1]); assert i not in b; b[i] = mpf(w[2])
    n = max(b); return A, b, n
A, b, n = read(sys.argv[1]); S, sb, ns = read(sys.argv[2]); Z = json.load(open(sys.argv[3])); F = json.load(open(sys.argv[4]))
print("tableau: %d stages, %d nonzero a, %d nonzero b, max|a| %s, max|b| %s, sum b - 1 = %s" % (n, sum(1 for v in A.values() if v), sum(1 for v in b.values() if v), nstr(max(abs(v) for v in A.values()), 3), nstr(max(abs(v) for v in b.values()), 3), nstr(sum(b.values()) - 1, 3)))
c = {i: mp.fsum(v for (k, j), v in A.items() if k == i) for i in range(1, n + 1)}
a = mpf(Z['marks'][0]); K, e, I = Z['K'], Z['e'], Z['I']
# rows 1..ns: a * seed
dev = max(abs(A.get((i, j), 0) - a * S.get((i, j), 0)) / max(1, abs(a * S.get((i, j), 0))) for i in range(1, ns + 1) for j in range(1, i))
print("seed: %d stages; rows 1-%d of the tableau = a * seed rows, a = %s: largest relative deviation %s" % (ns, ns, nstr(a, 10), nstr(dev, 3)))
# first part nodes
fn = [mpf(1)] + [mpf(s[1]) for s in F['stages']]; w = F['w']; mk = [mpf(x) for x in F['marks'][:w - 1]] + [mpf(F['marks'][w - 1])]
X1 = ns + 1 + len(F['stages']); print("first part: X1 = %d (seed %d + endpoint + %d stages of orders %s), w1 = %d marks, K = %d, I = K - w1 = %d (zero: I = %d)" % (X1, ns, len(F['stages']), [s[0] for s in F['stages']], w, K, K - w, I))
d1 = max(abs(c[ns + 1 + k] - a * x) for k, x in enumerate(fn)); d2 = max(abs(c[X1 + 1 + k] - a * x) for k, x in enumerate(mk))
print("nodes of stages %d-%d = a * (1, first-part nodes): largest deviation %s; stages %d-%d = a * marks: %s" % (ns + 1, X1, nstr(d1, 3), X1 + 1, X1 + w, nstr(d2, 3), ))
print("marks of the zero = a * first-part marks: largest deviation %s" % nstr(max(abs(mpf(Z['marks'][k + 1]) - a * x) for k, x in enumerate(mk)), 3))
R0 = 15 + len(Z['stages']); print("second part: %d stages after the first part = R0 %d (15 opening + %d stages of orders %s) + chain %d" % (n - X1 - w, R0, len(Z['stages']), sorted(set(s[0] for s in Z['stages'])), len(Z['x'])))
print("total %d = X1 %d + K %d + R0 %d = %d; order K + e + 3 = %d" % (n, X1, K, R0, X1 + K + R0, K + e + 3))
unused = [j for j in range(1, n + 1) if not b.get(j) and not any(A.get((i, j)) for i in range(j + 1, n + 1))]
print("stages whose b and column of A vanish (would be removable):", unused)
nodes = sorted((c[i], i) for i in c); eq = [(nodes[k][1], nodes[k + 1][1]) for k in range(n - 1) if abs(nodes[k][0] - nodes[k + 1][0]) < mpf(10) ** -60]
print("pairs of equal nodes (|dc| < 1e-60):", len(eq), eq)
for i, j in eq:
    print("   stages %d, %d: max row difference %s" % (i, j, nstr(max(abs(A.get((i, k), 0) - A.get((j, k), 0)) for k in range(1, n + 1)), 3)))
