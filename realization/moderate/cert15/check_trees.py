"""All order conditions gamma(t) b.Phi(t) = 1 with the enclosures written by certify.py. Uses no code of the construction; needs only Python.
python3 -I check_trees.py out.txt N [control]     control: 'a I J' adds 10^-30 to a_IJ and subtracts it from a_I1
Ball arithmetic: (m, r) stands for the real numbers x with |x - m*2^-400| <= r*2^-400, m and r integers.
Order k is confirmed if every ball contains 0 (necessary, and it shows how small the defects are); a ball without 0 proves that a condition fails."""
import sys, time
B = 400; H = 1 << (B - 1); fn, N = sys.argv[1], int(sys.argv[2]); n = 30; T0 = time.time()
def mul(x, y): a, r = x; b, s = y; return (a * b + H) >> B, ((abs(a) * s + abs(b) * r + r * s) >> B) + 2
def dot(R, X):
    m = r = 0
    for j, (a, e) in R: b, s = X[j]; m += a * b; r += abs(a) * s + abs(b) * e + e * s
    return m >> B, (r >> B) + 2
A = [[] for _ in range(n)]; b = [None] * n; seen = set()
for l in open(fn):
    if l[0] == '#': continue
    w = l.split(); key = tuple(w[:-2]); assert key not in seen; seen.add(key); v = (int(w[-2]), int(w[-1])); assert v[1] >= 0
    if w[0] == 'a': i, j = int(w[1]), int(w[2]); assert 1 <= j < i <= n, 'not explicit'; A[i - 1].append((j - 1, v))
    else: assert w[0] == 'b' and len(w) == 4; b[int(w[1]) - 1] = v
assert None not in b
if len(sys.argv) > 3:
    i, j = int(sys.argv[4]) - 1, int(sys.argv[5]) - 1; d = (1 << B) // 10 ** 30; A[i] = [(k, (m + d * ((k == j) - (k == 0)), r)) for k, (m, r) in A[i]]; assert {0, j} <= {k for k, _ in A[i]} and j; print('control: a[%d,%d] changed by 1e-30, row sum kept' % (i + 1, j + 1))
bR = list(enumerate(b)); bA = [(0, 0)] * n
for i in range(n):
    for j, v in A[i]: p = mul(b[i], v); bA[j] = (bA[j][0] + p[0], bA[j][1] + p[1])
bAR = list(enumerate(bA)); ONE = (1 << B, 0); COUNT = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381]   # OEIS A000081
U = {}; st = {k: [0, 0, 0, 0] for k in range(1, N + 1)}                      # number of trees, largest |m|+r, number of balls without 0, largest r
def record(k, s, ga):
    m, r = s[0] * ga - ONE[0], s[1] * ga; t = st[k]; t[0] += 1; t[1] = max(t[1], abs(m) + r); t[2] += abs(m) > r; t[3] = max(t[3], r)
def tree(k, X, g):
    """tree with k vertices; X = Phi; g = product of gamma over the subtrees of the root"""
    g *= k; record(k, dot(bR, X), g)
    if k == N - 1: record(N, dot(bAR, X), g * N)                             # the tree whose root has this tree as its only subtree
    if k < N - 1: U[k].append(([dot(R, X) for R in A], g))
def grow(k, left, s, i, X, g):
    """multisets of subtrees in decreasing order (size, index)"""
    if not left: tree(k, X, g); return
    for m in range(min(s, left), 0, -1):
        L = U[m]
        for q in range(i if m == s else len(L) - 1, -1, -1): u, h = L[q]; grow(k, left - m, m, q, [mul(x, y) for x, y in zip(X, u)] if X else u, g * h)
fl = lambda x: float(x >> (B - 300)) * 2.0 ** -300 if x >> (B - 300) < 1 << 900 else float('inf')
def small(x): return '%.1e' % fl(x) if x.bit_length() > B - 240 else '2^%d' % (x.bit_length() - B)
for k in range(1, N + 1):
    U[k] = []
    if k == 1: tree(1, [ONE] * n, 1)
    else: s = min(k - 1, N - 2); grow(k, k - 1, s, len(U[s]) - 1, None, 1)
    assert st[k][0] == COUNT[k]; print('order %2d: %7d trees, all defects at most %s, largest radius %s, conditions proved to fail: %d   (%.0f s)' % (k, st[k][0], small(st[k][1]), small(st[k][3]), st[k][2], time.time() - T0), flush=True)
