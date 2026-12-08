"""All order conditions b.Phi(t) = 1/gamma(t) for the rooted trees t with at most N vertices, from a method file.
Uses gmpy2 only and shares no code with the construction. python3 -I verify_trees.py file stages N [bits]
A tree is the multiset of the subtrees at its root; U(t) = A Phi(t); Phi of a tree = componentwise product of U over the subtrees.
Trees with N vertices and one subtree are evaluated without storing U for the trees with N-1 vertices."""
import sys, time
import gmpy2
from gmpy2 import mpfr
fn, n, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); gmpy2.get_context().precision = int(sys.argv[4]) if len(sys.argv) > 4 else 300
A = [[None] * i for i in range(n)]; b = [mpfr(0)] * n; seen = set()
for l in open(fn):
    w = l.split()
    if l[0] == '#' or not w: continue
    key = tuple(w[:-1]); assert key not in seen, "repeated entry"; seen.add(key)
    if w[0] == 'a': i, j = int(w[1]) - 1, int(w[2]) - 1; assert 0 <= j < i < n, "not explicit"; A[i][j] = mpfr(w[3])
    else: assert w[0] == 'b' and len(w) == 3; b[int(w[1]) - 1] = mpfr(w[2])
R = [[(j, x) for j, x in enumerate(r) if x is not None] for r in A]
bA = [mpfr(0)] * n
for i in range(n):
    for j, x in R[i]: bA[j] += b[i] * x
KNOWN = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381, 634847, 1721159, 4688676, 12826228]   # OEIS A000081
U = [None] * (N + 1); G = [None] * (N + 1); worst = [mpfr(0)] * (N + 2); count = [0] * (N + 2); t0 = time.time()
def visit(k, X, g):
    """a tree with k vertices: X = Phi, g = product of the gammas of the subtrees"""
    ga = g * k; s = mpfr(0)
    for x, y in zip(b, X): s += x * y
    d = abs(s * ga - 1); count[k] += 1
    if d > worst[k]: worst[k] = d
    if k == N - 1:
        s = mpfr(0)
        for x, y in zip(bA, X): s += x * y
        d = abs(s * ga * N - 1); count[N] += 1
        if d > worst[N]: worst[N] = d
    elif k < N - 1:
        u = []
        for r in R:
            s = mpfr(0)
            for j, x in r: s += x * X[j]
            u.append(s)
        U[k].append(u); G[k].append(ga)
def forests(k, left, size, idx, X, g):
    """add subtrees (size', idx') <= (size, idx) until no vertex is left"""
    if left == 0: visit(k, X, g); return
    for m in range(min(left, size), 0, -1):
        Um, Gm = U[m], G[m]; top = idx if m == size else len(Um) - 1
        for i in range(top, -1, -1): forests(k, left - m, m, i, [x * y for x, y in zip(X, Um[i])], g * Gm[i])
for k in range(1, N + 1):
    U[k] = []; G[k] = []
    if k == 1: visit(1, [mpfr(1)] * n, 1)
    else:
        big = k - 1 if k < N else N - 2                       # for k = N the trees with one subtree are done already
        forests(k, k - 1, big, len(U[big]) - 1, [mpfr(1)] * n, 1)
    print("order %2d: %8d trees, largest |gamma b.Phi - 1| = %.3e   %.0fs" % (k, count[k], worst[k], time.time() - t0), flush=True)
    assert count[k] == KNOWN[k] + (0 if k != N - 1 else 0), "number of trees"
print("file", fn, "stages", n, "done")
