"""Small exact checks: (a) tall-tree Hankel block nonsingular; (b) r(3,3) of random explicit 8-stage (and 7-stage)
tableaux with and without D(1); (c) free coordinates (C-leading words) on the orbit, rank mod a prime."""
from fractions import Fraction as F
import random, math
import cat
from cat import Fp

# (a)
for q in range(0, 10):
    M = [[F(1, math.factorial(i + m + 1)) for m in range(q + 1)] for i in range(q + 1)]
    # exact determinant by elimination
    n = q + 1; M = [row[:] for row in M]; det = F(1)
    for c in range(n):
        piv = next(i for i in range(c, n) if M[i][c] != 0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]; det = -det
        det *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            M[i] = [M[i][k] - f * M[c][k] for k in range(n)]
    assert det != 0
print("(a) det(1/(i+m+1)!)_{i,m<=q} != 0 for q = 0..9 [exact]")


# (b)
def rank_exact(M):
    M = [row[:] for row in M]; r = 0; nr = len(M); nc = len(M[0])
    for c in range(nc):
        piv = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [M[i][k] - f * M[r][k] for k in range(nc)]
        r += 1
    return r


def tab(s, rng, d1):
    A = [[F(rng.randint(-20, 20), rng.randint(1, 9)) if j < i else F(0) for j in range(s)] for i in range(s)]
    if d1:
        A[s - 1][0] += 1 - sum(A[s - 1])          # c_s = 1
    c = [sum(r) for r in A]
    if d1:
        b = [F(0)] * s; b[s - 1] = F(1)
        for j in range(s - 2, -1, -1):
            assert c[j] != 1
            b[j] = sum(b[i] * A[i][j] for i in range(j + 1, s)) / (1 - c[j])
        tot = sum(b); b = [x / tot for x in b]
        for j in range(s):  # D(1) check
            assert sum(b[i] * A[i][j] for i in range(s)) == b[j] * (1 - c[j])
    else:
        b = [F(rng.randint(-20, 20), rng.randint(1, 9)) for _ in range(s)]
    return A, b, c


def hankel(A, b, c, j, k):
    s = len(b)
    def col(w):
        x = [F(1)] * s
        for ch in reversed(w):
            x = [sum(A[i][l] * x[l] for l in range(i)) for i in range(s)] if ch == "A" else [c[i] * x[i] for i in range(s)]
        return x
    def row(u):
        y = list(b)
        for ch in u:
            y = [sum(y[i] * A[i][l] for i in range(s)) for l in range(s)] if ch == "A" else [y[i] * c[i] for i in range(s)]
        return y
    R = [row(u) for u in cat.rows_words(j)]
    X = [col(v) for v in cat.cols_words(k)]
    return [[sum(r[i] * x[i] for i in range(s)) for x in X] for r in R]


rng = random.Random(2026)
for s in (7, 8, 9):
    for d1 in (True, False):
        rs = [rank_exact(hankel(*tab(s, rng, d1), 3, 3)) for _ in range(3)]
        print("(b) s=%d D(1)=%s: r(3,3) of 3 random explicit tableaux = %s [exact]" % (s, d1, rs))

# (c)
for P in (2147483647, 998244353):
    Fp.P = P
    out = []
    for n in range(3, 11):
        trees = cat.caterpillars(n)
        src = [cat.word_tree(w) for w in cat.cat_words(n - 2)]                     # order n-1
        dst = [cat.word_tree(w) for w in cat.cat_words(n - 1) if w.startswith("C")]  # order n, C-leading
        e = cat.exact_flow(trees, Fp(1))
        cols = []
        for t0 in src:
            beta = {t: Fp(0) for t in trees}; beta[t0] = Fp(1)
            g = cat.conjugate(beta, trees, Fp(1))
            cols.append([(g[t] - e[t]).v for t in dst])
        M = [[cols[jj][ii] for jj in range(len(src))] for ii in range(len(dst))]
        out.append((n, len(src), len(dst), cat.rank_mod(M)))
    print("(c) prime %d: (n, #beta order n-1, #C-leading order n, rank) =" % P, out)
