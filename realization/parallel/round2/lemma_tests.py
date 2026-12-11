"""Numerical tests (mpmath, 80 digits) of the level lemmas of NOTES2.md Section 3 on stored methods.
For a method file (a i j v / b i v) of order p and depth p:
- levels from the nonzero entries;
- d_k = dim F_k = dim E_k - (k+1) for 2k <= p (E_k = span of the word columns w 1, |w| <= k; Lemma sep of SP);
- Lemma 3.3: the level filtration of U = span of all word columns (|w| <= s-1): n'_j = dim(U cap V_{>=j}) - dim(U cap
  V_{>=j+1}) must be <= n_j, and sum n'_j = dim U;
- Lemma 3.4: if d_1..d_4 = 0,1,2,3, the column-minimal realization must have n'_1 + n'_2 <= 3.
Numerical rank: Gram-Schmidt with relative tolerance 1e-40. Usage: python3 lemma_tests.py p FILE [FILE ...]"""
import sys, itertools
from mpmath import mp, mpf, matrix, sqrt
mp.dps = 80
TOL = mpf(10) ** -40

def load(f):
    A = {}; b = {}
    for l in open(f):
        w = l.split()
        if not w or w[0].startswith('#'): continue
        if w[0] == 'a': A[(int(w[1]) - 1, int(w[2]) - 1)] = mpf(w[3])
        else: b[int(w[1]) - 1] = mpf(w[2])
    s = len(b)
    Am = [[A.get((i, j), mpf(0)) for j in range(s)] for i in range(s)]
    return Am, [b[i] for i in range(s)]

def rank(vecs):
    basis = []
    for v in vecs:
        v = list(v); nv = sqrt(sum(x * x for x in v))
        if nv == 0: continue
        for q in basis:
            d = sum(x * y for x, y in zip(v, q)); v = [x - d * y for x, y in zip(v, q)]
        n2 = sqrt(sum(x * x for x in v))
        if n2 > TOL * nv: basis.append([x / n2 for x in v])
    return len(basis)

p = int(sys.argv[1])
for f in sys.argv[2:]:
    A, b = load(f); s = len(b)
    c = [sum(r) for r in A]
    lev = [0] * s
    for i in range(s):
        lev[i] = max([lev[j] + 1 for j in range(i) if A[i][j] != 0], default=0)
    depth = max(lev) + 1; nlev = [lev.count(l) for l in range(depth)]
    # word columns by length
    cols = {0: [[mpf(1)] * s]}
    for L in range(1, s):
        new = []
        for v in cols[L - 1]:
            new.append([sum(A[i][j] * v[j] for j in range(s)) for i in range(s)])
            new.append([c[i] * v[i] for i in range(s)])
        cols[L] = new
        if len(new) > 4096: break
    maxL = max(cols)
    E = lambda k: [v for L in range(k + 1) for v in cols[L]]
    d = [rank(E(k)) - (k + 1) for k in range(1, p // 2 + 1)]
    U = E(maxL); dimU = rank(U)
    # dim(U cap V_{>=j}) = dimU - rank of U restricted to the stages of level < j
    capdims = [dimU - rank([[v[i] for i in range(s) if lev[i] < j] for v in U]) if j > 0 else dimU for j in range(depth + 1)]
    nprime = [capdims[j] - capdims[j + 1] for j in range(depth)]
    ok33 = all(nprime[j] <= nlev[j] for j in range(depth)) and sum(nprime) == dimU
    open4 = d[:4] == [0, 1, 2, 3] if len(d) >= 4 else False
    print(f"{f.split('/')[-1]}: s={s} depth={depth} n_j={nlev} | d_1..={d} | dim U={dimU} (words up to length {maxL}) "
          f"n'_j={nprime} Lemma3.3 {'ok' if ok33 else 'VIOLATED'} | d_1..4 minimal: {open4}"
          + (f" -> n'_1+n'_2={nprime[1]+nprime[2]} ({'ok' if nprime[1]+nprime[2] <= 3 else 'VIOLATED'})" if open4 else ""))
