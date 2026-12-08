"""Own check, over Q, of the eight rows of Section 6 of growth11/NOTES.md.  No polynomials of degree k are needed: on polynomials f with f(0) = 0
  I_j(Jf) = I_(j+1)(f),  I_j(tf) = I_j(f) - j I_(j+1)(f),  x1(Jf) = x1(tf) = 0      (upper limit 1; x1(f) = f'(0)),
because J^j t = t J^j - j J^(j+1).  The eight functionals are independent on V_k iff k >= 8 (checked for k = 7..30 by rank; for all k: CHECK.md).
Then eight explicit stages are built: T (8x8, invertible) gives the entries, C = diag(nodes), A strictly lower triangular with wA, wC as required for w in W."""
from fractions import Fraction as F
from math import factorial as f
from planes11 import rref, null, rank
def mul(A, B): return [[sum(a*b for a, b in zip(r, c)) for c in zip(*B)] for r in A]
def inv(M):
    n = len(M); R, p = rref([M[i]+[F(int(i == j)) for j in range(n)] for i in range(n)]); assert p == list(range(n)); return [r[n:] for r in R]
print("rank of x1, I_0..I_6 on V_k:", {k: rank([[F(int(j == 1)) for j in range(1, k+1)]]+[[F(1, f(j+i)) for j in range(1, k+1)] for i in range(7)]) for k in (7, 8, 9, 13, 20, 30)})
for ka, free in ((F(1), (3, 4, 5)), (F(2, 3), (7, -1, 0)), (F(-5), (3, 3, 4)), (F(-1), (2, 5, 9))):
    # coordinates: 0 = x1, 1+i = I_i
    W = [[-(-ka)**i/f(i+1)]+[F(int(m == i)) for m in range(7)] for i in range(6)]
    def act(w):
        a = [F(0)]*8; c = [F(0)]*8
        for i in range(6): a[2+i] += w[1+i]; c[1+i] += w[1+i]; c[2+i] -= i*w[1+i]
        return a, c
    WA = [act(w)[0] for w in W]; WC = [act(w)[1] for w in W]
    nodes = [F(0), F(1), 1+ka, F(1), 1+ka]+[F(x) for x in free]
    print(f"ka = {ka}: dim of the entries allowed by C for node c (the node c can occur at most so often):", {str(c): len(null([[x-c*y for x, y in zip(r, s)] for r, s in zip(WC, W)], 8)) for c in (F(0), F(1), 1+ka, F(3), F(17))})
    ent = []                                                   # columns e, last stage first
    for c in nodes:
        B = null([[x-c*y for x, y in zip(r, s)] for r, s in zip(WC, W)], 8)      # e with e(wC) = c e(w)
        L = [[sum(w[j]*e[j] for j in range(8)) for e in ent] for w in W]
        M = [[sum(r[j]*b[j] for j in range(8)) for b in B]+[-x for x in l] for r, l in zip(WA, L)]
        for s in null(M, len(B)+len(ent)):
            e = [sum(s[i]*B[i][j] for i in range(len(B))) for j in range(8)]
            if rank(ent+[e]) == len(ent)+1: ent.append(e); break
        else: print(f"ka = {ka}: no further entry with node {c}; these nodes are impossible"); break
    if len(ent) < 8: continue
    T = [list(r) for r in zip(*ent[::-1])]; cs = nodes[::-1]; inv(T)            # rows of Z -> entries, first stage first
    WT = mul(W, T)
    assert mul(WC, T) == [[x*c for x, c in zip(r, cs)] for r in WT]
    # strictly lower triangular A: column by column
    A = [[F(0)]*8 for _ in range(8)]; WAT = mul(WA, T)
    for j in range(8):
        cols = list(range(j+1, 8)); s = [v for v in null([[r[i] for i in cols]+[-q[j]] for r, q in zip(WT, WAT)], len(cols)+1) if v[-1] != 0]
        assert s; v = s[0]
        for i, x in zip(cols, v): A[i][j] = x/v[-1]
    assert mul(WT, A) == WAT and rank(WAT) == 6
    last = []                                                  # last stages of W: alpha = the two others
    R, _ = rref([r[::-1] for r in WT]); last = sorted(7-next(i for i, x in enumerate(r) if x) for r in R)
    # largest possible R_(k+2): w in W with wA, wC in W
    N = null([list(c) for c in W], 8)                           # equations of W
    eq = [[sum(a*b for a, b in zip(q, n)) for q in M] for n in N for M in (WA, WC)]
    Y = null(eq, 6)
    print(f"ka = {ka}: eight stages with nodes (first to last) {[str(c) for c in cs]}, alpha at stages {[i+1 for i in range(8) if i not in last]}; dim of {{w in W: wA, wC in W}} = {len(Y)}, so at least {6-len(Y)} beta")
