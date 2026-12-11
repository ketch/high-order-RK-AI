"""Checker B, independent test of PREFIX_LEMMA.md, Lemma 1 and Theorem 2 (dimension parts), on stored tableaux.
Usage: python3 prefix_test.py p FILE [FILE ...]   (p = order of the caterpillar conditions the method satisfies)
For each m = 0..p-1, a = p-1-m, with I_m = stages of level <= m (levels = longest dependency chain):
 (1) max |(b A^a)_j| over j outside I_m (Lemma 1: exactly 0 if depth <= p);
 (2) max over words |w| <= m of |beta' w(A',C') 1' - <omega_a Q_w>|, with A', C' restricted to I_m
     (restricted matrices are built and multiplied, not the full ones); and the same for |w| = m+1 (should fail);
 (3) for q = m+1 >= 4: s_m versus L(q), and the dimensions entering the count of Theorem 2:
     dim E_l (l = floor(q/2)), dim Fhat_k (k = q-1-l), with Fhat_k computed as the rows sum alpha_u beta u (|u| <= k)
     whose row polynomial sum alpha_u R_u (R_u = u read left to right applied to omega_a) is zero (exact kernel over Q).
Ranks from mpmath SVD at 80 digits; singular values below 1e-40 times the largest entry of the generating vectors count as 0. Numerical evidence (not a proof)."""
import sys, itertools
from fractions import Fraction as Fr
from math import factorial
from mpmath import mp, mpf, matrix, svd_r
mp.dps = 80
p = int(sys.argv[1])

def load(f):
    A = {}; b = {}; n = 0
    for l in open(f):
        w = l.split()
        if not w or w[0] not in 'ab': continue
        if w[0] == 'a':
            i, j = int(w[1]) - 1, int(w[2]) - 1; v = mpf(w[3])
            if v != 0: A[(i, j)] = v
            n = max(n, i + 1)
        else:
            b[int(w[1]) - 1] = mpf(w[2]); n = max(n, int(w[1]))
    AA = [[mpf(0)] * n for _ in range(n)]
    for (i, j), v in A.items(): AA[i][j] = v
    bb = [b.get(i, mpf(0)) for i in range(n)]
    return AA, bb, n

def words(L):
    for r in range(L + 1):
        for w in itertools.product('AC', repeat=r): yield ''.join(w)

def colpoly_coef(w):  # Q_w = coef * t^{|w|}; letters act right to left on 1
    c = Fr(1); d = 0
    for x in reversed(w):
        if x == 'A': c = c / (d + 1); d += 1
        else: d += 1
    return c, d

def om_moment(a, nn):  # <omega_a t^nn> = nn!/(nn+a+1)!
    return Fr(factorial(nn), factorial(nn + a + 1))

def poly_mul_t(P): return [Fr(0)] + P
def poly_Jstar(P):  # int_t^1 P
    I = [Fr(0)] + [P[k] / (k + 1) for k in range(len(P))]
    s = sum(I); return [s - I[0]] + [-x for x in I[1:]]
def omega(a):  # (1-t)^a / a!
    P = [Fr(0)] * (a + 1)
    from math import comb
    for k in range(a + 1): P[k] = Fr(comb(a, k) * (-1) ** k, factorial(a))
    return P
def rowpoly(a, u):
    R = omega(a)
    for x in u: R = poly_Jstar(R) if x == 'A' else poly_mul_t(R)
    return R

def nullspace_Q(M):  # M: list of rows (Fractions), returns basis of {alpha : alpha^T M = 0} i.e. left kernel
    # left kernel of M (rows = expressions, cols = monomials): solve M^T alpha = 0
    rows = len(M); cols = max(len(r) for r in M)
    T = [[(M[i][j] if j < len(M[i]) else Fr(0)) for i in range(rows)] for j in range(cols)]
    # row reduce T (cols x rows)
    piv = []; r = 0
    T = [row[:] for row in T]
    for c in range(rows):
        pr = next((k for k in range(r, len(T)) if T[k][c] != 0), None)
        if pr is None: continue
        T[r], T[pr] = T[pr], T[r]
        inv = 1 / T[r][c]; T[r] = [x * inv for x in T[r]]
        for k in range(len(T)):
            if k != r and T[k][c] != 0:
                f = T[k][c]; T[k] = [x - f * y for x, y in zip(T[k], T[r])]
        piv.append(c); r += 1
        if r == len(T): break
    free = [c for c in range(rows) if c not in piv]
    basis = []
    for fc in free:
        v = [Fr(0)] * rows; v[fc] = Fr(1)
        for k, pc in enumerate(piv): v[pc] = -T[k][fc]
        basis.append(v)
    return basis

def rank(vecs, scale):
    # singular values below 1e-40 * scale count as zero; scale = largest entry of the generating vectors
    if not vecs: return 0
    M = matrix(vecs)
    S = svd_r(M, compute_uv=False)
    return sum(1 for x in S if abs(x) > scale * mpf(10) ** -40)

def L(q): return 3 * q // 2 - 2 if q % 2 == 0 else 3 * (q - 1) // 2

for f in sys.argv[2:]:
    A, b, n = load(f)
    lev = [0] * n
    for i in range(n):
        pr = [j for j in range(i) if A[i][j] != 0]
        lev[i] = max([lev[j] + 1 for j in pr], default=0)
    depth = max(lev) + 1
    print(f"== {f.split('/')[-1]}: n={n}, p={p}, depth={depth}, level sizes {[lev.count(k) for k in range(depth)]}")
    for m in range(p):
        a = p - 1 - m
        I = [i for i in range(n) if lev[i] <= m]
        beta = b[:]
        for _ in range(a): beta = [mp.fsum(beta[i] * A[i][j] for i in range(n)) for j in range(n)]
        out = max([abs(beta[j]) for j in range(n) if j not in I], default=mpf(0))
        Ap = [[A[i][j] for j in I] for i in I]; cp = [mp.fsum(r) for r in Ap]; bp = [beta[i] for i in I]; s = len(I)
        cols = {'': [mpf(1)] * s}
        for w in words(m + 1):
            if w == '': continue
            x = cols[w[1:]]
            cols[w] = [mp.fsum(Ap[i][j] * x[j] for j in range(s)) for i in range(s)] if w[0] == 'A' else [cp[i] * x[i] for i in range(s)]
        err_in = mpf(0); err_next = mpf(0)
        for w in words(m + 1):
            cf, d = colpoly_coef(w); exact = cf * om_moment(a, d)
            val = mp.fsum(bp[i] * cols[w][i] for i in range(s))
            e = abs(val - mpf(exact.numerator) / exact.denominator) / (mpf(exact.numerator) / exact.denominator)
            if len(w) <= m: err_in = max(err_in, e)
            else: err_next = max(err_next, e)
        line = f" m={m} a={a} s_m={s}: max|bA^a outside I_m|={mp.nstr(out,3)}, weighted conds |w|<=m: {mp.nstr(err_in,3)}, |w|=m+1: {mp.nstr(err_next,3)}"
        q = m + 1
        if q >= 4:
            l = q // 2; k = q - 1 - l
            Ecols = [cols[w] for w in words(l)]
            dE = rank(Ecols, max(abs(x) for c in Ecols for x in c))
            # row space Fhat_k
            us = list(words(k)); R = [rowpoly(a, u) for u in us]
            K = nullspace_Q(R)
            rowvec = {}
            for u in us:
                r = bp[:]
                for x in u:
                    r = [mp.fsum(r[i] * Ap[i][j] for i in range(s)) for j in range(s)] if x == 'A' else [r[j] * cp[j] for j in range(s)]
                rowvec[u] = r
            Frows = [[mp.fsum(mpf(al.numerator) / al.denominator * rowvec[u][j] for al, u in zip(alpha, us) if al != 0) for j in range(s)] for alpha in K]
            dF = rank(Frows, max(abs(x) for u in us for x in rowvec[u]))
            # orthogonality Fhat_k . E_l = 0 (k + l = q-1)
            orth = max([abs(mp.fsum(r[i] * c[i] for i in range(s))) for r in Frows for c in Ecols], default=mpf(0))
            mup = [bp[j] * (1 - cp[j]) - (a + 1) * mp.fsum(bp[i] * Ap[i][j] for i in range(s)) for j in range(s)]
            mupnz = max(abs(x) for x in mup) > mpf(10) ** -40 * max(abs(x) for u in us for x in rowvec[u])
            line += (f"\n     q={q}: L(q)={L(q)} {'OK' if s >= L(q) else 'VIOLATED'}; dim E_{l}={dE} (>= {2*l}), dim Fhat_{k}={dF}, "
                     f"[beta mu' != 0]={int(mupnz)}, max|Fhat.E|={mp.nstr(orth,3)}, dimE+dimFhat={dE+dF} <= s_m")
        print(line)
