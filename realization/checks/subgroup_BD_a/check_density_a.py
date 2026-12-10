"""Checker a: Section 2 density claim, done on the full tangent space of V = {(A, b): c = A1, D(1..n)}.
F(A, b) = (sum_i b_i c_i^(k-1) a_ij - b_j (T^k - c_j^k)/k)_{j, k<=n}, c = A1, T = sum b.
At a rational point x0 of V: if rank dF = s n (checked mod p, which certifies rank over Q), V is smooth of
dimension s^2 + s - s n near x0 with tangent space ker dF, and
   rank_Q (d alpha restricted to ker dF) >= rank_p [dF; d alpha] - s n.
Derivatives by dual numbers modulo p = 2^31 - 1."""
import random, time
from fractions import Fraction as F
from treelib_a import *
import check_tableau_a as ct   # reuses Dn_tableau (runs that script's checks once on import)

P = 2147483647
t0 = time.time()


class Du:
    __slots__ = ("a", "d")

    def __init__(self, a, d=0):
        self.a = a % P; self.d = d % P

    def __add__(s, o):
        if not isinstance(o, Du): o = Du(o)
        return Du(s.a + o.a, s.d + o.d)
    __radd__ = __add__

    def __sub__(s, o):
        if not isinstance(o, Du): o = Du(o)
        return Du(s.a - o.a, s.d - o.d)

    def __rsub__(s, o):
        return Du(o) - s

    def __mul__(s, o):
        if not isinstance(o, Du): o = Du(o)
        return Du(s.a * o.a, s.a * o.d + s.d * o.a)
    __rmul__ = __mul__

    def __pow__(s, k):
        r = Du(1)
        for _ in range(k):
            r = r * s
        return r


def modp(x):
    x = F(x)
    return x.numerator * pow(x.denominator, -1, P) % P


def Fvals(A, b, n):
    s = len(b)
    c = [sum(A[i], Du(0)) for i in range(s)]
    T = sum(b, Du(0))
    out = []
    for k in range(1, n + 1):
        inv_k = pow(k, -1, P)
        for j in range(s):
            lhs = sum((b[i] * c[i] ** (k - 1) * A[i][j] for i in range(s)), Du(0))
            out.append(lhs - b[j] * (T ** k - c[j] ** k) * inv_k)
    return out


def alpha_vals(A, b, TR):
    s = len(b)
    Phi = {}
    for t in TR:
        vec = [Du(1)] * s
        for ch in t:
            pc = Phi[ch]
            w = [sum((A[i][j] * pc[j] for j in range(s)), Du(0)) for i in range(s)]
            vec = [vec[i] * w[i] for i in range(s)]
        Phi[t] = vec
    return [sum((b[i] * Phi[t][i] for i in range(s)), Du(0)) for t in TR]


def rank_p(M):
    R = [list(r) for r in M]
    rank = 0
    ncols = len(R[0])
    for c in range(ncols):
        piv = next((i for i in range(rank, len(R)) if R[i][c]), None)
        if piv is None:
            continue
        R[rank], R[piv] = R[piv], R[rank]
        inv = pow(R[rank][c], -1, P)
        R[rank] = [x * inv % P for x in R[rank]]
        for i in range(rank + 1, len(R)):
            f = R[i][c]
            if f:
                R[i] = [(a - f * b_) % P for a, b_ in zip(R[i], R[rank])]
        rank += 1
    return rank


N = 7
L = trees_up_to(N)
TR = all_trees(L, N)
s = 11
dims = {1: 48, 2: 31, 3: 23, 4: 19}
for n in (1, 2, 3, 4):
    A, b, c = ct.Dn_tableau(s, n, T=F(1))
    Ap = [[modp(x) for x in r] for r in A]
    bp = [modp(x) for x in b]
    # point on V (exact): check F = 0
    F0 = Fvals([[Du(x) for x in r] for r in Ap], [Du(x) for x in bp], n)
    assert all(f.a == 0 for f in F0)
    cols_F, cols_a = [], []
    nv = s * s + s
    for v in range(nv):
        Ad = [[Du(Ap[i][j], 1 if (v < s * s and v == i * s + j) else 0) for j in range(s)] for i in range(s)]
        bd = [Du(bp[i], 1 if v == s * s + i else 0) for i in range(s)]
        cols_F.append([f.d for f in Fvals(Ad, bd, n)])
        cols_a.append([x.d for x in alpha_vals(Ad, bd, TR)])
    dF = [list(r) for r in zip(*cols_F)]
    da = [list(r) for r in zip(*cols_a)]
    rF = rank_p(dF)
    rFa = rank_p(dF + da)
    print("n=%d: s=%d, rank dF = %d (s n = %d), rank [dF; d alpha] - rank dF = %d; dim S_n through order 7 = %d (notes: rank %d)"
          % (n, s, rF, s * n, rFa - rF, dims[n], dims[n]))
print("time %.1f s" % (time.time() - t0))
