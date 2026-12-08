"""Exact check (over Q) of Section 5.1 and of the index ranges of (5.2) in growth11/NOTES.md.
Written from the statements only.  A polynomial sum u_j t^j/j! is stored as the list of its u_j, so
J: u_j -> position j+1, and t: u_j -> (j+1) u_j at position j+1.  X = 1, g = 1, g' = n(n-a).
k = 13, so U has degree n-1 <= 13 and n <= 14.  All planes 2 <= a < n <= 14 are treated."""
from fractions import Fraction as F
from math import factorial
K = 13
def rref(M):
    M = [r[:] for r in M]; piv = []; r = 0
    if not M: return M, piv
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        v = M[r][c]; M[r] = [x/v for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                v = M[i][c]; M[i] = [x-v*y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv
def rank(M): return len(rref(M)[1])
def null(M, n):
    R, piv = rref(M); out = []
    for f in range(n):
        if f in piv: continue
        v = [F(0)]*n; v[f] = F(1)
        for i, p in enumerate(piv): v[p] = -R[i][f]
        out.append(v)
    return out
def J(u): return [F(0)]+u[:-1]
def T(u): return [F(0)]+[(j+1)*u[j] for j in range(len(u)-1)]
def plane(a, n, size):
    """z1 = sum p_j t^j, z2 = sum q_j t^j: t z1' = a z1 - z2, (t-1) z2' = -n(n-a) z1."""
    gp = F(n*(n-a)); eq = []
    for j in range(n+1):                       # unknowns p_1..p_n, q_1..q_n
        r = [F(0)]*(2*n)
        if j >= 1: r[j-1] += j-a; r[n+j-1] += 1
        eq.append(r)
        r = [F(0)]*(2*n)
        if j >= 1: r[n+j-1] += j; r[j-1] += gp
        if j+1 <= n: r[n+j] -= j+1
        eq.append(r)
    sol = null(eq, 2*n)
    assert len(sol) == 1, (a, n, len(sol))
    s = sol[0]; U = []
    for z in (s[:n], s[n:]):                   # y = z'
        y = [F(0)]*size
        for j in range(1, n+1): y[j-1] = j*z[j-1]*factorial(j-1)
        U.append(y)
    return U
if __name__ == "__main__":
    print("  a  n  d  D  N   xi  beta   dim Q1   U+JU   chain  recurrence")
    bad = 0; seen = {}
    for n in range(3, K+2):
        for a in range(2, n):
            size = K+4
            U = plane(a, n, size)
            orders = [min(j for j in range(size) if y[j] != 0) for y in rref(U)[0]]
            d = min(orders); D = max(j for y in U for j in range(size) if y[j] != 0)
            q1 = U+[J(y) for y in U]+[T(y) for y in U]
            mono = any(sum(x != 0 for x in y) == 1 for y in rref(U)[0])
            if rank(q1) == 3 or mono:
                print(f"{a:3d}{n:3d}{d:3d}{D:3d}    contains a monomial: excluded"); continue
            N = D-d-1
            assert (d, D) == (a-1, n-1)
            r1, r2 = rank(q1), rank(U+[J(y) for y in U])
            # chain: sequence G_d..G_(D+N-1) all of whose N windows kill U
            eq = []
            for y in U:
                for i in range(N):
                    r = [F(0)]*(D+N-d)
                    for m in range(d, D+1): r[m-d+i] += y[m]
                    eq.append(r)
            ns = null(eq, D+N-d)
            chain = len(ns) == 1 and rank([[ns[0][m+i] for m in range(D-d+1)] for i in range(N)]) == N
            xi = be = None; rec = "-"
            if chain and N >= 2:
                G = ns[0]
                # (m-be) G_m = xi G_(m-1), m = d+1..D+N-1
                M = [[G[m-d], G[m-1-d], m*G[m-d]] for m in range(d+1, D+N)]
                w = null(M, 3); rec = len(w) == 1 and w[0][2] != 0
                if rec: be, xi = -w[0][0]/w[0][2], -w[0][1]/w[0][2]
                # explicit form: G_m = const/(m+2)!, the integrals I_2(1), ..., I_(N+1)(1)
                assert all(G[m-d]*factorial(m+2) == G[0]*factorial(d+2) for m in range(d, D+N))
            if chain and N == 1: assert all(sum(y[m]*F(1, factorial(m+2)) for m in range(d, D+1)) == 0 for y in U)
            ok = r1 == 4 and r2 == 4 and chain and (rec is True or N < 2) and xi != 0
            bad += not ok
            print(f"{a:3d}{n:3d}{d:3d}{D:3d}{N:3d} {str(xi):>5}{str(be):>6}{r1:8d}{r2:7d}   {chain}  {rec}")
    print("planes that contradict 5.1:", bad)
