"""All words, without the closure argument: X (stage columns of every word of length <= k) and H (polynomials),
rank X = rank (X|H) computed directly; weights b solved from b X = (integrals) using A only; then every order
condition b w(A,C)1 = int_0^1 w(J,t)1 evaluated, and those of length k+1 counted."""
import sys
import numpy as np
from construct import build_mod, Fp
P = Fp.P
def words(A, c, L):
    """yields (word, stage column, (degree, coefficient)); w1 is a monomial coefficient*t^|w|"""
    n = len(A); out = [("", [1] * n, 1)]; lev = out
    for j in range(1, L + 1):
        nxt = []
        for w, v, q in lev:
            nxt.append(("A" + w, [sum(a * x for a, x in zip(r, v)) % P for r in A], q * pow(j, -1, P) % P))
            nxt.append(("C" + w, [a * x % P for a, x in zip(c, v)], q))
        out = out + nxt; lev = nxt
    return out
def rank(rows):
    R = np.array(rows, np.int64) % P; r = 0
    for c in range(R.shape[1]):
        nz = np.flatnonzero(R[r:, c])
        if len(nz) == 0: continue
        q = r + nz[0]; R[[r, q]] = R[[q, r]]
        R[r] = R[r] * pow(int(R[r, c]), -1, P) % P
        for i in np.flatnonzero(R[:, c]):
            if i != r: R[i] = (R[i] - R[i, c] * R[r]) % P
        r += 1
        if r == R.shape[0]: break
    return r, R
M = int(sys.argv[1]); k = M * (M + 1) // 2
A = [[x.v for x in r] for r in build_mod(M, seed=7).normalized()]; n = len(A)
c = [sum(r) % P for r in A]
W = words(A, c, k + 1); low = [w for w in W if len(w[0]) <= k]
assert len(low) == 2 ** (k + 1) - 1
def Hrow(w, q): r = [0] * (k + 2); r[len(w)] = q; return r
r1, R = rank([v for w, v, q in low]); r2, _ = rank([v + Hrow(w, q) for w, v, q in low])
r3, _ = rank([v for w, v, q in W]); r4, _ = rank([v + Hrow(w, q) for w, v, q in W])
print(f"M={M} n={n} k={k}: {len(low)} words of length <= k, rank X={r1}, rank(X|H)={r2}; length <= k+1: {r3}, {r4}")
assert r1 == r2 == n and r4 > r3
rk, S = rank([v + [q * pow(len(w) + 1, -1, P) % P] for w, v, q in low])
assert rk == n; b = [int(S[i, n]) for i in range(n)]
assert all(S[i, i] == 1 for i in range(n))
ok = [(sum(x * y for x, y in zip(b, v)) * (len(w) + 1) - q) % P == 0 for w, v, q in W]
assert all(o for o, w in zip(ok, W) if len(w[0]) <= k)
hi = [o for o, w in zip(ok, W) if len(w[0]) == k + 1]
print(f"all {len(low)} conditions of orders 1..{k+1} hold; of the {len(hi)} conditions of order {k+2}, {sum(hi)} hold")
