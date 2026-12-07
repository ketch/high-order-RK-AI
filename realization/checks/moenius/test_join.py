"""Is the join lemma of the preprint the same construction as Theorem 2 of realization/quadratic/construct/NOTES.md?
Common form: C1 = (X1,B1,E1,P1) with P1 w(X1,B1) E1 = w iota for |w| <= l1, C2 with P2 w(X2,B2) E2 = pi w for |w| <= l2, where iota maps into
and pi maps out of the space of polynomials. The formulas and the proof of the join lemma then give pi w iota for |w| <= l1+l2+1.
Preprint: iota = pi = identity. Our Theorem 2: iota = the polynomial 1, pi = integral over [0,1].
Here: our join() (tools.py) is compared entry by entry with the preprint's formulas applied to the same data. Modulo the prime of tools.py."""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../quadratic/construct'))
import random
import numpy as np, tools as T
from math import factorial as F
P, mul, inv = T.P, T.mul, T.inv


def euler(steps):                               # Euler steps from a common first stage
    n = 1+sum(m-1 for m in steps); A = np.zeros((n, n), dtype=np.int64); pos = 1
    for m in steps:
        ch = [0]+list(range(pos, pos+m-1)); pos += m-1
        for i, x in enumerate(ch):
            for y in ch[:i]: A[x, y] = inv(m)
    return A


def moenius_join(A1, e1, At, e2, seed=1):
    """the formulas of Lemma 'join' with N = e1+e2+2, E1 = column of ones, P2 = row of ones"""
    rnd = random.Random(seed); c1, ct = T.rsum(A1), T.rsum(At); N = e1+e2+2
    while True:                                 # same scaling as in tools.join
        h1, h2 = rnd.randrange(1, P), rnd.randrange(1, P); x1 = c1*h1 % P; x2 = (1-ct*h2) % P
        if not set(map(int, x1)) & set(map(int, x2)): break
    B1 = A1*h1 % P; At = At*h2 % P; n1, n2 = len(B1), len(At)
    P1 = np.zeros((N, n1), dtype=np.int64); P1[:e1+1] = T.coefficient_rows(B1, e1); E1 = np.ones((n1, 1), dtype=np.int64)
    B2 = At.T[::-1, ::-1].copy(); X2 = x2[::-1].copy(); P2 = np.ones((1, n2), dtype=np.int64)
    mom = T.arr([[F(d)*F(m) % P*inv(F(d+m+1)) % P for m in range(N)] for d in range(e2+1)])
    E2 = mul(T.coefficient_rows(At, e2).T[::-1].copy(), mom)                            # P2 w(X2,B2) E2 = int_0^1 w(Z,J)
    Z = np.zeros((N, N), dtype=np.int64); J = Z.copy()
    for i in range(N-1): Z[i+1, i] = 1; J[i+1, i] = inv(i+1)
    D = mul(E2, (mul(Z, P1)-P1*x1) % P); W = T.arr([[int(D[i, j])*inv(int(X2[i])-int(x1[j])) % P for j in range(n1)] for i in range(n2)])
    low = (mul(E2, (mul(J, P1)-mul(P1, B1)) % P)+mul(W, B1)-mul(B2, W)) % P
    B = np.zeros((n1+n2, n1+n2), dtype=np.int64); B[:n1, :n1] = B1; B[n1:, n1:] = B2; B[n1:, :n1] = low
    z = np.concatenate([E1, mul(W, E1)])[:, 0]; h = T.arr([[inv(i+1) for i in range(N)]])
    b = np.concatenate([(mul(h, P1)-mul(P2, W)) % P, P2], 1)[0]
    return B, np.concatenate([x1, X2]), z, b


for s1, e1, s2, e2 in (((1, 2), 2, (1, 2), 2), ((1, 2, 3), 3, (1, 2), 2), ((1, 2, 3), 3, (1, 2, 3), 3), ((1, 2, 3, 4), 4, (1, 2, 3), 3)):
    s1, s2 = [m+1 for m in s1], [m+1 for m in s2]
    A1, A2 = euler(s1), euler(s2); e1 = max(k for k in range(8) if T.profile(A1, k)[k][1]); e2 = max(k for k in range(8) if T.profile(A2, k)[k][1])
    A, b, k = T.join(A1, e1, A2, e2); B, c, z, bb = moenius_join(A1, e1, A2, e2)
    assert all(z) and len(A) == len(B); iz = T.arr([inv(x) for x in z]); B = (B*z[None, :] % P)*iz[:, None] % P; bb = bb*z % P
    same = (A == B).all() and (b == bb).all()
    print(f"e={e1}, e'={e2}: {len(A)} stages; our A and b equal the preprint's formulas entry by entry: {same}; "
          f"order {k+1} for the caterpillars: {T.check_order(B, bb, k)}; next order: {T.check_order(B, bb, k+1)}")
    assert same and T.check_order(B, bb, k) and not T.check_order(B, bb, k+1)
