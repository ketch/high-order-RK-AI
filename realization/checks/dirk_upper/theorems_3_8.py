"""Theorem 3 by brute force: for given blocks the conditions b w(A,C)z = <w^>, |w| <= p-1, and Az = Cz are linear in (B, z2, b1).
Solvability is compared with the orthogonality condition (O), computed from all words.
Lemma 1 and Theorem 8: useful orders from the definition; every implicit stage replaced by two explicit ones."""
import itertools, sys
import numpy as np
from fld import Field
from build import Sys, system, first, level
from order import linear_test
P = 2147483647; F = Field(P, 7)
I01 = lambda m: F.arr([F.num(1, d + 1) for d in range(m)])
def words(A, C, z, L, left=False, weights=False):
    """dict word -> (vector, polynomial).  Columns: w z with w^ = w(J,t)1.  left: rows b u with row polynomial u^ (J* = integral from t to 1)"""
    n = len(z); D = L + 1; e = F.zeros(D); e[0] = 1; W = {'': (z.copy(), e)}; last = ['']
    for _ in range(L):
        new = []
        for w in last:
            x, q = W[w]
            Jq = F.zeros(D); tq = F.zeros(D); tq[1:] = q[:-1]
            for d in range(D - 1): Jq[d + 1] = q[d] * F.num(1, d + 1) % P
            if left: s = int(Jq.sum() % P); Jq = (-Jq) % P; Jq[0] = (Jq[0] + s) % P
            for L_, (M, qq) in (('A', (A, Jq)), ('C', (C, tq))):
                v = F.dot(x, M) if left else F.dot(M, x); u = w + L_ if left else L_ + w
                W[u] = (v, qq); new.append(u)
        last = new
    return W
def spaces(W, L):
    """for j = 0..L: polynomials of the combinations (|w| <= j) whose vector is zero"""
    out = []
    for j in range(L + 1):
        ws = [w for w in W if len(w) <= j]; X = np.array([W[w][0] for w in ws]); Q = np.array([W[w][1] for w in ws])
        N = F.null(X.T); out.append(F.rref(F.dot(N, Q))[0] if len(N) else F.zeros(0, L + 1))
    return out
def HIL(m): return np.array([[F.num(1, i + j + 1) for j in range(m)] for i in range(m)], dtype=np.int64)
def check3(A1, A2, b2, c2, pmax):
    n1, n2 = len(A1), len(A2); one = F.arr([1] * n1); c1 = A1.sum(axis=1) % P; C1 = np.diag(c1); C2 = np.diag(c2)
    assert not set(map(int, c1)) & set(map(int, c2))
    W1 = words(A1, C1, one, pmax - 1); W2 = words(A2, C2, b2, pmax - 1, left=True); U = spaces(W1, pmax - 1); V = spaces(W2, pmax - 1); H = HIL(pmax); res = []
    for p in range(1, pmax + 1):
        O = all(not F.dot(F.dot(V[p - 1 - j], H), U[j].T).any() for j in range(p) if len(V[p - 1 - j]) and len(U[j]))
        rows = []; rhs = []
        for m in range(p):
            for w in map(''.join, itertools.product('AC', repeat=m)):
                cB = F.zeros(n2, n1)
                for i, l in enumerate(w):
                    if l == 'A': cB = (cB + np.outer(W2[w[:i]][0], W1[w[i + 1:]][0])) % P
                rows.append(np.concatenate([cB.ravel(), W2[w][0], W1[w][0]])); rhs.append(F.dot(I01(pmax), W1[w][1]))
        for i in range(n2):                                              # (Az = Cz) on the second block
            cB = F.zeros(n2, n1); cB[i] = 1; r = (A2[i] - C2[i]) % P; rows.append(np.concatenate([cB.ravel(), r, F.zeros(n1)])); rhs.append(0)
        M = np.array(rows); Wd = np.concatenate([M, F.arr(rhs).reshape(-1, 1)], axis=1); ok = M.shape[1] not in F.rref(Wd)[1]
        assert ok == O, (n1, n2, p, ok, O); res.append(int(ok))
    return res
def rlow(n, kind):
    A = F.zeros(n, n)
    for i in range(n):
        for k in range(i + (kind != 'explicit')): A[i, k] = F.rnd()
    if kind == 'mixed':
        for i in range(0, n, 2): A[i, i] = 0
    return A
def refl(At):
    n = len(At); return At.T[::-1, ::-1].copy(), F.arr([1] * n), (1 - At.sum(axis=1)[::-1] % P) % P
stat = {}
for kind in ('explicit', 'implicit', 'mixed'):
    for n1 in range(1, 5):
        for n2 in range(1, 5):
            A1 = rlow(n1, kind); A2, b2, c2 = refl(rlow(n2, kind)); r = check3(A1, A2, b2, c2, 5); stat[sum(r)] = stat.get(sum(r), 0) + 1
print('Theorem 3, 48 random pairs of blocks, p = 1..5: solvable exactly if (O) holds; largest p with solution -> number of pairs:', stat)
g = F.num(1, 3)
for k1, k2 in ((0, 0), (1, 0), (1, 1), (2, 1), (2, 2)):
    A1 = system(F, g, k1).Amat(); A2, b2, c2 = refl(system(F, g, k2).Amat()); r = check3(A1, A2, b2, c2, k1 + k2 + 3); print(f'   SDIRK systems admissible at {k1}, {k2}: solvable for p <= {sum(r)} (e+e\'+2 = {k1+k2+2})'); assert sum(r) == k1 + k2 + 2
# cuts of a method: extrapolated midpoint, 6 stages, order 6 (second block with general b2 and c2)
from fractions import Fraction as Q
st = sorted([(Q(2 * i + 1, 2 * m), m, i) for m in (1, 2, 3) for i in range(m)]); A = F.zeros(6, 6); b = F.zeros(6); wt = {m: Q(1) for m in (1, 2, 3)}
for m in wt:
    for l in wt:
        if l != m: wt[m] *= Q(m * m, m * m - l * l)
for a, (_, m, i) in enumerate(st):
    b[a] = F.num(wt[m] / m)
    for k, (_, m2, i2) in enumerate(st):
        if m2 == m and i2 <= i: A[a, k] = F.num(1, m) if i2 < i else F.num(1, 2 * m)
assert linear_test(F, A, b, 8) == 6; c = A.sum(axis=1) % P
for n1 in range(1, 6):
    if set(map(int, c[:n1])) & set(map(int, c[n1:])): print(f'   midpoint, cut after {n1}: common node, skipped'); continue
    r = check3(A[:n1, :n1], A[n1:, n1:], b[n1:], c[n1:], 7); print(f'   midpoint extrapolation (6 stages) cut after {n1}: solvable for p <= {sum(r)}'); assert sum(r) == 6

# ---- useful orders and Theorem 8 ----
def stacked(A, k):
    n = len(A); c = A.sum(axis=1) % P; M = F.zeros(1, n + k + 1); M[0, :n + 1] = 1; out = [M]
    for _ in range(k):
        X = M[:, :n]; Qm = M[:, n:]; JQ = F.zeros(*Qm.shape); tQ = F.zeros(*Qm.shape); tQ[:, 1:] = Qm[:, :-1]
        for d in range(k): JQ[:, d + 1] = Qm[:, d] * F.num(1, d + 1) % P
        M = F.rref(np.concatenate([M, np.concatenate([F.dot(X, A.T), JQ], 1), np.concatenate([X * c % P, tQ], 1)]))[0]; out.append(M)
    return out
def useful(A, k):
    """for each stage: the useful orders <= k and (H, value functional on P_H)"""
    n = len(A); St = stacked(A, k); info = []
    for s in range(n):
        us = []; fn = None
        for j in range(k + 1):
            M = St[j]; N = F.null(M[:, :s].T) if s else np.eye(len(M), dtype=np.int64); V = F.dot(N, M[:, [s] + list(range(n, n + j + 1))])     # (value, polynomial)
            U0 = F.rref(V[:, 1:])[0]; Z = F.null(V[:, :1].T) if len(V) else V; U1 = F.rref(F.dot(Z, V[:, 1:]))[0] if len(Z) else V[:0, 1:]
            if len(U1) < len(U0):
                us.append(j); fn = (j, F.solve(V[:, 1:], V[:, 0]), F.null(V[:, 1:]))
        info.append((us, fn))
    return info
def admissible(A, k): return F.rank(stacked(A, k)[-1][:, :len(A)]) == len(stacked(A, k)[-1])
def thm8(A, k):
    n = len(A); info = useful(A, k); c = A.sum(axis=1) % P
    for s, (us, fn) in enumerate(info): assert us == list(range(us[0], us[0] + len(us))) if us else True; assert A[s, s] == 0 or len(us) <= 2
    S = Sys(F, 0); S.add_raw(F.zeros(0), 0); e = F.zeros(1); e[0] = 1; nu = F.zeros(k + 1); nu[0] = 1; S.rows.append((e, k, nu))
    for s, (us, fn) in enumerate(info):
        if not us: continue
        H, f, Z = fn
        if len(Z): f = (f + F.dot(F.rvec(len(Z)), Z)) % P                 # random extension to P_H
        if A[s, s] == 0:
            if s == 0: continue
            assert S.add(f, int(c[s]), 0)
        else:
            if H - 1 > 0: assert S.add(f[:H], S.newnode(), 0)
            if not (s == 0 and H == 0): assert S.add(f, S.newnode(), 0)
    B = S.Amat(); ni = int((np.diag(A) != 0).sum()); assert not np.triu(B).any() and admissible(B, k) and len(B) <= n + ni
    return n, ni, len(B), [len(u) for u, _ in info]
for k in range(1, 8):
    n, ni, m, u = thm8(system(F, g, k).Amat(), k); print(f'Theorem 8, SDIRK system k={k}: {n} stages ({ni} implicit) -> explicit, {m} stages (bound {n+ni}); numbers of useful orders {u}')
