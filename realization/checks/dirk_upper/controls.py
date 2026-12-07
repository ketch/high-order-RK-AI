"""(a) tests of the test programs on known methods; (b) perturbed methods; (c) counts of claim (1) for p <= 4000;
(d) claim (2): extrapolated implicit midpoint rule, all trees, over Q for q <= 4, modulo P for q <= 5;
(e) Lemma 4 over Q for gamma = 1 (k <= 26) and -2/3 (k <= 20), with c_{k,j} found as in the proof;
(f) sharpness: the limit e <= n in Theorem 6"""
from fractions import Fraction as Q
import numpy as np
from fld import Field
from build import method, S_x
from order import tree_test, series_test, linear_test
P = 2147483647
# (a)
F = Field(P); h = F.num(1, 2)
A = F.zeros(4, 4); A[1, 0] = h; A[2, 1] = h; A[3, 2] = 1; b = F.arr([F.num(1, 6), F.num(1, 3), F.num(1, 3), F.num(1, 6)])
bad = tree_test(F, A, b, 5); assert [bad[i][1] for i in range(1, 6)] == [1, 1, 2, 4, 9] and all(bad[i][0] == 0 for i in range(1, 5)) and bad[5][0] > 0
assert series_test(F, A, b, 8) == 4 and linear_test(F, A, b, 8) == 4
print('(a) classical method of order 4: all three tests give 4')
# (b)
for p in (8, 13):
    A, b, i = method(F, F.num(1, 3), p); n = len(b); assert series_test(F, A, b, p + 2) == p
    A[n - 2, 1] = (A[n - 2, 1] + 1) % P; A[n - 2, 2] = (A[n - 2, 2] - 1) % P
    print(f'(b) p={p}: one row changed with its sum kept: series order {series_test(F, A, b, p + 2)}, linear order {linear_test(F, A, b, p + 2)}')
    assert series_test(F, A, b, p + 2) < p
# (c)
D = {1: 1, 2: 2}; N = lambda k: 1 if k == 0 else (k + 1)**2 // 4 + k
for n in range(3, 2001):
    q = (n + 1) // 2 - 1; K = n - 1; cost = q + 1
    for k in range(q + 1, K): cost += (k + 1 if k == q + 1 else 1 + (k + 1) // 2)
    cost += (K + 1 if K == q + 1 else 1 + (K + 1) // 2) if K > q else 0
    D[n] = D[q] + cost
    assert 4 * D[n] <= n * n + 8 * n            # n^2/4 + 2n, better than n^2/4 + 5n/2
worst = 0
for p in range(3, 4001):
    n = (p - 1) // 2; e = p // 2 - 1; s = D[n] + n + 1 + N(e)
    assert 8 * s <= p * p + 15 * p and 8 * s >= p * (p + 2); worst = max(worst, (s - p * p / 8) / p)
print(f'(c) counts for 3 <= p <= 4000: at most p^2/8 + 15p/8; largest (count - p^2/8)/p = {worst:.4f}')
print('    counts p=3..20:', [D[(p-1)//2] + (p-1)//2 + 1 + N(p//2-1) for p in range(3, 21)], ' 24, 30, 40:', [D[(p-1)//2] + (p-1)//2 + 1 + N(p//2-1) for p in (24, 30, 40)])
# (d)
def midpoint(F, q):
    n = q * (q + 1) // 2; A = F.zeros(n, n); b = F.zeros(n); s = 0
    for m in range(1, q + 1):
        w = Q(1)
        for i in range(1, q + 1):
            if i != m: w *= Q(m * m, m * m - i * i)
        for i in range(m):
            for k in range(i): A[s + i, s + k] = F.num(1, m)
            A[s + i, s + i] = F.num(1, 2 * m); b[s + i] = F.num(w / m)
        s += m
    return A, b
for q in range(1, 6):
    F = Field(0 if q <= 4 else P); A, b = midpoint(F, q); bad = tree_test(F, A, b, 2 * q + 1)
    assert all(bad[i][0] == 0 for i in range(1, 2 * q + 1)) and bad[2 * q + 1][0] > 0 and all(A[i, i] != 0 for i in range(len(b)))
    l = linear_test(F, A, b, 2 * q + 2)
    print(f'(d) midpoint extrapolation q={q}: {len(b)} stages, all trees of order <= {2*q}, {bad[2*q+1][0]} of {bad[2*q+1][1]} fail at {2*q+1}; linear order {l}'); assert l == 2 * q
# (e)
def lemma4(gam, kmax):
    F = Field(0); ncond = 0; used = set()
    for k in range(1, kmax + 1):
        Dk = [j for j in range(1, k + 1) if (j - k) % 2 == 0]; u = []
        for j in Dk:
            x = (2 * j + 1) * gam
            for c in ([0] if j == 1 else [0, 1, 2]):
                v = F.zeros(k + 1); v[j] += 1; v[j - 1] -= gam * j * j; v[0] += c
                M = S_x(F, np.array(u + [v]), x, gam)
                if F.rank(M) == 2 * len(u) + 2: break
            else: raise AssertionError((k, j))
            u.append(v); used.add(c); ncond += 1
        # coordinate functionals modulo W_{k+1}
        W = [F.zeros(k + 2)]; W[0][0] += 1
        for j in range(1, k + 2):
            if (j - k - 1) % 2 == 0:
                v = F.zeros(k + 2); v[j] += 1; v[j - 1] -= gam * j * j
                W.append(v)                    # the constant does not matter: W contains 1
        U = [np.concatenate([v, F.zeros(1)]) for v in u]; B = np.array(W + U); assert F.rank(B) == k + 2
        for a, j in enumerate(Dk):
            rhs = F.zeros(k + 2); rhs[len(W) + a] += 1; nu = F.solve(B, rhs)      # nu(basis) = coordinate
            S = S_x(F, np.array(u[:a + 1]), (2 * j + 1) * gam, gam); assert all(t == 0 for t in F.dot(S, nu))
    return ncond, used
for g, km in ((Q(1), 26), (Q(-2, 3), 20)): print('(e) Lemma 4, gamma =', g, 'k <=', km, ': (stages, values of c used)', lemma4(g, km))
# (f)
F = Field(P, 3)
for n, e in ((1, 2), (2, 3), (3, 4)):
    A, b, i = method(F, F.num(1, 3), n + e + 2, n, e); bad = tree_test(F, A, b, n + e + 2); o = max(i for i in bad if all(bad[k][0] == 0 for k in range(1, i + 1)))
    print(f'(f) n={n}, e={e}=n+1: order {o} instead of {n+e+2}'); assert o == n + e + 1
