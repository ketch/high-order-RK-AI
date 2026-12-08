"""planes12.py: check of Lemma 3 of NOTES.md. U = <z1',z2'>, t z1' = a z1-z2, (t-1)z2' = -n(n-a)z1, d = a-1, D = n-1, N = n-a-1 >= 1.
[X] the functionals on <t^d..t^D> that kill U are I_2(1), ..., I_(N+1)(1); those on <t^d..t^(D+2)> that kill the elements of Q_2(U) are I_2(1), ..., I_(N-1)(1).
[M] modulo P = 23, 29 (larger than all factors in the proof): no F != 0 on <t^d..t^(D+2)> kills Q_2(U) and satisfies F((t-x)(t-x')w) = ka F(J^2w), w = t^d..t^D, x != x' (all x, x', ka).
Control: for x = x' such F exist."""
from fractions import Fraction as Q
from math import factorial
def rk(M, P=0):
    M = [list(r) for r in M]; r = 0
    for c in range(len(M[0]) if M else 0):
        i = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if i is None: continue
        M[r], M[i] = M[i], M[r]; k = pow(M[r][c], P - 2, P) if P else 1/M[r][c]; M[r] = [v*k % P if P else v*k for v in M[r]]
        for j in range(r + 1, len(M)):
            if M[j][c] != 0: f = M[j][c]; M[j] = [(u - f*v) % P if P else u - f*v for u, v in zip(M[j], M[r])]
        r += 1
    return r
K = 14; J = lambda v: [Q(0)] + [v[i]/(i + 1) for i in range(K - 1)]; t = lambda v: [Q(0)] + v[:-1]; der = lambda v: [(i + 1)*v[i + 1] for i in range(K - 1)] + [Q(0)]
I = lambda m, j: Q(factorial(j), factorial(j + m)); tot = ctl = 0
for n in range(4, 11):
    for a in range(2, n - 1):
        c = [Q(0)]*K; c[a] = Q(1)
        for i in range(a, n): c[i + 1] = c[i]*(i*(i - a) - n*(n - a))/((i + 1)*(i + 1 - a))
        U = [der(c), der([(a - i)*c[i] for i in range(K)])]; d, D, N = a - 1, n - 1, n - a - 1; Q1 = U + [f(v) for v in U for f in (J, t)]; Q2 = Q1 + [f(v) for v in Q1 for f in (J, t)]
        assert all(v[j] == 0 for v in Q2 for j in range(K) if j < d or j > D + 2) and rk(Q1) == 4
        for m in range(2, N + 2): assert all(sum(I(m, j)*v[j] for j in range(K)) == 0 for v in U)
        assert rk([[I(m, j) for j in range(d, D + 1)] for m in range(2, N + 2)]) == N == D - d + 1 - 2
        for m in range(2, N): assert all(sum(I(m, j)*v[j] for j in range(K)) == 0 for v in Q2)
        assert D + 3 - d - rk(Q2) == max(N - 2, 0)
        for P in (23, 29):
            W = [[v[j].numerator*pow(v[j].denominator, P - 2, P) % P for j in range(d, D + 3)] for v in Q2]; L = D + 3 - d
            if any(v[j].denominator % P == 0 for v in Q2 for j in range(K)): continue
            W = [r for i, r in enumerate(W) if rk(W[:i + 1], P) > rk(W[:i], P)] if N > 2 else None
            if W is None: continue
            for x in range(P):
                for X in range(x, P):
                    for ka in range(1, P):
                        E = []
                        for j in range(d, D + 1):
                            e = [0]*L; e[j + 2 - d] = (1 - ka*pow((j + 1)*(j + 2) % P, P - 2, P)) % P; e[j + 1 - d] = -(x + X) % P; e[j - d] = x*X % P; E.append(e)
                        if rk(W + E, P) < L:
                            if x != X: print('SOLUTION', a, n, P, x, X, ka); tot += 1
                            else: ctl += 1
print('planes 2 <= a, a+2 <= n <= 10: all exact statements hold; solutions with x != x\':', tot, ' with x = x\' (control):', ctl)
