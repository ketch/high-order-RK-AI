"""Exact test of the construction over prime fields (NOTES.md, Section 7). python3 -B modp.py pmin pmax
For each prime p with 21 a nonzero square: all solutions of the equations of Section 5 over F_p are enumerated (loops over one parameter of
pi*r, w and d; then three linear equations), the same code as in certify.py builds the tableau over F_p, and all order conditions are
tested exactly modulo p with separate code. Degenerate solutions are rejected by the recorded inequalities."""
import sys, random
import numpy as np, numba
from fractions import Fraction as Q
from arith import Fp
from build import Rec, method
from equations import equations, moments, pmul

@numba.njit
def rank(M, p, inv):
    M = M.copy(); r = 0
    for j in range(M.shape[1]):
        k = -1
        for i in range(r, M.shape[0]):
            if M[i, j] % p: k = i; break
        if k < 0: continue
        for l in range(M.shape[1]): t = M[r, l]; M[r, l] = M[k, l]; M[k, l] = t
        c = inv[M[r, j] % p]
        for l in range(M.shape[1]): M[r, l] = M[r, l] * c % p
        for i in range(r + 1, M.shape[0]):
            c = M[i, j] % p
            if c:
                for l in range(M.shape[1]): M[i, l] = (M[i, l] - c * M[r, l]) % p
        r += 1
        if r == M.shape[0]: break
    return r
@numba.njit
def mulx(N, x, p):
    """moments of (s-x)f from the moments of f"""
    return np.array([(N[k + 1] - x * N[k]) % p for k in range(len(N) - 1)])
@numba.njit
def search(N, p, inv, out, U):
    """N: moments of pi(1-s); U[i,e,k]: coefficient of d^e s^k in the three polynomials"""
    cnt = 0; nt = 0
    for x5 in range(p):
        M = mulx(N, x5, p)
        for d in range(1, p):
            G = np.zeros((3, 4), np.int64)
            for i in range(3):
                for k in range(U.shape[2]):
                    c = 0
                    for e in range(U.shape[1] - 1, -1, -1): c = (c * d + U[i, e, k]) % p
                    if c:
                        for j in range(4): G[i, j] = (G[i, j] + c * M[k + j]) % p
            a = G                                                            # G (c0, c1, c2, 1) = 0
            mi = lambda i, j, u, v: (a[1, i] * a[2, j] - a[1, j] * a[2, i]) % p
            det = (a[0, 0] * mi(1, 2, 0, 0) - a[0, 1] * mi(0, 2, 0, 0) + a[0, 2] * mi(0, 1, 0, 0)) % p
            if det == 0: continue
            D = -inv[det]; c0 = D * ((a[0, 3] * mi(1, 2, 0, 0) - a[0, 1] * mi(3, 2, 0, 0) + a[0, 2] * mi(3, 1, 0, 0)) % p) % p
            c1 = D * ((a[0, 0] * mi(3, 2, 0, 0) - a[0, 3] * mi(0, 2, 0, 0) + a[0, 2] * mi(0, 3, 0, 0)) % p) % p
            c2 = D * ((a[0, 0] * mi(1, 3, 0, 0) - a[0, 1] * mi(0, 3, 0, 0) + a[0, 3] * mi(0, 1, 0, 0)) % p) % p
            for r in range(p):
                if (((r + c2) * r + c1) * r + c0) % p == 0: break
            else: continue
            # s^2 + e1 s + e0
            e1 = (c2 + r) % p; e0 = (c1 + r * e1) % p; R = np.array([r, 0, 0])
            for t in range(p):
                if ((t + e1) * t + e0) % p == 0: break
            else: continue
            R[1] = t; R[2] = (-e1 - t) % p; nt += 1
            if R[0] == R[1] or R[0] == R[2] or R[1] == R[2]: continue
            for x2, x3 in ((0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)):
                x4 = 3 - x2 - x3; M3 = mulx(M, R[x4], p); M2 = mulx(M3, R[x3], p); M1 = mulx(M2, R[x2], p); W = np.empty((5, 5), np.int64)
                for i in range(1, 6): W[0, i - 1] = M1[i + 1] * inv[i + 1] % p; W[1, i - 1] = M1[i + 1]; W[2, i - 1] = M1[i]; W[3, i - 1] = M2[i + 1] * inv[i + 1] % p
                if rank(W[:4], p, inv) > 3: continue
                W[3] = M2[1:6]
                for i in range(1, 6): W[4, i - 1] = M3[i + 1] * inv[i + 1] % p
                if rank(W, p, inv) > 4: continue
                if cnt < len(out): out[cnt] = (d, (1 - x5) % p, R[x2], R[x3], R[x4])
                cnt += 1
    return cnt, nt

def trees_mod(A, b, p, N):
    """number of trees per order and number of failing conditions, exact modulo p; own enumeration with numpy"""
    A = np.array(A, np.int64); b = np.array(b, np.int64); n = len(b); U = {}; res = []
    def forests(left, s, i, X, g):
        if not left: yield X, g; return
        for m in range(min(left, s), 0, -1):
            V, h = U[m]
            for q in range(i if m == s else len(h) - 1, -1, -1): yield from forests(left - m, m, q, X * V[q] % p, g * h[q] % p)
    for k in range(1, N + 1):
        L = [(np.ones(n, np.int64), 1)] if k == 1 else list(forests(k - 1, k - 1, len(U[k - 1][1]) - 1, np.ones(n, np.int64), 1)); X = np.array([x for x, _ in L]); g = np.array([y for _, y in L]) * k % p
        res.append((len(L), int(np.count_nonzero((X @ b % p * g - 1) % p))))
        if k < N: V = X @ A.T % p; U[k] = (V, [int(y) for y in g])
    return res

def solutions(p):
    F = Fp(p); inv = np.array([0] + [pow(i, -1, p) for i in range(1, p)]); fr = lambda x: x.numerator * pow(x.denominator, -1, p) % p
    M = [[Q(1, i + j + 1) for j in range(9)] for i in range(7)] + [[Q(1)] * 9]; rhs = [[Q(int(i == 0)), Q(0)] for i in range(8)]       # P = pi(1-s) r(s), <P s^i> = delta_i0, P(1) = 0
    T = [[fr(x) for x in r[:8]] + [int(i == 0), -fr(r[8]) % p] for i, r in enumerate(M)]
    for j in range(8):
        k = next(i for i in range(j, 8) if T[i][j]); T[j], T[k] = T[k], T[j]; c = pow(T[j][j], -1, p); T[j] = [x * c % p for x in T[j]]
        for i in range(8):
            if i != j: c = T[i][j]; T[i] = [(x - c * y) % p for x, y in zip(T[i], T[j])]
    U = np.zeros((3, 4, 8), np.int64)                                         # JJq, JJJq, JJ(sq), q = 2s^3 - 3d s^2 + d^2 s
    for i, (sh, nj) in enumerate(((0, 2), (0, 3), (1, 2))):
        for e, k, c in ((0, 3, 2), (1, 2, -3), (2, 1, 1)):
            k += sh; v = Q(c)
            for _ in range(nj): k += 1; v /= k
            U[i, e, k] = fr(v)
    from itertools import combinations
    for al in range(p):
        P = [(T[j][8] + al * T[j][9]) % p for j in range(8)] + [al]; Z = [s for s in range(p) if s != 1 and sum(c * pow(s, i, p) for i, c in enumerate(P)) % p == 0]
        for tr in combinations(Z, 3):
            pi = [F(1), F(-1)]
            for s in tr: pi = pmul(pi, [F(s), F(-1)])
            N = np.array([x.n for x in moments(pi, 16)], np.int64); out = np.zeros((200, 5), np.int64); cnt, _ = search(N, p, inv, out, U)
            for d, w, x2, x3, x4 in out[:cnt].tolist(): yield [d, w] + [(1 - s) % p for s in tr] + [x2, x3, x4]

if __name__ == '__main__':
    rnd = random.Random(1); good = 0
    for p in range(int(sys.argv[1]), int(sys.argv[2])):
        if any(p % q == 0 for q in range(2, int(p ** .5) + 1)) or pow(21, (p - 1) // 2, p) != 1: continue
        F = Fp(p); sq = next(x for x in range(p) if x * x % p == 21 % p); nsol = 0; why = {}
        for sol in solutions(p):
            nsol += 1; d, w, m, X = sol[0], sol[1], sol[2:5], sol[5:]
            if len({0, 1, w, *m}) < 6: why['marks not distinct'] = why.get('marks not distinct', 0) + 1; continue
            for t in range(30):
                par = dict(roles=rnd.sample(range(3), 3), s1=rnd.randrange(p), nuS=[rnd.randrange(p) for _ in range(4)], seed=(Q(1, 3), Q(2, 3)), X1=rnd.randrange(p), sigma1=rnd.randrange(p)); rec = Rec(lambda x: x.n)
                try: A, b, *_ = method(F, rec, F(sq), [F(x) for x in sol], par); break
                except (ArithmeticError, StopIteration, AssertionError) as e: last = str(e)
            else: last = last.replace('not certified nonzero: ', ''); why[last] = why.get(last, 0) + 1; continue
            r = trees_mod([[x.n for x in row] for row in A], [x.n for x in b], p, 16); good += 1; A2 = [[x.n for x in row] for row in A]; A2[20][5] += 1; A2[20][0] -= 1; c = trees_mod([[x % p for x in r_] for r_ in A2], [x.n for x in b], p, 8)
            print('p %d solution %s: 30 stages; %d trees through order 15, failing: %d; order 16: %d of %d fail; control (one entry changed): %d trees through order 8 fail' % (p, sol, sum(x for x, _ in r[:15]), sum(y for _, y in r[:15]), r[15][1], r[15][0], sum(y for _, y in c)), flush=True)
        print('p %d: %d solutions, rejected: %s' % (p, nsol, why), flush=True)
    print('methods built:', good)
