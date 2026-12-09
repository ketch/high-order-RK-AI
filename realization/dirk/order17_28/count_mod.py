"""Number of parameters of the middle system (NOTES.md, Section 3), branch a = 0, modulo a prime P [M].
M in s F_P[s] of degree <= 7 (projective, random) determines N; x, y determine u0, m0; four equations in x, y remain.  Expected number of zeros per M: P^(2-r), r = number of independent equations.
usage: count_mod.py P NUMBER_OF_M SEED"""
import sys
import numpy as np
P, NM, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); assert P > 20
rng = np.random.default_rng(seed); f = [1]
for i in range(1, 20): f.append(f[-1]*i % P)
inv = lambda a: pow(int(a) % P, P-2, P)
Bm = np.array([[f[i]*f[j]*inv(f[i+j+1]) % P for j in range(10)] for i in range(10)])      # B(s^i, t^j)
JJ = np.zeros((10, 10), int); TT = np.zeros((10, 10), int)
for j in range(9): JJ[j+1, j] = inv(j+1); TT[j+1, j] = 1
I = np.eye(10, dtype=int); W = [I, TT, TT@TT % P, JJ, JJ@JJ % P, TT@JJ % P]                   # 1, t, t^2, J, J^2, tJ
G = [(Bm@w % P)[1:8, 1:8] for w in W]                                                       # B(s^i, w t^j), 1 <= i, j <= 7 (degree 9 in t)
def solve(A, R):
    """row echelon of [A|R] mod P; returns rank, one solution, kernel"""
    n = A.shape[1]; M = np.concatenate([A, R], 1) % P; piv = []; r = 0
    for c in range(n):
        k = next((i for i in range(r, len(M)) if M[i, c]), None)
        if k is None: continue
        M[[r, k]] = M[[k, r]]; M[r] = M[r]*inv(M[r, c]) % P
        for i in range(len(M)):
            if i != r and M[i, c]: M[i] = (M[i]-M[i, c]*M[r]) % P
        piv.append(c); r += 1
        if r == len(M): break
    X = np.zeros((n, R.shape[1]), int); X[piv] = M[:r, n:]; fr = [c for c in range(n) if c not in piv]; K = np.zeros((n, len(fr)), int)
    for q, c in enumerate(fr): K[c, q] = 1; K[piv, q] = -M[:r, c] % P
    return r, X, K
E = np.zeros((6, 3), int); E[0, 0] = E[1, 1] = E[2, 2] = 1                                  # values 1, x, x^2 for the words 1, t, t^2
x = np.arange(P); V = np.stack([x**0, x, x*x % P]); hits = np.zeros(5, int); reg = 0
for _ in range(NM):
    m = rng.integers(0, P, 7)
    r, U0, N = solve(np.stack([m@g % P for g in G]), E)
    if r < 6: continue
    r2, M0, K = solve(np.stack([g@N[:, 0] % P for g in G]), E)
    if r2 < 6: continue
    reg += 1; S = [V.T@(M0.T@g % P@U0 % P) % P@V % P for g in G]                             # S[w][y, x]
    X = x[None, :]; Y = x[:, None]
    q = [S[3] == 0, S[4] == 0, S[5] == 0, (S[2]-(X+Y)*S[1]+X*Y % P*S[0]) % P == 0]; off = X != Y
    a = np.ones((P, P), bool) & off
    for i in range(4): a = a & q[i]; hits[i] += a.sum()
    hits[4] += (q[0] & q[1] & q[3] & off).sum()
print(f'P {P}: {reg} regular M of {NM}; zeros with x != y of J | J,J^2 | J,J^2,tJ | all four | J,J^2 and the last: {hits}; expected for 1,2,3,4 independent equations: {[round(reg*P**(2-r),1) for r in (1,2,3,4)]}')
