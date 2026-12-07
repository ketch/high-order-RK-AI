"""Tests of NOTES.md from the definitions, exact modulo a prime.  Run: python3 test_blocks.py   (under 1 minute, one core)
For a system (A, C, z) we build E_k with the polynomial of every element, check that the polynomials are well defined,
compute the pivots of E_k and F_k, and test for every degree j
  (T) two steps: |D_j cap I| <= f(s) on every block I = (s, s'] without new pivots at degrees j+1, j+2, and Theorem 1;
  (O) one step:   |D_j cap I| <= 2 (y_I + 1) f(s) on every block without new pivots at degree j+1, and Theorem 2."""
import random
import numpy as np
P = 1000003

def echelon(rows):
    """Row echelon form from the left modulo P: (matrix of independent rows, list of pivot columns)"""
    M = np.array(rows, dtype=np.int64) % P; piv = []; r = 0
    for c in range(M.shape[1]):
        if r == len(M): break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        i = r + nz[0]
        if i != r: M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, P) % P
        o = np.nonzero(M[:, c])[0]; o = o[o != r]
        M[o] = (M[o] - M[o, c][:, None] * M[r]) % P
        piv.append(c); r += 1
    return M[:r], piv

def Jmat(N):      # integration and multiplication by t on coefficient rows of length N (degree < N), acting from the right
    J = np.zeros((N, N), dtype=np.int64); T = np.zeros((N, N), dtype=np.int64)
    for i in range(N - 1): J[i, i+1] = pow(i + 1, -1, P); T[i, i+1] = 1
    return J, T

def spaces(A, C, z, K):
    """Lists E, F of echelon bases (rows = columns of the tableau) for k = 0, 1, ... while polynomials are well defined, k <= K."""
    n = len(z); N = K + 2; J, T = Jmat(N)
    joint = np.zeros((1, n + N), dtype=np.int64); joint[0, :n] = z; joint[0, n] = 1
    E, F = [], []
    for k in range(K + 1):
        if k:
            v, q = joint[:, :n], joint[:, n:]
            new = [np.hstack([v @ A.T % P, q @ J % P]), np.hstack([v @ C.T % P, q @ T % P])]
            joint, _ = echelon(np.vstack([joint] + new))
        ev, ep = echelon(joint[:, :n])
        if len(ev) < len(joint): break                      # the zero column has a nonzero polynomial
        w, pv = echelon(np.hstack([joint[:, n:], joint[:, :n]]))
        f = [r[N:] for r, c in zip(w, pv) if c >= N]
        assert len(ev) - len(f) == k + 1
        E.append((ev, ep)); F.append(echelon(f) if f else (np.zeros((0, n), dtype=np.int64), []))
    return E, F

def blocks(n, cuts):
    """maximal runs of stages (0-based) without elements of cuts, as (s, s2): stages s..s2-1"""
    out = []; s = 0
    for c in sorted(cuts) + [n]:
        out.append((s, c)); s = c + 1
    return out

def test(name, A, C, z, K, expect_failure=False):
    n = len(z); E, F = spaces(A, C, z, K); bad = 0; big = 0; tight = 0
    for j in range(len(E)):
        PE, PF = set(E[j][1]), set(F[j][1]); D = PE - PF; assert PF <= PE and len(D) == j + 1
        for step in (1, 2):
            if j + step >= len(E): continue
            NE = set(E[j+step][1]) - PE; NF = set(F[j+step][1]) - PF; g = len(NF); assert len(NE) == g + step
            if step == 1:                                    # Y = {x in E_j : Ax, Cx in E_j}
                ev = E[j][0]
                def red(M):
                    M = M % P; return (M - M[:, E[j][1]] @ ev) % P     # ev is reduced: subtract the projection
                img = np.hstack([red(ev @ A.T), red(ev @ C.T)])
                m = len(ev); w, pv = echelon(np.hstack([img, np.eye(m, dtype=np.int64)]))
                ker = [r[2*n:] for r, c in zip(w, pv) if c >= 2*n]
                assert m - len(ker) <= 2 * (g + 1)
                PY = set(echelon(np.array(ker) @ ev % P)[1]) if ker else set()
            for s, t in blocks(n, NE | NF):
                I = set(range(s, t)); f = sum(x >= s for x in NE) - sum(x >= s for x in NF); d = len(D & I); assert f >= 0 or expect_failure
                b = f if step == 2 else 2 * (len((PE - PY) & I) + 1) * f
                if d > b: bad += 1
                big = max(big, d); tight += (step == 2 and d == b and d > 0)
            bound = (g+1)*(g+3) + g if step == 2 else 6*(g+1)**2 + g
            if j + 1 > bound: bad += 1
    dF = [len(f[1]) for f in F]
    print(f'{name}: stages {n}, polynomials unique for k <= {len(E)-1}, dim F_k = {dF}, largest block count {big}, equality cases (two steps) {tight}, violations {bad}')
    assert (bad > 0) == expect_failure, name
    return len(E) - 1

def shuffle(A, c, z):
    """random renumbering of the stages that keeps A strictly lower triangular"""
    n = len(c); left = set(range(n)); order = []
    dep = [set(np.nonzero(A[i])[0]) for i in range(n)]
    while left:
        i = random.choice([i for i in left if not dep[i] & left]); order.append(i); left.remove(i)
    ix = np.ix_(order, order); return A[ix], [c[i] for i in order], z[order]

def picard(m, L):
    """Picard iteration with m distinct nonzero nodes, L levels; stage 0 has node 0.  Level l uses stage 0 and level l-1."""
    x = random.sample(range(1, P), m); nodes = [0] + x
    V = np.array([[pow(a, k, P) for a in nodes] for k in range(m + 1)], dtype=np.int64)
    rhs = np.array([[pow(a, k + 1, P) * pow(k + 1, -1, P) % P for a in x] for k in range(m + 1)], dtype=np.int64)
    W, pv = echelon(np.hstack([V, rhs])); assert pv == list(range(m + 1)); Q = W[:, m+1:].T
    n = 1 + m * L; A = np.zeros((n, n), dtype=np.int64); c = [0] + x * L
    for l in range(L):
        for i in range(m):
            r = 1 + l*m + i
            if l == 0: A[r, 0] = x[i]
            else: A[r, 0] = Q[i, 0]; A[r, 1 + (l-1)*m: 1 + l*m] = Q[i, 1:]
    return A, c, np.ones(n, dtype=np.int64)

def euler(steps):
    """Euler's method with several constant step sizes 1/s; the first stage is shared"""
    n = 1 + sum(s - 1 for s in steps) + len(steps); A = np.zeros((n, n), dtype=np.int64); c = [0]; r = 1
    for s in steps:
        h = pow(s, -1, P); idx = [0]
        for i in range(1, s + 1):
            A[r, idx] = h; c.append(i * h % P); idx.append(r); r += 1
    assert r == n; return A, c, np.ones(n, dtype=np.int64)

if __name__ == '__main__':
    random.seed(1)
    for m, L in ((4, 6), (6, 8), (8, 9), (10, 11)):
        for rep in range(3):
            A, c, z = picard(m, L)
            if rep: A, c, z = shuffle(A, c, z)
            test(f'Picard {m} nodes, {L} levels', A, np.diag(c), z, 14)
    for q in (6, 9, 12):
        for rep in range(3):
            A, c, z = euler(range(1, q + 1))
            if rep: A, c, z = shuffle(A, c, z)
            test(f'extrapolated Euler 1..{q}', A, np.diag(c), z, 14)
    # the stored 14-stage tableaux of order 10 over prime fields (slow growth: 0,1,2,3,5,7), columns and rows
    import glob, os, re
    fns = sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../checks/order10_short/*_F*.txt'))); assert fns
    P0 = P
    for fn in fns:
        P = int(re.search(r'F(\d+)_', fn)[1]); n = 14; A = np.zeros((n, n), dtype=np.int64); X = {k: [0]*n for k in ('b', 'c', 'eta')}
        for l in open(fn):
            w = l.split()
            if w[0] == 'a': A[int(w[1])-1, int(w[2])-1] = int(w[3])
            elif w[0] in X: X[w[0]][int(w[1])-1] = int(w[2])
        assert test(os.path.basename(fn) + ' columns', A, np.diag(X['c']), np.array(X['eta']), 5) == 5
        # rows: reverse the stages; the weights are polynomials in 1 - t (here h = 0, so b plays the role of eta)
        assert test(os.path.basename(fn) + ' rows', A.T[::-1, ::-1].copy(), np.diag([(1-x) % P for x in X['c']][::-1]), np.array(X['b'][::-1]), 4) == 4
    P = P0
    # random systems with few distinct nodes and sparse A: quiet, only the summary is printed
    import io, contextlib
    cnt = 0; hist = {}
    for trial in range(1500):
        n = random.randint(6, 16); nodes = random.sample(range(1, P), random.randint(2, 6)); dens = random.choice((.2, .35, .6))
        c = [0] + [random.choice(nodes) for _ in range(n-1)]; A = np.zeros((n, n), dtype=np.int64)
        for i in range(1, n):
            for l in range(1, i):
                if random.random() < dens: A[i, l] = random.randrange(1, P)
            A[i, 0] = (c[i] - A[i, 1:].sum()) % P
        out = io.StringIO()
        with contextlib.redirect_stdout(out): k = test('random', A, np.diag(c), np.ones(n, dtype=np.int64), 6)
        b = int(re.search(r'largest block count (\d+)', out.getvalue())[1]); hist[k, b] = hist.get((k, b), 0) + 1
    print('random systems without violation, {(largest k with unique polynomials, largest block count): number}:', dict(sorted(hist.items())))
    # sharpness of Lemma 4: q layers of f stages with distinct nodes, Cauchy blocks between neighboring layers
    for q, f in ((3, 4), (5, 3), (6, 6)):
        n = q*f; c = random.sample(range(1, P), n); A = [[0]*n for _ in range(n)]; u = [random.randrange(1, P) for _ in range(n)]
        for gap in range(1, q):
            for i in range(n):
                for l in range(n):
                    if i//f - l//f == gap:
                        r = u[i]*u[l] if gap == 1 else sum(A[i][m]*A[m][l] for m in range(l, i))
                        A[i][l] = r * pow(c[i] - c[l], -1, P) % P
        A = np.array(A); C = np.diag(c); R = (C @ A - A @ C - A @ A % P) % P
        ra, rr = len(echelon(A)[0]), len(echelon(R)[0])
        print(f'Cauchy layers: dimension {n}, corank of A {n-ra}, rank of CA-AC-A^2 {rr}'); assert (n - ra, rr) == (f, q - 1)
    # controls: without well-defined polynomials, and without diagonal C
    A, c, z = euler([40]); assert test('Euler, constant step', A, np.diag(c), z, 30) == 1
    n = 41; A = np.zeros((n, n), dtype=np.int64); C = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1): A[i+1, i] = pow(i + 1, -1, P); C[i+1, i] = 1
    z = np.zeros(n, dtype=np.int64); z[0] = 1
    test('K[t]/t^41, C not diagonalizable', A, C, z, 38, expect_failure=True)
