"""Spaces T_k(s) of a tableau over F_q (columns of E_k that vanish on the stages 1..s, with their polynomials),
for the left end and for the reflected right end.  Used as a positive control: every equation proposed for the
ends must hold at the 27-stage tableaux over F_31 of ../order15_27c (ws_tab/*.npz).
usage: python3 endspaces.py FILE.npz
E_k = span of the columns w 1, |w| <= k (w a word in A and C), polynomial of w 1: C -> t, A -> J (integral from 0).
Reflection: stage i -> n+1-i, node 1-c, variable t' = 1-t (A' = reversed b-weighted adjoint is not needed: the
right-end spaces are computed from the rows, as the annihilators; here only the left end of the reflected tableau
is used, built with A'_{ij} = b_j a_{ji} / b_i, which is a tableau of the adjoint method; it is used only if all b != 0)."""
import sys, itertools, numpy as np

def inv(a, q): return pow(int(a) % q, q - 2, q)

def rref(M, q):
    M = [list(map(lambda x: int(x) % q, r)) for r in M]; piv = []; r = 0
    nc = len(M[0]) if M else 0
    for c in range(nc):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; iv = inv(M[r][c], q); M[r] = [x * iv % q for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(x - f * y) % q for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    return M[:r], piv

def nullspace(M, nv, q):
    R, piv = rref(M, q) if M else ([], [])
    free = [j for j in range(nv) if j not in piv]; N = []
    for f in free:
        v = [0] * nv; v[f] = 1
        for i, p in enumerate(piv): v[p] = (-R[i][f]) % q
        N.append(v)
    return N

def words(k):
    for L in range(k + 1):
        for w in itertools.product('AC', repeat=L): yield ''.join(w)

def colpoly(A, c, w, q, deg):
    n = len(c); x = np.ones(n, dtype=object); p = [1] + [0] * deg      # p: coefficients of t^0..t^deg
    for ch in reversed(w):
        if ch == 'C': x = np.array([(c[i] * x[i]) % q for i in range(n)], dtype=object); p = [0] + p[:-1]
        else:
            x = np.array([sum(A[i][j] * x[j] for j in range(n)) % q for i in range(n)], dtype=object)
            p = [0] + [p[j] * inv(j + 1, q) % q for j in range(deg)]
    return list(x), p

def T(A, c, k, s, q):
    """basis of T_k(s): list of (column, polynomial coefficients t^0..t^k)."""
    W = list(words(k)); cols = []; polys = []
    for w in W:
        x, p = colpoly(A, c, w, q, k); cols.append(x); polys.append(p)
    n = len(c)
    # coefficients alpha with sum alpha_w x_w = 0 on stages 1..s
    M = [[cols[w][i] for w in range(len(W))] for i in range(s)]
    N = nullspace(M, len(W), q)
    out = []
    for a in N:
        x = [sum(a[w] * cols[w][i] for w in range(len(W))) % q for i in range(n)]
        p = [sum(a[w] * polys[w][j] for w in range(len(W))) % q for j in range(k + 1)]
        out.append(x + p)
    R, _ = rref(out, q) if out else ([], [])
    return [(r[:n], r[n:]) for r in R]

if __name__ == '__main__':
    d = np.load(sys.argv[1]); q = int(d['q']); A = [[int(x) % q for x in r] for r in d['A']]; b = [int(x) % q for x in d['b']]
    c = [int(x) % q for x in d['c']]; n = len(c)
    assert all(sum(A[i]) % q == c[i] for i in range(n))
    Ar = [[(b[n - 1 - j] * A[n - 1 - j][n - 1 - i] * inv(b[n - 1 - i], q)) % q if b[n - 1 - i] else None for j in range(n)] for i in range(n)]
    print('q', q, 'nodes', c, 'b zero at', [i + 1 for i in range(n) if b[i] == 0])
    for k, s in [(5, 11), (6, 12), (7, 12), (7, 15), (6, 14), (6, 13)]:
        Ts = T(A, c, k, s, q)
        print('left  T_%d(%d): dim %d, polynomials %s' % (k, s, len(Ts), [p for x, p in Ts]))

def rowpoly(A, c, b, w, q, deg):
    """row b w and its polynomial in t' = 1-t: read w left to right, A -> J' (integral in t' from 0), C -> (1-t')."""
    n = len(c); y = list(b); p = [1] + [0] * deg
    for ch in w:
        if ch == 'C': y = [(y[i] * c[i]) % q for i in range(n)]; p = [(p[j] - (p[j - 1] if j else 0)) % q for j in range(deg + 1)]
        else:
            y = [sum(y[i] * A[i][j] for i in range(n)) % q for j in range(n)]
            p = [0] + [p[j] * inv(j + 1, q) % q for j in range(deg)]
    return y, p

def Tright(A, c, b, k, s, q):
    """basis of T'_k(s): rows of hat-E_k that vanish on the stages n-s+1..n (reflected 1..s), with polynomials in t'."""
    n = len(c); W = list(words(k)); rows = []; polys = []
    for w in W:
        y, p = rowpoly(A, c, b, w, q, k); rows.append(y); polys.append(p)
    M = [[rows[w][i] for w in range(len(W))] for i in range(n - s, n)]
    N = nullspace(M, len(W), q); out = []
    for a in N:
        y = [sum(a[w] * rows[w][i] for w in range(len(W))) % q for i in range(n)]
        p = [sum(a[w] * polys[w][j] for w in range(len(W))) % q for j in range(k + 1)]
        out.append(y + p)
    R, _ = rref(out, q) if out else ([], [])
    return [(r[:n], r[n:]) for r in R]

def Bform(f, g, q):
    """int_0^1 f(t) g(1-t) dt for coefficient lists (t^0..), over F_q (needs deg f + deg g + 1 < q)."""
    from math import factorial
    s = 0
    for i, a in enumerate(f):
        for j, bb in enumerate(g):
            if a and bb: s += a * bb * factorial(i) * factorial(j) * inv(factorial(i + j + 1), q)
    return s % q

if __name__ == '__main__':
    for k, s in [(5, 11), (6, 12), (7, 12), (7, 15), (6, 14), (6, 13)]:
        Ts = Tright(A, c, b, k, s, q)
        print('right T_%d(%d): dim %d, polynomials %s' % (k, s, len(Ts), [p for x, p in Ts]))
    Jp = lambda p: [0] + [p[j] * inv(j + 1, q) % q for j in range(len(p))]
    tp = lambda p: [0] + list(p)
    v0 = T(A, c, 5, 11, q)[0][1]; v0r = Tright(A, c, b, 5, 11, q)[0][1]
    o = Jp(v0); orr = Jp(v0r)
    H = [o, tp(o), tp(tp(o)), Jp(o), tp(Jp(o)), Jp(Jp(o))]
    print('v0 =', v0, " v0' =", v0r)
    print('products of o\' with o, to, t^2 o, Jo, tJo, J^2 o:', [Bform(h, orr, q) for h in H])
    # is o = J v0 in T_6(12)?  is (t-w) v0 in T_6(12) for some w?
    U = [p for x, p in T(A, c, 6, 12, q)]
    def inspan(v, S):
        R1, _ = rref(S, q); R2, _ = rref(S + [v], q); return len(R1) == len(R2)
    print('J v0 in T_6(12):', inspan((o + [0] * 8)[:7], U), '; w with (t-w) v0 in T_6(12):',
          [w for w in range(q) if inspan(([(x - w * y) % q for x, y in zip(tp(v0) + [0], v0 + [0, 0])] + [0] * 7)[:7], U)])
