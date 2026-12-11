"""Right-side (column) and left-side (row) data of the cut-word framework at stored methods.

Usage: python3 rightside.py kmax method_file ...   (mpmath, 60 digits; run on the workstation)

Words w in the letters A, C (A = the RK matrix, C = diag(c)).
Columns: w 1, with polynomial phi(w 1): phi(1) = 1, phi(A x) = J phi(x) (integral from 0), phi(C x) = t phi(x).
Rows:    b u, with polynomial rho(b u): rho(b) = 1, rho(r A) = J* rho(r) (integral from t to 1),
         rho(r C) = t rho(r).  For the exact flow, b u w 1 = int_0^1 rho(b u) phi(w 1) dt.
E_k = span{w 1 : |w| <= k}, F_k = {sum l_w w 1 : sum l_w phi(w 1) = 0}  (right side; depends only on A, c).
R_j = span{b u : |u| <= j}, Fh_j = rows with polynomial zero (left side; depends on b too).
sep_k = dim of the polynomials of the combinations sum l_w w 1 that vanish (0 means unique polynomials).
Pairings: <R_j, F_k> and <Fh_j, E_k> vanish for a method of classical order p when j + k + 1 <= p
(b u w 1 is then exact).  For effective order they need not; their ranks are printed.
Also: the order-n parts of alpha - e on caterpillars (n = |u| + |w| + 2 vertices).
"""
import sys
import itertools
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 60
TOL = mp.mpf(10) ** -35


def read_method(path):
    A = {}; b = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] == 'a':
            A[(int(f[1]), int(f[2]))] = mp.mpf(f[3])
        elif f[0] == 'b':
            b[int(f[1])] = mp.mpf(f[2])
    s = max(b)
    M = [[A.get((i, j), mp.mpf(0)) for j in range(1, s + 1)] for i in range(1, s + 1)]
    return M, [b.get(i, mp.mpf(0)) for i in range(1, s + 1)]


# polynomials as lists of Fractions (coefficient of t^k)
def J(p):
    return [Fraction(0)] + [c / (k + 1) for k, c in enumerate(p)]


def Jstar(p):  # int_t^1 p = P(1) - P(t), P = J p
    P = J(p)
    tot = sum(P)
    return [tot - P[0]] + [-c for c in P[1:]]


def T(p):
    return [Fraction(0)] + list(p)


def rank(rows):
    if not rows or not rows[0]:
        return 0
    m = mp.matrix(rows)
    if m.rows > m.cols:
        m = m.T
    S = mp.svd_r(m, compute_uv=False)
    smax = max(abs(x) for x in S) if len(S) else 0
    if smax == 0:
        return 0
    return sum(1 for x in S if abs(x) > TOL * max(1, smax))


def nullspace(rows, ncols):
    """basis of {l : rows l = 0} for an exact rational matrix (list of lists of Fraction)."""
    R = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(R)) if R[i][c] != 0), None)
        if pr is None:
            continue
        R[r], R[pr] = R[pr], R[r]
        pv = R[r][c]
        R[r] = [x / pv for x in R[r]]
        for i in range(len(R)):
            if i != r and R[i][c] != 0:
                f = R[i][c]
                R[i] = [x - f * y for x, y in zip(R[i], R[r])]
        piv.append(c); r += 1
        if r == len(R):
            break
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fc in free:
        v = [Fraction(0)] * ncols
        v[fc] = Fraction(1)
        for i, pc in enumerate(piv):
            v[pc] = -R[i][fc]
        basis.append(v)
    return basis


def num_nullspace(cols_vecs):
    """numerical null space of the s x N matrix with columns cols_vecs: combinations l with sum l_w x_w = 0."""
    N = len(cols_vecs); s = len(cols_vecs[0])
    m = mp.matrix(max(s, N), N)              # zero rows appended so that V is N x N
    for j, x in enumerate(cols_vecs):
        for i in range(s):
            m[i, j] = x[i]
    U, S, V = mp.svd_r(m)
    smax = max(abs(x) for x in S)
    r = sum(1 for x in S if abs(x) > TOL * max(1, smax))
    return [[V[k, j] for j in range(N)] for k in range(r, N)]


def analyse(path, kmax):
    A, b = read_method(path)
    s = len(b)
    one = [mp.mpf(1)] * s
    c = [mp.fsum(r) for r in A]
    words = {0: [()]}
    for k in range(1, kmax + 1):
        words[k] = [w + (l,) for w in words[k - 1] for l in 'AC']
    # columns: w applied to 1; word letters applied right to left: w = (l1, ..., lk) means l1 l2 ... lk 1
    col = {(): one}; cpol = {(): [Fraction(1)]}
    row = {(): b}; rpol = {(): [Fraction(1)]}
    for k in range(1, kmax + 1):
        for w in words[k]:
            l, rest = w[0], w[1:]
            x = col[rest]
            if l == 'A':
                col[w] = [mp.fsum(A[i][j] * x[j] for j in range(s)) for i in range(s)]
                cpol[w] = J(cpol[rest])
            else:
                col[w] = [c[i] * x[i] for i in range(s)]
                cpol[w] = T(cpol[rest])
            # rows: u = (l1..lk) means b l1 l2 ... lk ; build from the left part
            l2, front = w[-1], w[:-1]
            r = row[front]
            if l2 == 'A':
                row[w] = [mp.fsum(r[i] * A[i][j] for i in range(s)) for j in range(s)]
                rpol[w] = Jstar(rpol[front])
            else:
                row[w] = [r[i] * c[i] for i in range(s)]
                rpol[w] = T(rpol[front])
    name = path.split('/')[-1]
    print('==', name, 's =', s, flush=True)

    def spaces(k, vec, pol):
        ws = [w for kk in range(k + 1) for w in words[kk]]
        X = [vec[w] for w in ws]
        P = [[(pol[w][d] if d < len(pol[w]) else Fraction(0)) for w in ws] for d in range(k + 1)]
        dimE = rank([[x[i] for x in X] for i in range(s)])
        Nl = nullspace(P, len(ws))           # combinations with polynomial zero
        Fvecs = [[mp.fsum(mp.mpf(l[j].numerator) / l[j].denominator * X[j][i] for j in range(len(ws)) if l[j] != 0)
                  for i in range(s)] for l in Nl]
        dimF = rank(Fvecs) if Fvecs else 0
        Mz = num_nullspace(X)                 # combinations with zero vector
        Ppol = [[mp.fsum(Mz[q][j] * (mp.mpf(P[d][j].numerator) / P[d][j].denominator) for j in range(len(ws)))
                 for d in range(k + 1)] for q in range(len(Mz))]
        sep = rank(Ppol) if Ppol else 0
        return dimE, dimF, sep, X, Fvecs, ws
    data = {}
    for k in range(0, kmax + 1):
        dE, dF, sep, X, Fv, ws = spaces(k, col, cpol)
        rE, rF, rsep, Xr, Frv, _ = spaces(k, row, rpol)
        data[k] = (X, Fv, Xr, Frv)
        print('k=%d  cols: dim E=%d dim F=%d sep=%d | rows: dim R=%d dim Fh=%d sep=%d' % (k, dE, dF, sep, rE, rF, rsep),
              flush=True)
    print('pairing ranks <R_j,F_k> / <Fh_j,E_k> / <Fh_j,F_k>  (rows j, columns k):')
    for j in range(0, kmax + 1):
        out = []
        for k in range(0, kmax + 1):
            X, Fv, Xr, Frv = data[k][0], data[k][1], data[j][2], data[j][3]
            def pr(R, Cc):
                if not R or not Cc:
                    return 0
                return rank([[mp.fsum(r[i] * x[i] for i in range(s)) for x in Cc] for r in R])
            out.append('%d/%d/%d' % (pr(Xr, Fv), pr(Frv, X), pr(Frv, Fv)))
        print('  j=%d: ' % j + '  '.join(out), flush=True)


if __name__ == '__main__':
    kmax = int(sys.argv[1])
    for path in sys.argv[2:]:
        analyse(path, kmax)
