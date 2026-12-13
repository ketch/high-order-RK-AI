"""Per-node moving-fibre norms modulo p from the Singular multiplication matrices.

For each node w0 with chart algebra of dimension 70:
  Y = y(f) in the chart h(f) = 1; lam_j = Y at the ten constant-section points P_j.
  Pi = prod_j (Y - lam_j)^e_j; accept the node iff lam_j are distinct, the constant points
  lie in the chart, rank Pi = 40 and rank(Pi * prod_j (Y - lam_j)) = 40.
  On the 40-dimensional image of Pi (the moving summand) compute the determinants of
    Q_L(f, g, w0), Q_R(f, g, w0) = Q_L(g, f, 1 - w0), y(f), z(g)
  in the chart coordinates, i.e. the norms of Q_L(f/h(f), g/k(g)), Q_R(...), y(f)/h(f), z(g)/k(g).
Output lines: w0 status nuQL nuQR nuY nuZ.
Usage: fibre.py p matrices.txt out.txt [--mult]"""
import sys, json
from fractions import Fraction
from itertools import permutations
from flint import nmod_mat, nmod

p = int(sys.argv[1]); src = sys.argv[2]; dst = sys.argv[3]
report_mult = '--mult' in sys.argv
import os; d = json.load(open(os.environ.get('CENTRAL', 'central.json')))
h, k, yv, zv = (d['charts'][c] for c in 'hkyz')
md = lambda x: int(Fraction(x).numerator % p) * pow(int(Fraction(x).denominator % p), -1, p) % p
mom = [[(md(d['moments'][i][j][0]), md(d['moments'][i][j][1])) for j in range(5)] for i in range(5)]
E = {('L', j): j for j in range(1, 6)}; E.update({('R', j): j for j in range(1, 6)})   # multiplicities e_j
N = 70

def eye(n):
    return nmod_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)], p)

def scal(c, n):
    return nmod_mat(n, n, [c % p if i == j else 0 for i in range(n) for j in range(n)], p)

def lin_comb(coefs, mats, n):
    out = nmod_mat(n, n, p)
    for c, M in zip(coefs, mats):
        if c % p:
            out = out + M * (c % p)
    return out

def det4(Mx, n):
    """Determinant of a 4x4 matrix whose entries are commuting n x n matrices (Leibniz)."""
    tot = nmod_mat(n, n, p)
    for perm in permutations(range(4)):
        sgn = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if perm[i] > perm[j]: sgn = -sgn
        T = Mx[0][perm[0]] * Mx[1][perm[1]] * Mx[2][perm[2]] * Mx[3][perm[3]]
        tot = tot + T if sgn > 0 else tot - T
    return tot

def quartic_cut(F, Gm, wv, n):
    """Q_L(f, g, w) with a_i = F[i+1] (f coefficient operators), moments from g."""
    a = F
    m = [lin_comb([mom[i][j][0] + mom[i][j][1] * wv for j in range(5)], Gm, n) for i in range(5)]
    a4 = a[4]
    b = nmod_mat(n, n, p)
    for i in range(4): b = b - a[i] * m[i + 1]
    s = nmod_mat(n, n, p)
    for i in range(3): s = s + a[i] * m[i + 2]
    dd = (a4 * s) * (-1) - a[3] * b
    Mx = [[m[0], m[1], m[2], a4 * m[3]],
          [m[1], m[2], m[3], a4 * m[4]],
          [m[2], m[3], m[4], b],
          [a4 * m[3], a4 * m[4], b, dd]]
    return det4(Mx, n)

def colbasis(M):
    """Indices of pivot columns of M (via rref of M)."""
    R, r = M.rref()
    piv = []
    i = 0
    for j in range(M.ncols()):
        if i < r and int(R[i, j]) != 0:
            piv.append(j); i += 1
    return piv

def submat(M, rows, cols):
    return nmod_mat(len(rows), len(cols), [int(M[i, j]) for i in rows for j in cols], p)

cs = d['constant_sections']
def ptvals(c):
    fc = [md(x) for x in c['f']]; gc = [md(x) for x in c['g']]
    hf = sum(a * b for a, b in zip(h, fc)) % p; kg = sum(a * b for a, b in zip(k, gc)) % p
    yf = sum(a * b for a, b in zip(yv, fc)) % p
    return hf, kg, yf * pow(hf, -1, p) % p if hf else None

def process(w0, mats, fo):
    w0p = w0 % p
    I = eye(N)
    Mf = [None] + mats[0:4]; Mg = [None] + mats[4:8]
    Mf[0] = (I - lin_comb(h[1:], Mf[1:], N)) * pow(h[0], -1, p)
    Mg[0] = (I - lin_comb(k[1:], Mg[1:], N)) * pow(k[0], -1, p)
    Y = lin_comb(yv, Mf, N)
    lams = []
    for c in cs:
        hf, kg, lam = ptvals(c)
        if hf == 0 or kg == 0:
            fo.write(f'{w0} reject_chart\n'); return
        lams.append((lam, E[(c['side'], c['j'])]))
    if len(set(l for l, _ in lams)) != 10:
        fo.write(f'{w0} reject_lambda\n'); return
    if report_mult:
        for (lam, e), c in zip(lams, cs):
            A = Y - scal(lam, N); P_ = eye(N); dims = []
            for t in range(1, 8):
                P_ = P_ * A; dims.append(N - P_.rank())
            fo.write(f'# mult {w0} {c["side"]}{c["j"]} kernel dims of powers {dims}\n')
    Pi = eye(N)
    for lam, e in lams:
        A = Y - scal(lam, N)
        for _ in range(e): Pi = Pi * A
    Pi2 = Pi
    for lam, e in lams: Pi2 = Pi2 * (Y - scal(lam, N))
    r1, r2 = Pi.rank(), Pi2.rank()
    if not (r1 == 40 and r2 == 40):
        fo.write(f'{w0} reject_split {r1} {r2}\n'); return
    cols = colbasis(Pi)
    V = submat(Pi, list(range(N)), cols)                 # 70 x 40
    rows = colbasis(V.transpose())                       # 40 independent rows of V
    Vr_inv = submat(V, rows, list(range(40))).inv()
    def restrict(X):
        XV = X * V
        Xr = Vr_inv * submat(XV, rows, list(range(40)))
        assert V * Xr == XV, 'subspace not invariant'
        return Xr
    Fr = [restrict(X) for X in Mf]; Gr = [restrict(X) for X in Mg]
    nQL = quartic_cut(Fr, Gr, w0p, 40).det()
    nQR = quartic_cut(Gr, Fr, (1 - w0) % p, 40).det()
    nY = lin_comb(yv, Fr, 40).det()
    nZ = lin_comb(zv, Gr, 40).det()
    fo.write(f'{w0} ok {int(nQL)} {int(nQR)} {int(nY)} {int(nZ)}\n')

with open(src) as fi, open(dst, 'w') as fo:
    line = fi.readline()
    while line:
        tok = line.split()
        assert tok[0] == 'node'
        w0, dm = int(tok[1]), int(tok[2])
        if dm != 70:
            fo.write(f'{w0} reject_dim {dm}\n'); line = fi.readline(); continue
        mats = []
        for v in range(8):
            ent = [int(x) for x in fi.readline().strip().split(',')]
            mats.append(nmod_mat(N, N, [x % p for x in ent], p))
        process(w0, mats, fo)
        fo.flush()
        line = fi.readline()
