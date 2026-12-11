"""Own, independent recomputation of the endpoint orders of round4.md (table "Row e d N Q I_L I_R").

Input: the integer cover file `integer-system` (P = 2 H_f m, U_i, V_j, H = H_g; validated by
own_cover_checks.py C1-C4).  Everything else is written here from the definitions:
  * Newton-Puiseux tree at w = 0 (same algorithm as own_cover_checks.py C6),
  * the Puiseux series Y(t) over K = Q[a]/(L), L the terminal edge factor, by Newton iteration,
  * the normalized shapes f = U(Y)/P_Y(Y), g = V(Y)/(H_g P_Y(Y)) as power series in t (w = t^e),
  * moments S^L_i = B(t^i,(t'-(1-w))g), S^R_i = B(t^i,(t'-w)f), i = 1..7,
  * the 4x4 quartic Gram matrix of round3.md (left end, moments S^L, shape f),
  * the prefix pieces of interior/end_checks/README.md: H_j = S_{j+1} - G S_j, the cubic P_G from
    the signed cofactors of the 3x4 Hankel matrix (H_{1+i+j}), D = 2S(J^2 t^2 P_G),
    E = S(J^2 t P_G), U = 2H(J t^2 P_G), V = H(J t P_G), F = DV - EU, B = sum_k p_k D^k E^(3-k),
    J4 = det(S_{1+i+j})_{0<=i,j<=3}; built as polynomials in G (no interpolation),
  * orders of determinants by the pivot argument (valuation-minimal pivot, Schur complement known
    modulo t^N, an all-zero remainder of size r counted as r*N; flag 'exact' if fully resolved).
Lower bound for I = max(0, ord Res(F,B) - 3 ord Res(D,E) - 15 ord J4) when the two denominator
orders are exact, else 0.  Contributions: mixed d/e min(q, r), regular d/e min(l, r).
usage: python own_orders.py integer-system N_EXTRA [leaf indices]
"""
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial
import flint

Q = flint.fmpq_poly
t0 = time.time()

# ---------------------------------------------------------------- input
def read(fn):
    toks = open(fn).read().split(); pos = 0; mats = []
    for k in range(12):
        n, m = int(toks[pos]), int(toks[pos + 1]); pos += 2
        mats.append([[int(toks[pos + j*m + i]) for i in range(m)] for j in range(n)]); pos += n*m
    return mats
A = read(sys.argv[1])
NEXTRA = int(sys.argv[2])
only = list(map(int, sys.argv[3:]))
Pm, Um, Vm, H = A[0], A[1:6], A[6:11], A[11][0]
PY = [[(j + 1)*c for c in Pm[j + 1]] for j in range(40)]

# ---------------------------------------------------------------- Newton-Puiseux tree (own)
def val(p):
    for i, c in enumerate(p.coeffs()):
        if c != 0: return i
    return None
def shiftX(C, r):
    out = []
    for k in range(len(C)):
        s = Q([])
        for i in range(k, len(C)):
            if not C[i].is_zero(): s += C[i]*(comb(i, k)*r**(i - k))
        out.append(s)
    return out
def hull_edges(C, m):
    v = [None if C[i].is_zero() else val(C[i]) for i in range(m + 1)]
    assert v[m] == 0 and all(x is None or x > 0 for x in v[:m]), v
    pts = [(i, v[i]) for i in range(m + 1) if v[i] is not None]
    hull = []
    for p in pts:
        while len(hull) >= 2 and (hull[-1][1] - hull[-2][1])*(p[0] - hull[-1][0]) >= (p[1] - hull[-1][1])*(hull[-1][0] - hull[-2][0]):
            hull.pop()
        hull.append(p)
    return list(zip(hull, hull[1:]))
leaves = []
def follow(C, m, path):
    for (j, vj), (k, vk) in hull_edges(C, m):
        sl = Fr(vj - vk, k - j); l, h = sl.numerator, sl.denominator
        E = [0]*(k - j + 1)
        for i in range(j, k + 1):
            if not C[i].is_zero() and val(C[i]) == vj - (i - j)*sl:
                E[i - j] = C[i].coeffs()[val(C[i])]
        _, facs = Q(E).factor()
        for f, mu in facs:
            rec = path + [(l, h, f, mu)]
            if mu == 1:
                leaves.append(rec); continue
            assert h == 1 and f.degree() == 1
            rho = -f.coeffs()[0]/f.coeffs()[1]; depth = vj + j*l
            D = []
            for i in range(len(C)):
                cs = (C[i]*Q([0]*(i*l) + [1])).coeffs() if not C[i].is_zero() else []
                assert all(c == 0 for c in cs[:depth])
                D.append(Q(cs[depth:]))
            follow(shiftX(D, rho), mu, rec)
Cw = [Q(row) for row in Pm]
_, facs0 = Q([row[0] for row in Pm]).factor()
for f, m in facs0:
    if m == 1: leaves.append([(0, 1, f, 1)]); continue
    follow(shiftX(Cw, -f.coeffs()[0]/f.coeffs()[1]), m, [(0, 1, f, m)])
# order the leaves as in round4.log: by the level-0 root, then by path (only for printing)
print('tree: %d leaves, %d sheets (%.1fs)' % (len(leaves), sum(p[-1][2].degree() for p in leaves), time.time() - t0), flush=True)

# ---------------------------------------------------------------- K[[t]] arithmetic
class Field:
    def __init__(self, L):
        self.L = L; self.d = L.degree()
        # a^k for k = d .. 2d-2 in the basis 1..a^(d-1)
        self.red = {}
        for k in range(self.d, 2*self.d - 1):
            r = (Q([0]*k + [1]) % L).coeffs()
            self.red[k] = list(r) + [0]*(self.d - len(r))
    def inv_const(self, c):   # c: list of d rationals, returns inverse
        p = Q(c); g, s, _ = p.xgcd(self.L)
        assert g.degree() == 0 and g.coeffs()[0] != 0
        s = s / g.coeffs()[0]
        cs = list((s % self.L).coeffs()); return cs + [0]*(self.d - len(cs))
def tofq(x):
    if isinstance(x, Fr): return flint.fmpq(x.numerator, x.denominator)
    if isinstance(x, int): return flint.fmpq(x)
    return x
class Ser:
    """sum_{i<d} a^i A_i(t), truncated modulo t^n."""
    __slots__ = ('K', 'n', 'c')
    def __init__(self, K, n, comps):
        self.K, self.n = K, n
        self.c = [p.truncate(n) if p.length() > n else p for p in comps]
    @staticmethod
    def const(K, n, x):  # rational
        return Ser(K, n, [Q([tofq(x)])] + [Q([])]*(K.d - 1))
    def __add__(s, o):
        if not isinstance(o, Ser): o = Ser.const(s.K, s.n, o)
        n = min(s.n, o.n); return Ser(s.K, n, [a + b for a, b in zip(s.c, o.c)])
    __radd__ = __add__
    def __neg__(s): return Ser(s.K, s.n, [-a for a in s.c])
    def __sub__(s, o): return s + (-o if isinstance(o, Ser) else -tofq(o))
    def __rsub__(s, o): return (-s) + o
    def scale(s, q):
        q = tofq(q); return Ser(s.K, s.n, [a*q for a in s.c])
    def __mul__(s, o):
        if not isinstance(o, Ser): return s.scale(o)
        K = s.K; n = min(s.n, o.n); d = K.d
        prod = [Q([]) for _ in range(2*d - 1)]
        for i, a in enumerate(s.c):
            if a.is_zero(): continue
            for j, b in enumerate(o.c):
                if b.is_zero(): continue
                prod[i + j] += a.mul_low(b, n)
        for k in range(2*d - 2, d - 1, -1):
            if prod[k].is_zero(): continue
            for i, r in enumerate(K.red[k]):
                if r != 0: prod[i] += prod[k]*r
        return Ser(K, n, prod[:d])
    __rmul__ = __mul__
    def val(s):
        vs = [val(a) for a in s.c if not a.is_zero()]
        vs = [v for v in vs if v is not None and v < s.n]
        return min(vs) if vs else s.n
    def shift_up(s, k, n):
        return Ser(s.K, n, [a.left_shift(k) if k else a for a in s.c])
    def shift_down(s, k):
        return Ser(s.K, s.n - k, [a.right_shift(k) for a in s.c])
    def coeff(s, i):
        return [a.coeffs()[i] if a.length() > i else 0 for a in s.c]
    def inverse(s):
        assert s.val() == 0
        K = s.K; c0 = K.inv_const(s.coeff(0))
        x = Ser(K, 1, [Q([v]) for v in c0]); m = 1
        while m < s.n:
            m = min(2*m, s.n)
            x = Ser(K, m, x.c); sm = Ser(K, m, s.c)
            x = x*(2 - sm*x)
        return x
    def __truediv__(s, o):    # o must be a unit
        return s*o.inverse()

def wpoly_to_ser(K, n, coeffs, e):
    # polynomial in w (ascending integer coefficients), w = t^e, as a K-series
    cs = [0]*min(n, e*(len(coeffs) - 1) + 1)
    for i, c in enumerate(coeffs):
        if e*i < n: cs[e*i] = c
    return Ser(K, n, [Q(cs)] + [Q([])]*(K.d - 1))
def horner(K, n, rows, Y, e):
    acc = Ser(K, n, [Q([])]*K.d)
    for row in reversed(rows):
        acc = acc*Y + wpoly_to_ser(K, n, row, e)
    return acc

# ---------------------------------------------------------------- determinant orders (pivot argument)
def orderdet(M, N):
    """M: list of lists of Ser known mod t^N. Returns (lower bound, exact flag)."""
    a = [[x for x in row] for row in M]; n = len(a); total = 0
    for j in range(n):
        best = None
        for i in range(j, n):
            for k in range(j, n):
                v = a[i][k].val()
                if v < N and (best is None or v < best[0]): best = (v, i, k)
        if best is None:
            return total + (n - j)*N, False
        v, r, k = best; total += v
        a[j], a[r] = a[r], a[j]
        for row in a: row[j], row[k] = row[k], row[j]
        piv = a[j][j].shift_down(v); pinv = piv.inverse()
        for i in range(j + 1, n):
            if a[i][j].val() >= N: continue
            q = a[i][j].shift_down(v)*pinv          # known mod t^(N-v)
            for l in range(j + 1, n):
                # a[j][l] = t^v * (a[j][l]/t^v); the product q*a[j][l] is known mod t^N
                corr = (q*a[j][l].shift_down(v)).shift_up(v, N)
                a[i][l] = Ser(a[i][l].K, N, (a[i][l] - corr).c)
    return total, True

# ---------------------------------------------------------------- G-polynomials with K-series coefficients
def gadd(p, q):
    n = max(len(p), len(q)); out = []
    for i in range(n):
        if i < len(p) and i < len(q): out.append(p[i] + q[i])
        else: out.append(p[i] if i < len(p) else q[i])
    return out
def gmul(p, q):
    out = [None]*(len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            x = a*b; out[i + j] = x if out[i + j] is None else out[i + j] + x
    return out
def gscale(p, c): return [x.scale(c) for x in p]
def det3(m):
    return gadd(gadd(gmul(m[0][0], gadd(gmul(m[1][1], m[2][2]), gscale(gmul(m[1][2], m[2][1]), -1))),
                     gscale(gmul(m[0][1], gadd(gmul(m[1][0], m[2][2]), gscale(gmul(m[1][2], m[2][0]), -1))), -1)),
                gmul(m[0][2], gadd(gmul(m[1][0], m[2][1]), gscale(gmul(m[1][1], m[2][0]), -1))))
def pad(p, deg, zero):
    return p + [zero]*(deg + 1 - len(p))
def sylvester(f, g, m, n, zero):
    # f of formal degree m, g of formal degree n (ascending coefficient lists)
    f = pad(f, m, zero); g = pad(g, n, zero)
    assert len(f) == m + 1 and len(g) == n + 1, (len(f), m, len(g), n)
    S = [[zero for _ in range(m + n)] for _ in range(m + n)]
    for r in range(n):
        for i in range(m + 1): S[r][r + i] = f[m - i]
    for r in range(m):
        for i in range(n + 1): S[n + r][r + i] = g[n - i]
    return S

def invariant_orders(S, N):
    """S[1..7] (index 0 unused): returns (orders, exact flags) of Res(F,B), Res(D,E), J4."""
    K = S[1].K; zero = Ser(K, N, [Q([])]*K.d)
    Hj = {j: [S[j + 1], -S[j]] for j in range(1, 7)}          # H_j = S_{j+1} - G S_j (poly in G)
    rows = [[Hj[1 + i + j] for j in range(4)] for i in range(3)]
    p = []
    for k in range(4):
        m = [[rows[i][j] for j in range(4) if j != k] for i in range(3)]
        p.append(gscale(det3(m), (-1)**k))
    Dp = [zero]; Ep = [zero]; Up = [zero]; Vp = [zero]
    for k in range(4):
        Dp = gadd(Dp, [x*(S[k + 4].scale(Fr(2, (k + 3)*(k + 4)))) for x in p[k]])
        Ep = gadd(Ep, [x*(S[k + 3].scale(Fr(1, (k + 2)*(k + 3)))) for x in p[k]])
        Up = gadd(Up, gscale(gmul(p[k], Hj[k + 3]), Fr(2, k + 3)))
        Vp = gadd(Vp, gscale(gmul(p[k], Hj[k + 2]), Fr(1, k + 2)))
    F = gadd(gmul(Dp, Vp), gscale(gmul(Ep, Up), -1))
    D2, E2 = gmul(Dp, Dp), gmul(Ep, Ep)
    D3, E3 = gmul(D2, Dp), gmul(E2, Ep)
    Bp = gadd(gadd(gmul(p[3], D3), gmul(p[2], gmul(D2, Ep))), gadd(gmul(p[1], gmul(Dp, E2)), gmul(p[0], E3)))
    assert len(Dp) <= 4 and len(Ep) <= 4 and len(F) <= 8 and len(Bp) <= 13
    o1 = orderdet(sylvester(F, Bp, 7, 12, zero), N)
    o2 = orderdet(sylvester(Dp, Ep, 3, 3, zero), N)
    o3 = orderdet([[S[1 + i + j] for j in range(4)] for i in range(4)], N)
    return o1, o2, o3

def Bgram(i, j): return Fr(factorial(i)*factorial(j), factorial(i + j + 1))

# ---------------------------------------------------------------- one leaf
def leaf(path, N):
    L = path[-1][2]; d = L.degree()
    K = Field(L) if d > 1 else Field(Q([0, 1]))         # Q itself: a = 0 (d = 1 handled below)
    if d == 1: K.d = 1; K.red = {}
    alpha = [-L.coeffs()[0]/L.coeffs()[1]] if d == 1 else [0, 1] + [0]*(d - 2)
    e = path[-1][1]
    # rational prefix Y0(w) and exponent Kexp (Y = Y0(t^e) + t^Kexp X)
    if len(path) == 1:
        Y0 = Q([]); Kexp = 0
    else:
        r0 = -path[0][2].coeffs()[0]/path[0][2].coeffs()[1]
        coeffs = {0: r0}; s = 0
        for (l, h, f, mu) in path[1:-1]:
            s += l; coeffs[s] = -f.coeffs()[0]/f.coeffs()[1]
        Y0 = Q([coeffs.get(i, 0) for i in range(s + 1)]); Kexp = e*s + path[-1][0]
    precX = N + NEXTRA
    # R(t, X) = P(t^e, Y0(t^e) + t^Kexp X); coefficients needed to t^(D + precX)
    big = 4000
    Y0t = Q([Y0.coeffs()[i//e] if i % e == 0 else 0 for i in range(e*Y0.degree() + 1)]) if not Y0.is_zero() else Q([])
    Pt = [Q(sum(([c] + [0]*(e - 1) for c in row), [])) for row in Pm]
    pows = [Q([1])]
    for _ in range(40): pows.append(pows[-1].mul_low(Y0t, big) if not Y0t.is_zero() else Q([]))
    R = []
    for i in range(41):
        acc = Q([])
        for j in range(i, 41):
            if Pt[j].is_zero(): continue
            term = Pt[j] if j == i else Pt[j].mul_low(pows[j - i], big)
            acc += term*comb(j, i)
        acc = acc.left_shift(Kexp*i) if Kexp*i else acc
        R.append(acc.truncate(big))
    Dmin = min(val(r) for r in R if not r.is_zero())
    assert Dmin + precX < big
    R = [r.right_shift(Dmin) for r in R]
    # Newton iteration X in K[[t]]
    def Rser(n): return [Ser(K, n, [r] + [Q([])]*(K.d - 1)) for r in R]
    def ev(coefs, X):
        acc = coefs[-1]
        for c in reversed(coefs[:-1]): acc = acc*X + c
        return acc
    dR = [r*(i + 1) for i, r in enumerate(R[1:])]
    X = Ser(K, 1, [Q([c]) for c in alpha]); m = 1
    r0 = ev(Rser(1), X); assert r0.val() >= 1, 'alpha is not a root'
    d0 = ev([Ser(K, 1, [r] + [Q([])]*(K.d - 1)) for r in dR], X); assert d0.val() == 0, 'not simple'
    while m < precX:
        m = min(2*m, precX)
        X = Ser(K, m, X.c)
        X = X - ev(Rser(m), X)/ev([Ser(K, m, [r] + [Q([])]*(K.d - 1)) for r in dR], X)
    assert ev(Rser(precX), X).val() >= precX
    n = Kexp + precX
    Yn = Ser(K, n, [Y0t.truncate(n)] + [Q([])]*(K.d - 1)) + Ser(K, n, [c.left_shift(Kexp) if Kexp else c for c in X.c])
    PYv = horner(K, n, PY, Yn, e); v = PYv.val()
    Hg = wpoly_to_ser(K, n, H, e); assert Hg.val() == 0
    assert n - v >= N, ('precision', n, v, N)
    pyu = PYv.shift_down(v)
    f, g = [], []
    for i in range(5):
        u = horner(K, n, Um[i], Yn, e); assert u.val() >= v
        f.append(Ser(K, N, (u.shift_down(v)/pyu).c))
        vv = horner(K, n, Vm[i], Yn, e); assert vv.val() >= v
        g.append(Ser(K, N, (vv.shift_down(v)/(pyu*Hg)).c))
    w = wpoly_to_ser(K, N, [0, 1], e)
    one = Ser.const(K, N, 1)
    SL = [None] + [sum((g[j - 1]*(Bgram(i, j + 1)) - (one - w)*g[j - 1]*Bgram(i, j) for j in range(1, 6)), Ser.const(K, N, 0)) for i in range(1, 8)]
    SR = [None] + [sum((f[j - 1]*(Bgram(i, j + 1)) - w*f[j - 1]*Bgram(i, j) for j in range(1, 6)), Ser.const(K, N, 0)) for i in range(1, 8)]
    # quartic Gram matrix (round3.md), left end: a_i = f_{i+1}, m_i = S^L_{i+3}/((i+2)(i+3))
    a = f; mm = [SL[i + 3].scale(Fr(1, (i + 2)*(i + 3))) for i in range(5)]
    b = -sum((a[i]*mm[i + 1] for i in range(4)), Ser.const(K, N, 0))
    dd = -(a[4]*sum((a[i]*mm[i + 2] for i in range(3)), Ser.const(K, N, 0))) - a[3]*b
    M = [[mm[0], mm[1], mm[2], a[4]*mm[3]],
         [mm[1], mm[2], mm[3], a[4]*mm[4]],
         [mm[2], mm[3], mm[4], b],
         [a[4]*mm[3], a[4]*mm[4], b, dd]]
    qo, qex = orderdet(M, N)
    res = {}
    for name, S in (('L', SL), ('R', SR)):
        (n1, x1), (n2, x2), (n3, x3) = invariant_orders(S, N)
        low = max(0, n1 - 3*n2 - 15*n3) if (x2 and x3) else 0
        res[name] = (low, (n1, n2, n3), (x1, x2, x3))
    lim_f = [Ser(K, 1, x.c).coeff(0) for x in f]
    return dict(e=e, d=d, N=N, q=(qo, qex), L=res['L'], R=res['R'], f0=lim_f, v_PY=v, Kexp=Kexp)

PREC = [1, 1, 1, 1, 9, 3, 12, 8, 8, 11, 10, 22, 14, 12, 11, 13, 34, 22, 61]   # ChatGPT's working lengths, by their row
# map our leaves to ChatGPT's row numbers through the (level-0 root, path) signature in round4.log
import re, ast, os
rows_cg = {}
for line in open(os.environ['ROUND4_LOG']):
    mm = re.match(r'\[X\] place (\d+) successive .*? \[(.*)\]$', line.strip())
    if mm:
        rows_cg[str([tuple(x) for x in ast.literal_eval('[' + mm.group(2) + ']')])] = int(mm.group(1))
tot_mix = Fr(0); tot_reg = Fr(0)
for path in leaves:
    key = str([(l, h, tuple(int(c) for c in f.coeffs()), mu) for (l, h, f, mu) in path])
    row = rows_cg[key]        # every one of our leaves must be one of ChatGPT's 19 rows
    if only and row not in only: continue
    N = int(os.environ.get('NFACTOR', '1'))*PREC[row] + int(os.environ.get('NPLUS', '0'))
    out = leaf(path, N)
    q = out['q'][0]; l = out['L'][0]; r = out['R'][0]
    cm = Fr(out['d'], out['e'])*min(q, r); cr = Fr(out['d'], out['e'])*min(l, r)
    tot_mix += cm; tot_reg += cr
    print('row %s e=%d d=%d N=%d  Q>=%d%s  I_L>=%d %s %s  I_R>=%d %s %s  mixed %s regular %s  (v_PY=%d, Kexp=%d, f(0)=%s)  %.1fs' % (
        row, out['e'], out['d'], N, q, '' if not out['q'][1] else '(exact)', l, out['L'][1], out['L'][2], r, out['R'][1], out['R'][2],
        cm, cr, out['v_PY'], out['Kexp'], [str(x) for x in out['f0']], time.time() - t0), flush=True)
print('TOTAL mixed', tot_mix, 'regular', tot_reg)
