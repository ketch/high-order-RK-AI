"""Order of Q_L along the central curve at the dependent (1,3) point P = (f0, g0),
f0 = w^2 t - 5 w t^2 + 5 t^3, over the roots of A = 2w-1 and of B = 66w^4-132w^3+84w^2-18w+1.
Exact arithmetic in K = Q[w]/(m) (m = A or B, irreducible over Q).  The central curve is smooth at P
(8x9 Jacobian of rank 8 in the affine coordinates f2..f5, four g coordinates, w; f1 fixed); one
coordinate s is a uniformizer; the other eight are solved as power series in s; Q_L is expanded.
Usage: charges_smooth.py A|B order"""
import sys
from fractions import Fraction as Fr
import sympy as sp
from forms import w
from cuts import central_matrices, fv, gv
from forms import B as Bpair, J as Jint, pmul, lin

which = sys.argv[1]; K = int(sys.argv[2])
mpoly = {'A': [Fr(-1, 2), Fr(1)], 'B': [Fr(c, 66) for c in [1, -18, 84, -132, 66]]}[which]   # monic, ascending
n = len(mpoly) - 1
# --- arithmetic in K = Q[w]/(m), elements: tuples of n Fractions (ascending powers of the root W)
def kmul(a, b):
    r = [Fr(0)] * (2 * n - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: r[i + j] += x * y
    for d in range(2 * n - 2, n - 1, -1):
        c = r[d]
        if c:
            for i in range(n + 1): r[d - n + i] -= c * mpoly[i]
    return tuple(r[:n])
def kadd(a, b): return tuple(x + y for x, y in zip(a, b))
def ksub(a, b): return tuple(x - y for x, y in zip(a, b))
def kc(c): return tuple([Fr(c)] + [Fr(0)] * (n - 1))
Z = kc(0); ONE = kc(1)
Wr = tuple([Fr(0), Fr(1)] + [Fr(0)] * (n - 2)) if n > 1 else (-mpoly[0],)
def kinv(a):
    # solve a*x = 1 by linear algebra on the multiplication matrix
    M = sp.Matrix(n, n, lambda i, j: sp.Rational(kmul(a, tuple(Fr(1) if k == j else Fr(0) for k in range(n)))[i]))
    x = M.LUsolve(sp.Matrix([1] + [0] * (n - 1)))
    return tuple(Fr(int(sp.fraction(v)[0]), int(sp.fraction(v)[1])) for v in x)
def kpoly(coeffs_in_w):   # rational polynomial in w (ascending list) evaluated at the root
    r = Z; pw = ONE
    for c in coeffs_in_w:
        r = kadd(r, kmul(kc(c), pw)); pw = kmul(pw, Wr)
    return r
# --- series in s with K coefficients, truncated at order K
def smul(a, b):
    r = [Z] * K
    for i in range(K):
        if a[i] != Z:
            for j in range(K - i):
                if b[j] != Z: r[i + j] = kadd(r[i + j], kmul(a[i], b[j]))
    return r
def sadd(a, b): return [kadd(x, y) for x, y in zip(a, b)]
def ssub(a, b): return [ksub(x, y) for x, y in zip(a, b)]
def sconst(k): return [k] + [Z] * (K - 1)
def sscale(k, a): return [kmul(k, x) for x in a]

Ms = central_matrices()
def wpoly(expr):
    P = sp.Poly(expr, w)
    return [Fr(int(sp.fraction(P.coeff_monomial(w**e))[0]), int(sp.fraction(P.coeff_monomial(w**e))[1])) for e in range(3)]
Mw = [[[wpoly(M[i, j]) for j in range(5)] for i in range(5)] for M in Ms]   # coefficient lists in w

f0 = [kmul(Wr, Wr), kmul(kc(-5), Wr), kc(5), Z, Z]
# partner g0: kernel of the 8x5 matrix sum_i f0_i M_k[i][j](W)
Lg = [[Z] * 5 for _ in range(8)]
for k in range(8):
    for j in range(5):
        acc = Z
        for i in range(5):
            if f0[i] != Z: acc = kadd(acc, kmul(f0[i], kpoly(Mw[k][i][j])))
        Lg[k][j] = acc
def kernel(rows, ncols):
    """kernel of a matrix over K by Gaussian elimination; returns list of basis vectors"""
    A = [list(r) for r in rows]; piv = []; r = 0
    for c in range(ncols):
        p_ = next((i for i in range(r, len(A)) if A[i][c] != Z), None)
        if p_ is None: continue
        A[r], A[p_] = A[p_], A[r]
        inv = kinv(A[r][c]); A[r] = [kmul(inv, x) for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != Z:
                fct = A[i][c]; A[i] = [ksub(x, kmul(fct, y)) for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fcol in free:
        v = [Z] * ncols; v[fcol] = ONE
        for i, pc in enumerate(piv): v[pc] = ksub(Z, A[i][fcol])
        basis.append(v)
    return basis, piv
ker, _ = kernel(Lg, 5)
print(f'[X] {which}: partner kernel dimension at P:', len(ker))
g0 = ker[0]
gi = next(j for j in range(5) if g0[j] != Z); g0 = [kmul(kinv(g0[gi]), x) for x in g0]
# coordinates: f2..f5 (4), g_j for j != gi (4), w  -> 9; equations: 8 central forms
def evalE(vals):
    """vals: 9 series; returns 8 series"""
    F = [sconst(f0[0])] + [sadd(sconst(f0[i]), vals[i - 1]) for i in range(1, 5)]
    G = []; t = 4
    for j in range(5):
        if j == gi: G.append(sconst(g0[j]))
        else: G.append(sadd(sconst(g0[j]), vals[t])); t += 1
    ws = sadd(sconst(Wr), vals[8])
    w2 = smul(ws, ws)
    out = []
    for k in range(8):
        tot = [Z] * K
        for i in range(5):
            for j in range(5):
                c = Mw[k][i][j]
                if any(c):
                    coef = sadd(sadd(sconst(kc(c[0])), sscale(kc(c[1]), ws)), sscale(kc(c[2]), w2))
                    tot = sadd(tot, smul(coef, smul(F[i], G[j])))
        out.append(tot)
    return out, F, G, ws
# Jacobian at P (linear parts)
Jm = [[Z] * 9 for _ in range(8)]
for c in range(9):
    vals = [[Z] * K for _ in range(9)]; vals[c] = [Z, ONE] + [Z] * (K - 2)
    E, _, _, _ = evalE(vals)
    E0, _, _, _ = evalE([[Z] * K for _ in range(9)])
    assert all(e[0] == Z for e in E0), 'P not on the central fibre'
    for k in range(8): Jm[k][c] = E[k][1]
kerJ, piv = kernel(Jm, 9)
print(f'[X] {which}: P lies on the eight central forms; Jacobian rank 8 (smooth point of the curve):', len(kerJ) == 1)
c = next(cc for cc in range(9) if cc not in piv)
cols = [cc for cc in range(9) if cc != c]
# invert the 8x8 block by solving with unit vectors
def solve8(rhs):
    A = [[Jm[k][cc] for cc in cols] + [rhs[k]] for k in range(8)]
    for col in range(8):
        p_ = next(i for i in range(col, 8) if A[i][col] != Z)
        A[col], A[p_] = A[p_], A[col]
        inv = kinv(A[col][col]); A[col] = [kmul(inv, x) for x in A[col]]
        for i in range(8):
            if i != col and A[i][col] != Z:
                fct = A[i][col]; A[i] = [ksub(x, kmul(fct, y)) for x, y in zip(A[i], A[col])]
    return [A[i][8] for i in range(8)]
u = [[Z] * K for _ in range(8)]
s = [Z, ONE] + [Z] * (K - 2)
for it in range(K + 1):
    vals = [None] * 9; vals[c] = s
    for t, cc in enumerate(cols): vals[cc] = u[t]
    E, F, G, ws = evalE(vals)
    for order in range(K):
        pass
    # Newton-like fixed point: u <- u - J8^{-1} E, coefficientwise in s
    corr = [[Z] * K for _ in range(8)]
    for order in range(K):
        sol = solve8([E[k][order] for k in range(8)])
        for t in range(8): corr[t][order] = sol[t]
    u = [ssub(u[t], corr[t]) for t in range(8)]
vals = [None] * 9; vals[c] = s
for t, cc in enumerate(cols): vals[cc] = u[t]
E, F, G, ws = evalE(vals)
print(f'[X] {which}: branch solves the eight forms to order s^{K - 1}:', all(all(x == Z for x in e) for e in E))
# Q_L by the 4x4 formula
gsym = {jj + 1: gv[jj] for jj in range(5)}
mc = []
for i in range(5):
    mi = sp.expand(Bpair(Jint(Jint({i + 1: sp.Integer(1)})), pmul(lin(1 - w), gsym)))
    mc.append([(sp.Poly(mi, gv[jj], w).coeff_monomial(gv[jj]), sp.Poly(mi, gv[jj], w).coeff_monomial(gv[jj] * w)) for jj in range(5)])
q_ = lambda r: kc(Fr(int(sp.fraction(r)[0]), int(sp.fraction(r)[1])))
m = []
for i in range(5):
    acc = [Z] * K
    for jj in range(5):
        coef = sadd(sconst(q_(mc[i][jj][0])), sscale(q_(mc[i][jj][1]), ws))
        acc = sadd(acc, smul(coef, G[jj]))
    m.append(acc)
a = F; a4 = a[4]
neg = lambda x: ssub([Z] * K, x)
b = neg(sadd(sadd(smul(a[0], m[1]), smul(a[1], m[2])), sadd(smul(a[2], m[3]), smul(a[3], m[4]))))
dd = ssub(neg(smul(a4, sadd(sadd(smul(a[0], m[2]), smul(a[1], m[3])), smul(a[2], m[4])))), smul(a[3], b))
Mx = [[m[0], m[1], m[2], smul(a4, m[3])], [m[1], m[2], m[3], smul(a4, m[4])], [m[2], m[3], m[4], b], [smul(a4, m[3]), smul(a4, m[4]), b, dd]]
from itertools import permutations
det = [Z] * K
for perm in permutations(range(4)):
    sgn = 1
    for i in range(4):
        for k in range(i + 1, 4):
            if perm[i] > perm[k]: sgn = -sgn
    tt = sconst(ONE)
    for i in range(4): tt = smul(tt, Mx[i][perm[i]])
    det = sadd(det, tt) if sgn > 0 else ssub(det, tt)
order = next((i for i in range(K) if det[i] != Z), None)
print(f'[X] {which}: order of Q_L along the curve at the (1,3) point:', order if order is not None else f'>= {K}', f'(series to s^{K - 1})')
