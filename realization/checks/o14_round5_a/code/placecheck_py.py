"""Second, independent implementation (pure Python, laptop) of the degree-one place test of round5.md
"Tests on both reflected eigenlines": p = 1000003, D = root of F mod p. Every division is checked to be by
a nonzero residue. Inputs: ws/C_iajson.txt (curve terms "i j coeff"), the decompressed certificate
(identity.txt: H, then U_0..U_17), ia-eliminant.txt (F).
Usage: python3 placecheck_py.py C_terms identity.txt eliminant D0"""
import sys
from fractions import Fraction
from math import factorial
p = 1000003
def inv(x):
    x %= p
    assert x, "division by zero residue"
    return pow(x, p - 2, p)
def fr(q):  # rational -> residue
    q = Fraction(q); return q.numerator % p * inv(q.denominator) % p

Cterms = [tuple(map(int, l.split())) for l in open(sys.argv[1])]
rows = [list(map(int, l.split())) for l in open(sys.argv[2])]
H, U = rows[0], rows[1:]
F = list(map(int, open(sys.argv[3]).read().split()))
D = int(sys.argv[4]) % p
ev = lambda co, x: sum(c * pow(x, k, p) for k, c in enumerate(co)) % p
print("F(D) mod p =", ev(F, D), "; F'(D) mod p =", sum(k * c * pow(D, k - 1, p) for k, c in enumerate(F) if k) % p)
C = [0] * 19
for i, j, v in Cterms: C[j] = (C[j] + v * pow(D, i, p)) % p
Uv = [ev(U[j], D) for j in range(18)]
T = (C[18] * Uv[16] - C[17] * Uv[17]) * inv(C[18] * Uv[17]) % p
print("t* =", T, "; C(D,t*) =", ev(C, T), "; U(D,t*) =", ev(Uv, T), "; C_T(D,t*) =", sum(j * C[j] * pow(T, j - 1, p) for j in range(1, 19)) % p)
assert ev(C, T) == 0
# source quantities (bb/README I-alpha; identical to ia.json and to my Julia derivation)
Dn, Tn = D, T
assert Dn * Tn * (Dn - 1) * (Tn - 1) * (Dn - Tn) % p
s = (-6*Dn*Tn + 10*Dn + 10*Tn - 14) * inv(Dn - 1) % p
beta = (-12*Dn*Dn*Tn + 12*Dn*Dn + 42*Dn*Tn - 42*Dn - 42*Tn + 42) * inv(Dn - 1) % p
n = {j: j * (j - 1) for j in range(3, 7)}
def row(j, lo, mid, hi):
    return (j*(j-1)*Dn*Tn*lo + j*(Dn*s - (j+1)*(Dn+Tn))*mid + ((j+1)*(j+2-s) - beta)*hi) % p
assert row(5, n[3], n[4], n[5]) == 0 and row(6, n[4], n[5], n[6]) == 0
for j in (4, 3, 2):
    n[j-2] = -row(j, 0, n[j-1], n[j]) * inv(j*(j-1)*Dn*Tn) % p
# pairing
B = lambda a, b: fr(Fraction(factorial(a) * factorial(b), factorial(a + b + 1)))
def pair(f, g): return sum(f[a] * g[b] * B(a, b) for a in range(len(f)) for b in range(len(g)) if f[a] and g[b]) % p
def deriv(f): return [k * f[k] % p for k in range(1, len(f))] or [0]
def tmul(f): return [0] + list(f)
def Jint(f): return [0] + [f[k] * inv(k + 1) % p for k in range(len(f))]
def add(f, g):
    m = max(len(f), len(g)); f = list(f) + [0] * (m - len(f)); g = list(g) + [0] * (m - len(g))
    return [(a + b) % p for a, b in zip(f, g)]
def sc(a, f): return [a * x % p for x in f]
# kernel polynomial K: K in span(t..t^7), B(K,t^j)=0 j=1..6, K'(0)=1 (solve over Q exactly)
def solveQ(M, r):
    n_ = len(M); A = [list(map(Fraction, M[i])) + [Fraction(r[i])] for i in range(n_)]
    for c in range(n_):
        piv = next(i for i in range(c, n_) if A[i][c]); A[c], A[piv] = A[piv], A[c]
        A[c] = [x / A[c][c] for x in A[c]]
        for i in range(n_):
            if i != c and A[i][c]: A[i] = [x - A[i][c] * y for x, y in zip(A[i], A[c])]
    return [A[i][n_] for i in range(n_)]
Mk = [[1 if a == 1 else 0 for a in range(1, 8)]] + [[Fraction(factorial(a) * factorial(j), factorial(a + j + 1)) for a in range(1, 8)] for j in range(1, 7)]
Kq = [Fraction(0)] + solveQ(Mk, [1, 0, 0, 0, 0, 0, 0])
Kp = [fr(x) for x in Kq]; Kd = deriv(Kp)
kappa = fr(sum(Kq[a] * Fraction(1, a + 1) for a in range(8)))   # B(K,1) = int K
print("K' =", [str(a * Kq[a]) for a in range(1, 8)], " kappa = 1/56:", kappa == fr(Fraction(1, 56)))
# moment matrix and inverse (exact)
Mm = [[Fraction(factorial(i) * factorial(j), factorial(i + j + 2)) for j in range(1, 7)] for i in range(1, 7)]
Minv = [solveQ(Mm, [1 if k == j else 0 for k in range(6)]) for j in range(6)]   # columns
Minv = [[fr(Minv[j][i]) for j in range(6)] for i in range(6)]
# scale polynomials in c (coefficient lists, ascending) mod p
def polmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % p
    return r
def poladd(a, b): return add(a, b)
def fcoef(i):  # f_i(c) = sum_j Minv[i][j] c^j n_j  (i = 1..6)
    co = [0] * 7
    for j in range(1, 7): co[j] = Minv[i - 1][j - 1] * n[j] % p
    return co
theta = n[0]
P = [(-theta) % p]
for i in range(1, 7): P = poladd(P, sc(inv((i + 1) * (i + 2)), fcoef(i)))
Jf1 = [0]
for i in range(1, 7): Jf1 = poladd(Jf1, sc(inv(i + 1), fcoef(i)))
f1 = fcoef(1)
Q = [((Dn * ((s - 2) * theta) - 2 * Tn * theta - (2 * (s - 3) + beta) * n[1])) % p]
Q = poladd(Q, sc(Dn, polmul([0, Tn], Jf1)))
Q = poladd(Q, sc(Dn * kappa % p, polmul([1, (-Tn) % p], f1)))
def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] % p == 0: a.pop()
    return a
def polgcd(a, b):
    a, b = trim(a), trim(b)
    while not (len(b) == 1 and b[0] == 0):
        # a mod b
        a = list(a)
        while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
            q = a[-1] * inv(b[-1]) % p; sh = len(a) - len(b)
            for k in range(len(b)): a[sh + k] = (a[sh + k] - q * b[k]) % p
            a = trim(a)
            if len(a) < len(b) or (len(a) == 1 and a[0] == 0): break
        a, b = b, a
    return a
P, Q = trim(P), trim(Q)
g = polgcd(P, Q)
print("deg P =", len(P) - 1, "(lc nonzero)", "; deg Q =", len(Q) - 1, "; deg gcd =", len(g) - 1)
assert len(g) == 2
c = (-g[0]) * inv(g[1]) % p
print("c =", c)
z = (1 - c * Tn) % p; y = (1 - c * Dn) % p
m = [pow(c, j, p) * n[j] % p for j in range(1, 7)]
f = [0] + [sum(Minv[i][j] * m[j] for j in range(6)) % p for i in range(6)]
def Dz(f, z):
    fp = deriv(f)
    return add(add(tmul(fp), sc(-z, fp)), sc(z * fp[0], Kd))
v = Dz(f, z); u = add(v, sc(s, f))
chk = add(add(Dz(u, y), u), sc(-beta, f))
print("source identity (D_y+I)(D_z f + s f) = beta f:", not any(chk))
# opposite plane: kernel of the 4x6 matrix (rows f, v, Jf, Jv: bb/README version, differs from my Julia rows)
mono = lambda j: [0] * j + [1]
A = [[pair(r, mono(j)) for j in range(1, 7)] for r in (f, v, Jint(f), Jint(v))]
def rref(M):
    M = [list(r) for r in M]; piv = []; r = 0
    for col in range(len(M[0])):
        k = next((i for i in range(r, len(M)) if M[i][col]), None)
        if k is None: continue
        M[r], M[k] = M[k], M[r]; iv = inv(M[r][col]); M[r] = [x * iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col]: M[i] = [(x - M[i][col] * yv) % p for x, yv in zip(M[i], M[r])]
        piv.append(col); r += 1
    return M, piv
R, piv = rref(A); assert len(piv) == 4
free = [j for j in range(6) if j not in piv]
print("pivot columns", [x + 1 for x in piv], "free", [x + 1 for x in free])
Nb = []
for fj in free:
    vec = [0] * 7; vec[fj + 1] = 1
    for i, k in enumerate(piv): vec[k + 1] = (-R[i][fj]) % p
    Nb.append(vec)
src = [f, v]
Hm = [[(pair(deriv(Nb[i]), src[j]) - kappa * deriv(Nb[i])[0] * deriv(src[j])[0]) % p for j in range(2)] for i in range(2)]
Tm = [[pair(tmul(deriv(Nb[i])), src[j]) for j in range(2)] for i in range(2)]
dH = (Hm[0][0] * Hm[1][1] - Hm[0][1] * Hm[1][0]) % p; idH = inv(dH)
Hi = [[Hm[1][1] * idH % p, -Hm[0][1] * idH % p], [-Hm[1][0] * idH % p, Hm[0][0] * idH % p]]
mm = lambda X, Y: [[sum(X[i][k] * Y[k][j] for k in range(2)) % p for j in range(2)] for i in range(2)]
L = mm(Tm, Hi)
Sm = []
for i in range(2):
    LN = add(sc(L[i][0], Nb[0]), sc(L[i][1], Nb[1])); dLN = deriv(LN)
    w = add(add(add(tmul(deriv(Nb[i])), Nb[i]), sc(-1, dLN)), sc(dLN[0], Kd))
    w = w + [0] * (8 - len(w))
    coords = [w[fj + 1] for fj in free]          # complementary coordinates (Nb has unit vectors there)
    resid = add(w, add(sc(-coords[0], Nb[0]), sc(-coords[1], Nb[1])))
    assert not any(resid), "membership"
    Sm.append(coords)
tS = (Sm[0][0] + Sm[1][1]) % p; LS = mm(L, Sm); bS = (LS[0][0] + LS[1][1]) % p
tau = ((bS - tS * L[0][0]) * (bS - tS * L[1][1]) - tS * tS * L[0][1] * L[1][0]) % p
print("membership ok; tau =", tau, "; t =", tS)
w_ = bS * inv(tS) % p; Y_ = (L[0][0] + L[1][1] - w_) % p
assert (w_ - Y_) % p
print("eigenvalues w = b/t =", w_, ", Y =", Y_)
def lefteig(mu):
    x = [(-L[1][0]) % p, (L[0][0] - mu) % p]
    if not any(x): x = [(L[1][1] - mu) % p, (-L[0][1]) % p]
    assert not ((x[0] * (L[0][0] - mu) + x[1] * L[1][0]) % p) and not ((x[0] * L[0][1] + x[1] * (L[1][1] - mu)) % p)
    g = add(sc(x[0], Nb[0]), sc(x[1], Nb[1]))
    return sc(inv(g[1]), g)
gw, gY = lefteig(w_), lefteig(Y_)
def IIbeta(mo):    # mo[1..6]; polynomials in X as coefficient lists
    h = [[mo[j + 1], (-mo[j]) % p] for j in range(1, 6)]   # h_j = m_{j+1} - X m_j, j=1..5 -> h[0..4]
    h1, h2, h3, h4, h5 = h
    Dd = add(polmul(h1, h3), sc(-1, polmul(h2, h2))); Sd = add(polmul(h1, h4), sc(-1, polmul(h2, h3)))
    Pd = add(polmul(h2, h4), sc(-1, polmul(h3, h3)))
    r = add(add(polmul(Dd, h5), sc(-1, polmul(Sd, h4))), polmul(Pd, h3))
    Aq = add(sc(6, polmul(Dd, h5)), sc(-10, polmul(Pd, h3))); Bq = add(sc(-15, polmul(Dd, h4)), sc(10, polmul(Sd, h3)))
    G = add(add(sc(4 * mo[6], Dd), sc(-6 * mo[5], Sd)), sc(10 * mo[4], Pd))
    E = add(add(sc(-3 * mo[5], Dd), sc(5 * mo[4], Sd)), sc(-10 * mo[3], Pd))
    q = add(polmul(Aq, E), sc(-1, polmul(Bq, G)))
    return trim(r), trim(q)
for label, ms, md, g, go in (("w=b/t simple", w_, Y_, gw, gY), ("other simple", Y_, w_, gY, gw)):
    Dg = Dz(g, ms)
    # s' with Dg + s' g proportional to go
    sp = None
    for a in range(2, 7):
        for b in range(a + 1, 7):
            det = (g[a] * (-go[b]) - (-go[a]) * g[b]) % p
            if det:
                # [g_a -go_a; g_b -go_b] [s; lam] = [-Dg_a; -Dg_b]
                sp = ((-Dg[a]) * (-go[b]) - (-go[a]) * (-Dg[b])) * inv(det) % p; break
        if sp is not None: break
    vp = add(Dg, sc(sp, g)); vp = vp + [0] * (8 - len(vp)); go8 = go + [0] * (8 - len(go))
    prop = all((vp[a] * go8[b] - vp[b] * go8[a]) % p == 0 for a in range(8) for b in range(8))
    joint = all(pair(op(a), d) == 0 for a in (f, v) for d in (g, vp) for op in (lambda x: x, tmul, Jint))
    lhs = add(Dz(vp, md), vp); betap = lhs[1]
    scal_ok = not any(add(lhs, sc(-betap, g)))
    mo = [None] + [pair(Jint(g), mono(j)) for j in range(1, 7)]
    r, q = IIbeta(mo)
    gg = polgcd(r, q)
    print(f"[{label}] v' on other eigenline: {prop}; twelve joint moments: {joint}; opposite scalar identity: {scal_ok}; "
          f"deg r = {len(r)-1}; deg q = {len(q)-1}; deg gcd(r,q) = {len(gg)-1}")
    roots = [x for x in range(p) if ev(r, x) == 0] if len(sys.argv) > 5 else []
    if roots: print("   deletion control: roots of r alone in F_p:", roots, "; q there:", [ev(q, x) for x in roots])
