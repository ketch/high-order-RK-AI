"""Second check of o14_qi_E, 1.3 (f): a K[z]/(z^N)-point of the chart z = 1/Y, exact, by a different method.

K = Q[beta]/(mu), mu = the degree-12 factor of gcd(Res_c(W, lc_Y D), Res_c(W, lc_Y E)) (sympy; only a proposal:
everything is verified below).  c0 = common root of W(c, beta) and lc_Y D(c, beta) (Euclid in K[c], own code).
Instead of substituting series into the polynomials (o14_qi_E used Nemo's number fields and direct
substitution), this code computes the Taylor coefficients T[k][i][j] = coefficient of z^k u^i v^j of
P(z, c0 + u, beta + v), for k + i + j < N, and composes them with the series dc(z), db(z) (no constant term).
Arithmetic: Python integers, own representation of K (integer vectors in powers of beta' = lc(mu) beta, which
is a root of a monic integer polynomial, with one common denominator).

Usage: python3 series.py INPUT_FOLDER N [perturb]
"""
import sys, time
from fractions import Fraction as Fr
from math import comb
from polys import load, coeff_in
import sympy as sp

t0 = time.time()
folder, N = sys.argv[1], int(sys.argv[2])
perturb = len(sys.argv) > 3 and sys.argv[3] == "perturb"
W, D, E, R1, lcD = load(folder)
lcE = coeff_in(E, 0, 3)

# ---- mu (proposal by sympy) ----
cs, bs = sp.symbols("c b")
tos = lambda P: sum(v * cs ** e[1] * bs ** e[2] for e, v in P.items())
g = sp.gcd(sp.Poly(sp.resultant(tos(W), tos(lcD), cs), bs), sp.Poly(sp.resultant(tos(W), tos(lcE), cs), bs))
facs = sp.factor_list(g.as_expr())[1]
print("gcd(Res_c(W, lcD), Res_c(W, lcE)): degree %d, factors (degree, multiplicity): %s"
      % (g.degree(), [(sp.Poly(f, bs).degree(), m) for f, m in facs]))
muP = [sp.Poly(f, bs) for f, m in facs if sp.Poly(f, bs).degree() == 12]
assert len(muP) == 1
mu = [Fr(int(x)) for x in reversed(muP[0].all_coeffs())]          # ascending
DEG = 12
print("mu irreducible over Q (sympy factor_list): %s" % (len(sp.factor_list(muP[0].as_expr())[1]) == 1))

# ---- K arithmetic.  beta' = m beta (m = lc(mu)) is a root of the monic integer polynomial
# mup(x) = m^11 mu(x/m).  An element is (v, d): sum_i v[i] beta'^i / d, v integers, d > 0, gcd-normalized.
m_lc = int(mu[DEG])
assert all(x.denominator == 1 for x in mu)
mup = [int(mu[i]) * m_lc ** (DEG - 1 - i) for i in range(DEG)] + [1]
from math import gcd
def knorm(v, d):
    if d < 0: v, d = [-x for x in v], -d
    g = gcd(d, *v)
    if g > 1: v, d = [x // g for x in v], d // g
    return (v, d)
def kred_int(c):   # reduce an integer coefficient list (powers of beta') modulo the monic mup
    c = list(c)
    for k in range(len(c) - 1, DEG - 1, -1):
        t = c[k]
        if t:
            for j in range(DEG):
                c[k - DEG + j] -= t * mup[j]
    return c[:DEG] + [0] * (DEG - len(c))
def kmul(a, b):
    (u, d1), (w, d2) = a, b
    out = [0] * (2 * DEG - 1)
    for i, x in enumerate(u):
        if x:
            for j, y in enumerate(w):
                if y: out[i + j] += x * y
    return knorm(kred_int(out), d1 * d2)
def kadd(a, b):
    (u, d1), (w, d2) = a, b
    return knorm([x * d2 + y * d1 for x, y in zip(u, w)], d1 * d2)
def kscal(s, a):
    s = Fr(s); (u, d) = a
    return knorm([x * s.numerator for x in u], d * s.denominator)
def ksub(a, b): return kadd(a, kscal(-1, b))
KZ = ([0] * DEG, 1)
K1 = ([1] + [0] * (DEG - 1), 1)
def kiszero(a): return not any(a[0])
def kpoly(coeffs_asc):
    """rational polynomial in beta -> K: sum a_i beta^i = sum a_i m^(n-i) beta'^i / m^n"""
    cs = [Fr(x) for x in coeffs_asc]
    n = len(cs) - 1
    den = 1
    for x in cs: den = den * x.denominator // gcd(den, x.denominator)
    v = [int(x * den) * m_lc ** (n - i) for i, x in enumerate(cs)]
    return knorm(kred_int(v), den * m_lc ** n)
def to_beta(a):   # (v, d) -> list of Fractions, coefficients of beta^i
    v, d = a
    return [Fr(x * m_lc ** i, d) for i, x in enumerate(v)]
def kinv(a):
    """inverse by the extended Euclidean algorithm over Q (powers of beta'), checked by multiplication"""
    def trim(p):
        while p and p[-1] == 0: p.pop()
        return p
    r0, r1 = [Fr(x) for x in mup], trim([Fr(x, a[1]) for x in a[0]])
    s0, s1 = [], [Fr(1)]
    while len(r1) > 1:
        q = [Fr(0)] * (len(r0) - len(r1) + 1)
        r = list(r0)
        while len(r) >= len(r1) and r:
            t = r[-1] / r1[-1]; d = len(r) - len(r1); q[d] = t
            for j in range(len(r1)): r[d + j] -= t * r1[j]
            r = trim(r)
        qs = [Fr(0)] * (len(q) + len(s1))
        for i, x in enumerate(q):
            for j, y in enumerate(s1): qs[i + j] += x * y
        s = [Fr(0)] * max(len(s0), len(qs))
        for i, x in enumerate(s0): s[i] += x
        for i, x in enumerate(qs): s[i] -= x
        r0, r1, s0, s1 = r1, r, s1, trim(s)
    assert len(r1) == 1 and r1[0] != 0, "not invertible modulo mu"
    s1 = [x / r1[0] for x in s1]
    den = 1
    for x in s1: den = den * x.denominator // gcd(den, x.denominator)
    inv = knorm(kred_int([int(x * den) for x in s1]), den)
    assert kmul(inv, a) == K1
    return inv

beta = knorm([0, 1] + [0] * (DEG - 2), m_lc)     # beta = beta'/m
# ---- c0: gcd in K[c] of W(c, beta) and lcD(c, beta) ----
def cpoly_at_beta(P):   # P over (Y=0, c, b) -> list over c of K elements
    dc = max(e[1] for e in P)
    rows = [[0] * (max(e[2] for e in P) + 1) for _ in range(dc + 1)]
    for e, v in P.items(): rows[e[1]][e[2]] += v
    return [kpoly(r) for r in rows]
def ktrim(p):
    while p and kiszero(p[-1]): p.pop()
    return p
def kpolymod(a, b):
    a = list(a); inv = kinv(b[-1])
    while len(a) >= len(b):
        t = kmul(a[-1], inv); d = len(a) - len(b)
        for j in range(len(b)): a[d + j] = ksub(a[d + j], kmul(t, b[j]))
        a.pop(); a = ktrim(a)
    return a
A, B = ktrim(cpoly_at_beta(W)), ktrim(cpoly_at_beta(lcD))
while B:
    A, B = B, kpolymod(A, B)
print("gcd in K[c] of W(c, beta), lcD(c, beta): degree %d" % (len(A) - 1))
assert len(A) == 2
c0 = kmul(kscal(Fr(-1), A[0]), kinv(A[1]))

def keval2(P, cv, bv):   # P over (Y=0, c, b) at (cv, bv) in K, with power tables
    mc, mb = max(e[1] for e in P), max(e[2] for e in P)
    cp, bp = [K1], [K1]
    for _ in range(mc): cp.append(kmul(cp[-1], cv))
    for _ in range(mb): bp.append(kmul(bp[-1], bv))
    rows = {}
    for e, v in P.items(): rows.setdefault(e[1], {})[e[2]] = v
    s = KZ
    for ec, row in rows.items():
        t = KZ
        for eb, v in row.items(): t = kadd(t, kscal(v, bp[eb]))
        s = kadd(s, kmul(cp[ec], t))
    return s
lcR1 = coeff_in(R1, 0, 18)
print("exact at (c0, beta): W = 0: %s, lc_Y D = 0: %s, lc_Y E = 0: %s, lc_Y R1 = 0: %s" % tuple(
    kiszero(keval2(P, c0, beta)) for P in (W, lcD, lcE, lcR1)))

# ---- Taylor coefficients in the z-chart ----
def zchart(P):
    d = max(e[0] for e in P)
    return {(d - e[0], e[1], e[2]): v for e, v in P.items()}
cpow = [K1]
for _ in range(45): cpow.append(kmul(cpow[-1], c0))
def taylor(P):
    """T[(k,i,j)] for k+i+j < N: coefficient of z^k u^i v^j in P(z, c0+u, beta+v)"""
    Pz = zchart(P)
    # S[(k, ec, j)] = sum_eb coef * C(eb, j) beta^(eb-j): a rational polynomial in beta, reduced into K
    S = {}
    for (k, ec, eb), v in Pz.items():
        if k >= N: continue
        for j in range(0, min(eb, N - 1 - k) + 1):
            key = (k, ec, j)
            poly = S.setdefault(key, {})
            poly[eb - j] = poly.get(eb - j, 0) + v * comb(eb, j)
    SK = {}
    for key, poly in S.items():
        arr = [0] * (max(poly) + 1)
        for d, v in poly.items(): arr[d] = v
        SK[key] = kpoly(arr)
    T = {}
    for (k, ec, j), s in SK.items():
        for i in range(0, min(ec, N - 1 - k - j) + 1):
            T[(k, i, j)] = kadd(T.get((k, i, j), KZ), kmul(kscal(Fr(comb(ec, i)), cpow[ec - i]), s))
    return T

# ---- series arithmetic in K[z]/(z^N) ----
def smul(x, y):
    out = [KZ] * N
    for i in range(N):
        if kiszero(x[i]): continue
        for j in range(N - i):
            if not kiszero(y[j]): out[i + j] = kadd(out[i + j], kmul(x[i], y[j]))
    return out
def compose(T, dc, db):
    """sum_{k,i,j} T[k,i,j] z^k dc^i db^j mod z^N (dc, db without constant term)"""
    dcp = [[K1] + [KZ] * (N - 1)]
    dbp = [[K1] + [KZ] * (N - 1)]
    for _ in range(N): dcp.append(smul(dcp[-1], dc)); dbp.append(smul(dbp[-1], db))
    out = [KZ] * N
    cache = {}
    for (k, i, j), t in T.items():
        if kiszero(t): continue
        if (i, j) not in cache: cache[(i, j)] = smul(dcp[i], dbp[j])
        m = cache[(i, j)]
        for n in range(N - k):
            if not kiszero(m[n]): out[n + k] = kadd(out[n + k], kmul(t, m[n]))
    return out

TW, TD, TE, TR = taylor(W), taylor(D), taylor(E), taylor(R1)
print("Taylor coefficients computed (%.1f s)" % (time.time() - t0))
# Jacobian of (W, Dz) in (b, c) at z = 0: Dz(0, c, b) = lc_Y D
Jwb, Jwc = TW.get((0, 0, 1), KZ), TW.get((0, 1, 0), KZ)
Jdb, Jdc = TD.get((0, 0, 1), KZ), TD.get((0, 1, 0), KZ)
det = ksub(kmul(Jwb, Jdc), kmul(Jwc, Jdb))
print("Jacobian of (W, lc_Y D) in (b, c) invertible in K: %s" % (not kiszero(det)))
dinv = kinv(det)
dc = [KZ] * N; db = [KZ] * N
for n in range(1, N):
    rW = compose(TW, dc, db)[n]; rD = compose(TD, dc, db)[n]
    # [Jwb Jwc; Jdb Jdc] [x_b; x_c] = -[rW; rD]
    xb = kmul(ksub(kmul(Jwc, rD), kmul(Jdc, rW)), dinv)
    xc = kmul(ksub(kmul(Jdb, rW), kmul(Jwb, rD)), dinv)
    db[n], dc[n] = xb, xc
if perturb:
    db[N - 1] = kadd(db[N - 1], K1)
    print("PERTURBED: added 1 to the coefficient of z^%d in b(z)" % (N - 1))
res = {name: compose(T, dc, db) for name, T in [("W", TW), ("Dz", TD), ("Ez", TE), ("R1z", TR)]}
def order(s):
    for n in range(N):
        if not kiszero(s[n]): return n
    return None
for name, s in res.items():
    o = order(s)
    print("%-3s(z, c(z), b(z)) mod z^%d: %s" % (name, N, "0" if o is None else "nonzero, z-order %d" % o))
allzero = all(order(s) is None for s in res.values())
print("all four vanish mod z^%d: %s  =>  dim_Q Q[z,c,b]/(W,Dz,Ez,R1z,z^%d) >= %d * %d = %d" % (
    N, allzero, N, N, DEG, N * DEG) if allzero else "not all four vanish mod z^%d" % N)
# height information
hb = max(max(abs(x.numerator).bit_length(), x.denominator.bit_length()) for s in (db, dc) for a in s for x in to_beta(a))
print("largest numerator/denominator in the series coefficients: %d bits; %.1f s" % (hb, time.time() - t0))
# save the series (for the control by direct substitution)
with open("series_N%d%s.txt" % (N, "_perturbed" if perturb else ""), "w") as f:
    f.write("mu " + " ".join(str(x) for x in mu) + "\n")
    f.write("c0 " + " ".join(str(x) for x in to_beta(c0)) + "\n")
    for n in range(N):
        f.write("b%d " % n + " ".join(str(x) for x in to_beta(beta if n == 0 else db[n])) + "\n")
        f.write("c%d " % n + " ".join(str(x) for x in to_beta(c0 if n == 0 else dc[n])) + "\n")
