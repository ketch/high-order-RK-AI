"""Opposite I-alpha, I-beta and II-alpha (and, as a control, II-beta) opening tests on the reflected eigenlines of
the I-alpha source, at the degree-one place D = D0 of the degree-422 eliminant F modulo p (default
p = 1,000,003, D0 = 522782, the place of cgpt/order14-24/round5.md).

Pure Python; every division is asserted to be by a nonzero residue.  Adapted from the checked second
implementation of round-5 check A (realization/checks/o14_round5_a/code/placecheck_py.py); changes: the opposite
plane is the kernel of the one-end rows B(f,.), B(tf,.), B(Jf,.), B(v,.) (README Section 9, last part) instead
of f, v, Jf, Jv; the eigenvectors are normalized by a unit coordinate; new opening tests; controls.
No ChatGPT code is used.  ChatGPT data used: the integer certificate (H, U_0..U_17) of
cgpt/order14-24/bb/round5/ia-inverse.txt.gz (for t*, checked exactly by check A) and the eliminant F.

Usage: python3 ialpha_place.py CURVE IDENTITY ELIMINANT RELATIONS_JSON [D0 [p]]
  CURVE: lines "i j coeff" (coefficient of D^i T^j of the source curve C; realization/checks/o14_round5_b/data/curve_QQ.txt)
  IDENTITY: decompressed ia-inverse.txt.gz (line 1: H; lines 2..19: U_0..U_17, ascending powers of D)
  ELIMINANT: ia-eliminant.txt (ascending integer coefficients of F)
  RELATIONS_JSON: output of derive_openings.py
"""
import sys, json, random
from fractions import Fraction
from math import factorial

args = sys.argv[1:]
p = int(args[5]) if len(args) > 5 else 1000003
D0 = int(args[4]) if len(args) > 4 else 522782

def inv(x):
    x %= p
    assert x, "division by a zero residue"
    return pow(x, p - 2, p)
def fr(q):
    q = Fraction(q)
    return q.numerator % p * inv(q.denominator) % p
def ev(co, x):
    r = 0
    for c in reversed(co):
        r = (r * x + c) % p
    return r

# ---------------- polynomials in one variable over F_p (ascending coefficient lists)
def trim(a):
    a = [x % p for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a
def padd(a, b):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])
def pscale(s, a): return trim([s * x for x in a])
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    return trim(r)
def iszero(a): return len(trim(a)) == 1 and trim(a)[0] == 0
def deg(a):
    a = trim(a)
    return -1 if iszero(a) else len(a) - 1
def pmod(a, b):
    a, b = trim(a), trim(b)
    il = inv(b[-1])
    while not iszero(a) and len(a) >= len(b):
        q = a[-1] * il % p
        sh = len(a) - len(b)
        a = list(a)
        for k in range(len(b)):
            a[sh + k] = (a[sh + k] - q * b[k]) % p
        a = trim(a)
    return a
def pgcd(a, b):
    a, b = trim(a), trim(b)
    while not iszero(b):
        a, b = b, pmod(a, b)
    return pscale(inv(a[-1]), a) if not iszero(a) else a
def pdiv_exact(a, b):
    a, b = trim(a), trim(b)
    q = [0] * max(1, len(a) - len(b) + 1)
    il = inv(b[-1])
    a = list(a)
    while not iszero(a) and len(a) >= len(b):
        c = a[-1] * il % p
        sh = len(a) - len(b)
        q[sh] = c
        for k in range(len(b)):
            a[sh + k] = (a[sh + k] - c * b[k]) % p
        a = trim(a)
    assert iszero(a)
    return trim(q)

# ---------------- input data
Cterms = [tuple(map(int, l.split())) for l in open(args[0]) if l.strip()]
rows = [list(map(int, l.split())) for l in open(args[1]) if l.strip()]
Hc, U = rows[0], rows[1:]
assert len(U) == 18
F = list(map(int, open(args[2]).read().split()))
REL = json.load(open(args[3]))

print(f"p = {p}, D0 = {D0}")
print(f"[M] deg F = {len(F)-1}; lc(F) mod p = {F[-1] % p}; F(D0) = {ev(F, D0)}; F'(D0) = {ev([k*c for k, c in enumerate(F)][1:], D0)}")
assert len(F) - 1 == 422 and F[-1] % p and ev(F, D0) == 0 and ev([k * c for k, c in enumerate(F)][1:], D0)

C = [0] * 19
for i, j, v in Cterms:
    C[j] = (C[j] + v * pow(D0, i, p)) % p
Uv = [ev(U[j], D0) for j in range(18)]
Tn = (C[18] * Uv[16] - C[17] * Uv[17]) * inv(C[18] * Uv[17]) % p
CT = ev([j * C[j] for j in range(1, 19)], Tn)
print(f"[M] t* = {Tn}; C(D0,t*) = {ev(C, Tn)}; C_T = {CT}; U(D0,t*) = {ev(Uv, Tn)}; C_18 = {C[18]}, U_17 = {Uv[17]}")
assert ev(C, Tn) == 0 and CT and ev(Uv, Tn) and C[18] and Uv[17]
Dn = D0 % p

# ---------------- source (bb/README "Moments of the scalar identity" and "I-alpha"), derived generically:
# rows j = 2..6: j(j-1) D T n_{j-2} + j [D s - (j+1)(D+T)] n_{j-1} + [(j+1)(j+2-s) - beta] n_j = 0
assert Dn * Tn * (Dn - 1) * (Tn - 1) * (Dn - Tn) % p, "source guard"
n = {3: 6, 4: 12, 5: 20, 6: 30}
def rowco(j):  # row j as a + b s + c beta, given n_{j-2}, n_{j-1}, n_j (only for j = 5, 6 here)
    a = (j * (j - 1) * Dn * Tn * n[j - 2] - j * (j + 1) * (Dn + Tn) * n[j - 1] + (j + 1) * (j + 2) * n[j]) % p
    b = (j * Dn * n[j - 1] - (j + 1) * n[j]) % p
    c = (-n[j]) % p
    return a, b, c
a5, b5, c5 = rowco(5); a6, b6, c6 = rowco(6)
det = (b5 * c6 - b6 * c5) % p
s = (-a5 * c6 + a6 * c5) * inv(det) % p
beta = (-b5 * a6 + b6 * a5) * inv(det) % p
for j in (4, 3, 2):
    rest = (j * (Dn * s - (j + 1) * (Dn + Tn)) * n[j - 1] + ((j + 1) * (j + 2 - s) - beta) * n[j]) % p
    n[j - 2] = (-rest) * inv(j * (j - 1) * Dn * Tn) % p
dpar = (n[2] * inv(2) - 1) % p
print(f"[M] s = {s}, beta = {beta}, n_0..n_2 = {n[0]}, {n[1]}, {n[2]}; opening parameter d = n_2/2 - 1 = {dpar}")
assert dpar

# pairing and polynomial operations in t (lists of length 8, degree <= 7)
Bq = lambda i, j: Fraction(factorial(i) * factorial(j), factorial(i + j + 1))
Bp = [[fr(Bq(i, j)) for j in range(8)] for i in range(8)]
def tp(a): a = list(a) + [0] * (8 - len(a)); assert not any(x % p for x in a[8:]); return [x % p for x in a[:8]]
def pair(a, b): return sum(a[i] * b[j] * Bp[i][j] for i in range(8) for j in range(8) if a[i] and b[j]) % p
def mono(j): return tp([0] * j + [1])
def der(a): return tp([k * a[k] for k in range(1, 8)])
def tmul(a): assert a[7] % p == 0; return tp([0] + a[:7])
def Jint(a): assert a[7] % p == 0; return tp([0] + [a[k] * inv(k + 1) for k in range(7)])
def add(a, b): return [(x + y) % p for x, y in zip(a, b)]
def sc(c, a): return [c * x % p for x in a]

# K from its definition: K in span(t..t^7), B(K, t^j) = 0 (j = 1..6), K'(0) = 1 (exact over Q)
def solveQ(M, r):
    m_ = len(M); A = [list(map(Fraction, M[i])) + [Fraction(r[i])] for i in range(m_)]
    for c in range(m_):
        pv = next(i for i in range(c, m_) if A[i][c]); A[c], A[pv] = A[pv], A[c]
        A[c] = [z / A[c][c] for z in A[c]]
        for i in range(m_):
            if i != c and A[i][c]:
                A[i] = [z - A[i][c] * w for z, w in zip(A[i], A[c])]
    return [A[i][m_] for i in range(m_)]
Kq = [Fraction(0)] + solveQ([[1 if a == 1 else 0 for a in range(1, 8)]] + [[Bq(a, j) for a in range(1, 8)] for j in range(1, 7)], [1] + [0] * 6)
assert Kq == [0, 1, -27, 225, -825, 1485, -1287, 429]
Kp = tp([fr(z) for z in Kq]); Kd = der(Kp)
kappa = fr(sum(Kq[a] * Fraction(1, a + 1) for a in range(8)))
assert kappa == fr(Fraction(1, 56))
def Dop(lam_, a):   # D_lam a = (t - lam) a' + lam a'(0) K'
    ap = der(a)
    return add(add(tmul(ap), sc(-lam_, ap)), sc(lam_ * ap[0], Kd))

# moment matrix m_j(t^i) = B(J t^i, t^j) = i! j!/(i+j+2)!, and its inverse (exact)
Mq = [[Fraction(factorial(i) * factorial(j), factorial(i + j + 2)) for i in range(1, 7)] for j in range(1, 7)]
Minv = [[fr(z) for z in solveQ(Mq, [1 if r == jj else 0 for r in range(6)])] for jj in range(6)]  # Minv[jj] = column jj
def poly_from_moments(mo):  # mo[0..5] = m_1..m_6 -> f in V_6
    return tp([0] + [sum(Minv[jj][i] * mo[jj] for jj in range(6)) % p for i in range(6)])
def moments(g): return [pair(Jint(g), mono(j)) for j in range(1, 7)]

# scale polynomials (theta reconstruction P and row 1 Q), coefficient lists in c
def fco(i):  # coefficient f_i as a polynomial in c
    co = [0] * 7
    for j in range(1, 7):
        co[j] = Minv[j - 1][i - 1] * n[j] % p
    return trim(co)
P = [(-n[0]) % p]
Jf1 = [0]
for i in range(1, 7):
    P = padd(P, pscale(inv((i + 1) * (i + 2)), fco(i)))
    Jf1 = padd(Jf1, pscale(inv(i + 1), fco(i)))
Q = [(Dn * (s - 2) * n[0] - 2 * Tn * n[0] - (2 * (s - 3) + beta) * n[1]) % p]
Q = padd(Q, pscale(Dn, pmul([0, Tn], Jf1)))
Q = padd(Q, pscale(Dn * kappa, pmul([1, (-Tn) % p], fco(1))))
gc = pgcd(P, Q)
print(f"[M] deg P = {deg(P)} (constant {P[0]}), deg Q = {deg(Q)}, deg gcd = {deg(gc)}")
assert deg(P) == 6 and P[0] and deg(gc) == 1
c0 = (-gc[0]) % p
assert c0
print(f"[M] scale c = {c0}")
y0, z0 = (1 - c0 * Dn) % p, (1 - c0 * Tn) % p
f = poly_from_moments([pow(c0, j, p) * n[j] % p for j in range(1, 7)])
assert moments(f) == [pow(c0, j, p) * n[j] % p for j in range(1, 7)]
v = Dop(z0, f)
u = add(v, sc(s, f))
assert not any(add(add(Dop(y0, u), u), sc(-beta, f))), "source identity"
assert f[1] and u[1] and any((f[i] * u[j] - f[j] * u[i]) % p for i in range(8) for j in range(8))
print("[M] source identity (D_y + I)(D_z f + s f) = beta f holds; f_1, u_1 nonzero; f, u independent")

# ---------------- opposite plane: kernel in V_6 of B(f,.), B(tf,.), B(Jf,.), B(v,.)
A = [[pair(r, mono(j)) for j in range(1, 7)] for r in (f, tmul(f), Jint(f), v)]
def rref(M):
    M = [list(r) for r in M]; piv = []; r = 0
    for col in range(len(M[0])):
        kk = next((i for i in range(r, len(M)) if M[i][col]), None)
        if kk is None:
            continue
        M[r], M[kk] = M[kk], M[r]; iv = inv(M[r][col]); M[r] = [z * iv % p for z in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col]:
                M[i] = [(z - M[i][col] * w) % p for z, w in zip(M[i], M[r])]
        piv.append(col); r += 1
    return M, piv
R, piv = rref(A)
assert len(piv) == 4, "four-row rank"
free = [j for j in range(6) if j not in piv]
Nb = []
for fj in free:
    vec = [0] * 8; vec[fj + 1] = 1
    for i, kk in enumerate(piv):
        vec[kk + 1] = (-R[i][fj]) % p
    Nb.append(vec)
# the plane also annihilates Jv, u, Ju (Section 9: U' = Ann(U + JU))
for a_ in (Jint(v), u, Jint(u)):
    assert all(pair(a_, g_) == 0 for g_ in Nb)
src = [f, u]
Hm = [[(pair(der(Nb[i]), src[j]) - kappa * der(Nb[i])[0] * src[j][1]) % p for j in range(2)] for i in range(2)]
Tm = [[pair(tmul(der(Nb[i])), src[j]) for j in range(2)] for i in range(2)]
dH = (Hm[0][0] * Hm[1][1] - Hm[0][1] * Hm[1][0]) % p
idH = inv(dH)
Hi = [[Hm[1][1] * idH % p, -Hm[0][1] * idH % p], [-Hm[1][0] * idH % p, Hm[0][0] * idH % p]]
mm = lambda X, Y: [[sum(X[i][kk] * Y[kk][j] for kk in range(2)) % p for j in range(2)] for i in range(2)]
L = mm(Tm, Hi)
Sm = []
for i in range(2):
    LN = add(sc(L[i][0], Nb[0]), sc(L[i][1], Nb[1])); dLN = der(LN)
    w_ = add(add(add(tmul(der(Nb[i])), Nb[i]), sc(-1, dLN)), sc(dLN[0], Kd))    # (S + I) applied to basis vector i
    co = [w_[fj + 1] for fj in free]
    assert not any(add(w_, add(sc(-co[0], Nb[0]), sc(-co[1], Nb[1])))), "plane membership"
    Sm.append(co)
tS = (Sm[0][0] + Sm[1][1]) % p
LS = mm(L, Sm); bS = (LS[0][0] + LS[1][1]) % p
trL = (L[0][0] + L[1][1]) % p; detL = (L[0][0] * L[1][1] - L[0][1] * L[1][0]) % p
tau = (bS * bS - bS * tS * trL + tS * tS * detL) % p
print(f"[M] four-row rank 4, det H = {dH} (unit), membership holds; tau = {tau}; t = tr(S+I) = {tS}")
assert tau == 0 and tS
wS = bS * inv(tS) % p
YS = (trL - wS) % p
assert (wS - YS) % p
print(f"[M] eigenvalues w = b/t = {wS}, Y = tr L - w = {YS} (distinct)")
assert all((1 - r_ - q_) % p for r_ in (y0, z0) for q_ in (wS, YS)), "spectral disjointness"

def lefteig(mu):
    xv = [(-L[1][0]) % p, (L[0][0] - mu) % p]
    if not any(xv):
        xv = [(L[1][1] - mu) % p, (-L[0][1]) % p]
    assert any(xv)
    assert not ((xv[0] * (L[0][0] - mu) + xv[1] * L[1][0]) % p) and not ((xv[0] * L[0][1] + xv[1] * (L[1][1] - mu)) % p)
    g_ = add(sc(xv[0], Nb[0]), sc(xv[1], Nb[1]))
    k1 = next(i for i in range(1, 8) if g_[i])
    return sc(inv(g_[k1]), g_), k1
(gw, kw), (gY, kY) = lefteig(wS), lefteig(YS)
print(f"[M] eigenvectors normalized at coordinate t^{kw} (w) and t^{kY} (Y); g_1 = {gw[1]}, {gY[1]}")

# ---------------- opening tests on moments m_1..m_6 (list index 0..5)
def rel_values(state, mo):
    out = []
    for r in REL[state]:
        val = 0
        for e, cf in r['terms']:
            term = cf % p
            for jj in range(5):
                term = term * pow(mo[jj + 1], e[jj], p) % p
            val = (val + term) % p
        out.append(val)
    return out
def ialpha_minors(mo):
    e = {j: mo[j - 1] * inv(j * (j - 1)) % p for j in range(3, 7)}
    return [(e[3] * e[5] - e[4] ** 2) % p, (e[4] * e[6] - e[5] ** 2) % p, (e[3] * e[6] - e[4] * e[5]) % p]
def iialpha_hankel(mo):
    mu = [mo[j - 1] * inv(j) % p for j in range(2, 7)]
    a, b, c, d_, e = mu
    return (a * (c * e - d_ * d_) - b * (b * e - c * d_) + c * (b * d_ - c * c)) % p
def ibeta_direct(mo):
    """Own direct I-beta test: exist c != 0, X, H with 2 m6 - 6 c m5 + 5 c^2 m4 = 0 and
    m_{j+1} - X m_j - j c^{j+1} H = 0 (j = 2..5).  For each common root c the 4x3 matrix
    [m_j, j c^{j+1}, -m_{j+1}] (unknowns X, H, 1) must have rank <= 2: all four 3x3 minors vanish.
    Returns (degree of the quadratic in c, degree of gcd over F_p[c] after removing c = 0); gcd degree 0 = fail."""
    m = {j: mo[j - 1] for j in range(1, 7)}
    quad = trim([2 * m[6], -6 * m[5], 5 * m[4]])
    rowsP = [[[m[j]], [0] * (j + 1) + [j], [(-m[j + 1]) % p]] for j in range(2, 6)]
    def det3(Mx):
        t1 = pmul(Mx[0][0], padd(pmul(Mx[1][1], Mx[2][2]), pscale(-1, pmul(Mx[1][2], Mx[2][1]))))
        t2 = pmul(Mx[0][1], padd(pmul(Mx[1][0], Mx[2][2]), pscale(-1, pmul(Mx[1][2], Mx[2][0]))))
        t3 = pmul(Mx[0][2], padd(pmul(Mx[1][0], Mx[2][1]), pscale(-1, pmul(Mx[1][1], Mx[2][0]))))
        return padd(padd(t1, pscale(-1, t2)), t3)
    G = quad
    for drop in range(4):
        sub = [rowsP[i] for i in range(4) if i != drop]
        G = pgcd(G, det3(sub)) if not iszero(det3(sub)) else G
    while not iszero(G) and deg(G) > 0 and G[0] == 0:
        G = trim(G[1:])            # remove the factor c
    return deg(quad), (-2 if iszero(G) else deg(G))
def iibeta_rq(mo):
    """II-beta generators of README Section 3 (as in round 5): r = Dh h5 - S h4 + P h3, q = AE - BG with
    h_j = m_{j+1} - X m_j; returns (deg r, X^3 coefficient of r, deg q, deg gcd(r, q))."""
    m = {j: mo[j - 1] for j in range(1, 7)}
    h = {j: [m[j + 1], (-m[j]) % p] for j in range(1, 6)}
    Dh = padd(pmul(h[1], h[3]), pscale(-1, pmul(h[2], h[2])))
    S_ = padd(pmul(h[1], h[4]), pscale(-1, pmul(h[2], h[3])))
    P_ = padd(pmul(h[2], h[4]), pscale(-1, pmul(h[3], h[3])))
    r = padd(padd(pmul(Dh, h[5]), pscale(-1, pmul(S_, h[4]))), pmul(P_, h[3]))
    Aq = padd(pscale(6, pmul(Dh, h[5])), pscale(-10, pmul(P_, h[3])))
    Bq_ = padd(pscale(-15, pmul(Dh, h[4])), pscale(10, pmul(S_, h[3])))
    G = padd(padd(pscale(4 * m[6], Dh), pscale(-6 * m[5], S_)), pscale(10 * m[4], P_))
    E = padd(padd(pscale(-3 * m[5], Dh), pscale(5 * m[4], S_)), pscale(-10 * m[3], P_))
    q = padd(pmul(Aq, E), pscale(-1, pmul(Bq_, G)))
    gg = pgcd(r, q) if not (iszero(r) and iszero(q)) else [0]
    return deg(r), (r[3] if len(r) > 3 else 0), deg(q), deg(gg), r, q

def verdicts(mo):
    ia = ialpha_minors(mo)
    ib = rel_values('Ib', mo); iia = rel_values('IIa', mo); iarel = rel_values('Ia', mo)
    ibd = ibeta_direct(mo)
    hk = iialpha_hankel(mo)
    rq = iibeta_rq(mo)
    return {
        'Ia_fails': any(ia), 'Ia_minors': ia, 'Ia_rel_nonzero': sum(1 for z in iarel if z), 'Ia_rel_total': len(iarel),
        'Ib_fails': any(ib), 'Ib_cubic': ib[0], 'Ib_rel_nonzero': sum(1 for z in ib if z), 'Ib_rel_total': len(ib),
        'Ib_direct': ibd, 'IIa_fails': any(iia), 'IIa_cubic': iia[0], 'IIa_hankel': hk,
        'IIa_rel_nonzero': sum(1 for z in iia if z), 'IIa_rel_total': len(iia),
        'IIb_rq': rq[:4], 'IIb_fails': rq[1] != 0 and rq[3] == 0,
    }

# ---------------- controls on the tests
rng = random.Random(20261212)
def planted(state):
    lam_, c_ = rng.randrange(1, p), rng.randrange(1, p)
    if state == 'Ia':
        dd = rng.randrange(2, p)
        nv = {1: rng.randrange(p), 2: 2 * (1 + dd), 3: 6, 4: 12, 5: 20, 6: 30}
    elif state == 'IIa':
        kk = rng.randrange(2, p); aa = pow(kk, 3, p) * (6 * kk * kk - 15 * kk + 10) % p
        nv = {1: rng.randrange(p)}
        for j in range(2, 7):
            nv[j] = j * (pow(kk, j - 1, p) - aa) % p
    elif state == 'Ib':
        xx = rng.randrange(1, p)
        LP = xx * xx * (2 * xx * xx - 6 * xx + 5) % p; LD = (2 * xx - 1) * (2 * xx * xx - 2 * xx - 1) % p
        nv = {1: rng.randrange(p), 2: LD}
        for i in range(2, 6):
            nv[i + 1] = (xx * nv[i] + i * (-LP)) % p
        assert (2 * nv[6] - 6 * nv[5] + 5 * nv[4]) % p == 0
    else:  # II-beta, as in check B (iib_control): m_{i+1} = X m_i + lam [c^5 Y^i - c^i Y^3 phi], (ii) solved for m_1
        X, Y = rng.randrange(1, p), rng.randrange(1, p)
        phi = (6 * Y * Y - 15 * c_ * Y + 10 * c_ * c_) % p
        al, bt = [1], [0]
        for i in range(1, 6):
            al.append(X * al[-1] % p); bt.append((X * bt[-1] + (pow(c_, 5, p) * pow(Y, i, p) - pow(c_, i, p) * pow(Y, 3, p) * phi)) % p)
        co = [0, 0, -10 * c_ * c_ * Y, 5 * c_ * c_ + 15 * c_ * Y, -(9 * c_ + 6 * Y), 4]
        A1 = sum(co[j] * al[j] for j in range(6)) % p; B1 = sum(co[j] * bt[j] for j in range(6)) % p
        m1 = (-B1) * inv(A1) % p
        return [(al[j] * m1 + bt[j]) * lam_ % p for j in range(6)]
    return [lam_ * pow(c_, j, p) * nv[j] % p for j in range(1, 7)]

print("\n--- controls on the opening tests (each planted moment vector also passed through the inverse moment map and back)")
summary = {}
for state in ('Ia', 'Ib', 'IIa', 'IIb'):
    ok = True
    for trial in range(5):
        mo = planted(state)
        g_ = poly_from_moments(mo)
        assert moments(g_) == mo
        vd = verdicts(mo)
        ok &= not vd[state + '_fails']
        if state == 'Ib':
            ok &= vd['Ib_direct'][1] > 0
        if state == 'IIa':
            ok &= vd['IIa_hankel'] == 0
    summary[state] = ok
    print(f"[M] planted {state} openings (5): accepted by the {state} test: {ok}")
    assert ok
rnd_fail = {s_: 0 for s_ in ('Ia', 'Ib', 'IIa', 'IIb')}
for trial in range(5):
    mo = [rng.randrange(p) for _ in range(6)]
    vd = verdicts(mo)
    for s_ in rnd_fail:
        rnd_fail[s_] += vd[s_ + '_fails']
print(f"[M] random moment vectors (5) rejected by each test: {rnd_fail}")
assert all(z == 5 for z in rnd_fail.values())
# cross-state: each planted state against the other tests (information only)
for st in ('Ia', 'Ib', 'IIa', 'IIb'):
    vd = verdicts(planted(st))
    print(f"    planted {st}: fails Ia {vd['Ia_fails']}, Ib {vd['Ib_fails']}, IIa {vd['IIa_fails']}, IIb {vd['IIb_fails']}")

print("\n--- source self-control: the source functional B(Jf, .) itself must pass the I-alpha test")
mf = moments(f)
vf = verdicts(mf)
print(f"[M] source moments: I-alpha minors {vf['Ia_minors']}, I-alpha relations nonzero {vf['Ia_rel_nonzero']}/{vf['Ia_rel_total']}")
assert not vf['Ia_fails'] and vf['Ia_rel_nonzero'] == 0
print(f"    (information) source moments against Ib, IIa, IIb: fails {vf['Ib_fails']}, {vf['IIa_fails']}, {vf['IIb_fails']}")

# ---------------- the two assignments
print("\n--- both reflected eigenline assignments")
results = {}
for label, mus, mud, g_, go in (("w=b/t simple", wS, YS, gw, gY), ("other simple", YS, wS, gY, gw)):
    Dg = Dop(mus, g_)
    # D_mus g in the plane, and s' with D_mus g + s' g on the other eigenline
    co = None
    for a_ in range(1, 8):
        for b_ in range(a_ + 1, 8):
            dt = (g_[a_] * go[b_] - go[a_] * g_[b_]) % p
            if dt:
                # solve s g + l go = -Dg on coordinates a_, b_ ... then verify on all
                s_ = ((-Dg[a_]) * go[b_] - go[a_] * (-Dg[b_])) * inv(dt) % p
                l_ = (g_[a_] * (-Dg[b_]) - (-Dg[a_]) * g_[b_]) * inv(dt) % p
                co = (s_, l_); break
        if co:
            break
    sp_ = co[0]
    vp = add(Dg, sc(sp_, g_))
    online = not any(add(vp, sc(co[1], go)))
    joint = all(pair(op(a_), d_) == 0 for a_ in (f, u) for d_ in (g_, vp) for op in (lambda z: z, tmul, Jint))
    lhs = add(Dop(mud, vp), vp)
    kk = next(i for i in range(1, 8) if g_[i])
    bp = lhs[kk] * inv(g_[kk]) % p
    scal = not any(add(lhs, sc(-bp, g_)))
    mo = moments(g_)
    assert any(mo[1:]), "m_2..m_6 all zero"
    vd = verdicts(mo)
    results[label] = (scal, vd)
    print(f"[{label}] simple node {mus}, double node {mud}")
    print(f"   D_mu g + s' g on the other eigenline: {online}; twelve joint moments vanish: {joint}; opposite scalar identity: {scal}")
    print(f"   moments m_1..m_6 = {mo}")
    print(f"   I-alpha: Hankel minors {vd['Ia_minors']} -> fails {vd['Ia_fails']} (relations nonzero {vd['Ia_rel_nonzero']}/{vd['Ia_rel_total']})")
    print(f"   I-beta: README cubic {vd['Ib_cubic']} -> fails {vd['Ib_fails']} (relations nonzero {vd['Ib_rel_nonzero']}/{vd['Ib_rel_total']}); "
          f"direct test: deg quadratic {vd['Ib_direct'][0]}, deg gcd {vd['Ib_direct'][1]}")
    print(f"   II-alpha: README cubic {vd['IIa_cubic']}, Hankel det {vd['IIa_hankel']} -> fails {vd['IIa_fails']} (relations nonzero {vd['IIa_rel_nonzero']}/{vd['IIa_rel_total']})")
    print(f"   II-beta (reproduction of round 5): deg r = {vd['IIb_rq'][0]}, X^3 coeff {vd['IIb_rq'][1]}, deg q = {vd['IIb_rq'][2]}, deg gcd = {vd['IIb_rq'][3]} -> fails {vd['IIb_fails']}")
    assert online and joint

print("\n--- summary")
assert results["w=b/t simple"][0] and not results["other simple"][0]
for st in ('Ia', 'Ib', 'IIa', 'IIb'):
    both = all(results[l][1][st + '_fails'] for l in results)
    print(f"[M] opposite {st}: both assignments fail: {both}")
print(f"[M] w = b/t assignment: all tests other than the openings pass (deletion control): {results['w=b/t simple'][0]}")
