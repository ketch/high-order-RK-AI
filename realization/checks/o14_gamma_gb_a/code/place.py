"""Gb at the place l = 1000039, k -> 794614: forced scale residue and the right-end tests A, B, P,
written independently (own conventions, python-flint nmod / fq_default, own linear algebra).

Conventions: polynomials in t are coefficient lists indexed by the power of t (index 0 = constant term).
Usage: python3 place.py R66.txt
"""
import sys, itertools, random, time
from math import factorial
from flint import fmpz, fmpz_poly, fmpq_poly, fmpq, nmod, nmod_poly, fq_default_ctx, fmpz_mpoly_ctx

T0 = time.perf_counter()
l = 1000039
kbar = 794614
assert fmpz(l).is_prime()
R = fmpz_poly([int(x) for x in open(sys.argv[1])])
assert R.degree() == 66
Rl = nmod_poly([int(a) % l for a in R.coeffs()], l)
assert Rl.degree() == 66                                 # leading coefficient is a unit at l
roots = Rl.roots()
print('roots of R in F_l (root, multiplicity):', [(int(r), e) for r, e in roots])
assert [(int(r), e) for r, e in roots] == [(kbar, 1)]
assert int(Rl.derivative()(nmod(kbar, l))) != 0
print('794614 is the only root of R in F_l and it is simple: Hensel lift k0 in Z_l')

F = lambda v: nmod(v, l)
k = F(kbar)
d = 36*k**4 - 432*k**3 + 801*k**2 - 315*k + 31
P = -2*k*(306*k**3 - 669*k**2 + 361*k - 39)
Sn = ((11682*k**3 - 135441*k**2 + 206868*k + 24123)*P + (198594*k**3 - 353550*k**2 + 123619*k + 105261)*d) / F(83669)
cub = 18*k**3 - 39*k**2 + 25*k - 3
assert d != 0 and k != 0 and k - 1 != 0 and cub != 0
pb, sb = P / d, Sn / d
print('at the place: d, k, k-1, cubic are units; p =', int(pb), ' s =', int(sb), ' s^2-4p =', int(sb*sb - 4*pb))

# ---- forced residue of c: reduce the E_j of elim.py (recomputed here at k = kbar, in F_l[c]) ----
def tmul(f, g, zero):
    out = [zero] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] = out[i + j] + a * b
    return out

def J(f, zero):
    return [zero] + [a / (i + 1) for i, a in enumerate(f)]

def T(f, zero):
    return [zero] + list(f)

def pad(f, n, zero):
    assert len(f) <= n and all(a == 0 for a in f[n:])
    return list(f[:n]) + [zero] * (n - len(f))

Z = F(0); O = F(1)
q = tmul(tmul([Z, O], [-O, O], Z), tmul([-O / 2, O], [-k, O], Z), Z)       # t(t-1)(t-1/2)(t-k)
g = J(J(q, Z), Z)
m = [pb, -sb, O]
b = tmul(m, q, Z)
KC = [0, 1, -27, 225, -825, 1485, -1287, 429]


def det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    out = 0
    for j in range(n):
        if M[0][j] == 0:
            continue
        out = out + (-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]])
    return out


# E_j at kbar as polynomials in c: rows g, tg, Jg, mJq, b (normalized), and K(ct)/c
rows5 = [pad(r, 8, Z)[1:8] for r in (g, T(g, Z), J(g, Z), tmul(m, J(q, Z), Z), b)]
Ec = []
for j in range(7):
    cols = [i for i in range(7) if i != j]
    coeffs = [Z] * 7
    for pos, i in enumerate(cols):
        mi = det([[r[cc] for cc in cols if cc != i] for r in rows5])
        coeffs[i] = coeffs[i] + (-1) ** (5 + pos) * KC[i + 1] * mi        # K coefficient of t^(i+1) times c^i
    Ec.append(nmod_poly([int(x) for x in coeffs], l))
h = Ec[0]
for e in Ec[1:]:
    h = h.gcd(e)
print('E_j(kbar, c) degrees in c:', [e.degree() for e in Ec], ' gcd:', h)
assert h.degree() == 1
cbar = int(-h.coeffs()[0] / h.coeffs()[1])
assert cbar == 228351
print('forced residue c = 228351 (gcd of all E_j at the place is linear)')
# full degree in c: the c^6 coefficient (a polynomial in k over Z, computed exactly in elim.py) is nonzero here,
# so here: some E_j(kbar, c) has degree 6 = its degree in c over Q[k] (elim.py prints the degrees (13, 6)).
assert any(e.degree() == 6 for e in Ec)
c = F(cbar)
assert c != 0

# ---- physical coordinates ----
def phys(f):                       # normalized f(s), s = t/c: coefficient i divided by c^i
    return [a / c ** i for i, a in enumerate(f)]

Kp = [F(x) for x in KC]            # physical K, index = power, length 8
u1, u2 = phys(g), phys(b)
U = [pad(u1, 8, Z), pad(u2, 8, Z)]
gens7 = [phys(x) for x in (g, T(g, Z), J(g, Z), tmul(m, J(q, Z), Z), b, T(b, Z), J(b, Z))]
gens7 = [pad(x, 8, Z) for x in gens7]


def rref(M):
    M = [list(r) for r in M]
    piv = []; r = 0
    ncol = len(M[0]) if M else 0
    for j in range(ncol):
        i = next((i for i in range(r, len(M)) if M[i][j] != 0), None)
        if i is None:
            continue
        M[r], M[i] = M[i], M[r]
        inv = 1 / M[r][j]
        M[r] = [x * inv for x in M[r]]
        for i2 in range(len(M)):
            if i2 != r and M[i2][j] != 0:
                f = M[i2][j]
                M[i2] = [a - f * bb for a, bb in zip(M[i2], M[r])]
        piv.append(j); r += 1
    return M[:r], piv


def rank(M):
    return len(rref(M)[1])


def kernel(M, n, zero, one):       # x with M x = 0 (M: list of rows of length n)
    Rr, pv = rref(M) if M else ([], [])
    out = []
    for j in range(n):
        if j in pv:
            continue
        v = [zero] * n; v[j] = one
        for i, pc in enumerate(pv):
            v[pc] = -Rr[i][j]
        out.append(v)
    return out


assert all(x[0] == 0 for x in U + gens7)
print('rank U =', rank(U), ' rank of the 7 generators of U_7 =', rank(gens7), ' with K:', rank(gens7 + [Kp]))
assert rank(U) == 2 and rank(gens7) == 5 and rank(gens7 + [Kp]) == 5
B7, piv7 = rref(gens7)
print('U_7 pivots (powers of t):', piv7)

# ---- U' = annihilator of U_7 in V_6 under B(t^i, t^j) = i! j! / (i+j+1)! ----
def pairmat(rowsV7):
    return [[sum((f[i] * F(factorial(i) * factorial(j)) / F(factorial(i + j + 1)) for i in range(1, 8)), Z)
             for j in range(1, 7)] for f in rowsV7]

PM = pairmat(B7)
print('rank of the pairing of U_7 with V_6:', rank(PM))
assert rank(PM) == 4
Uq = kernel(PM, 6, Z, O)           # coefficient vectors on t^1..t^6
assert len(Uq) == 2
Uq = [[Z] + v + [Z] for v in Uq]   # index = power, length 8

# ---- test A ----
lin = [v[1] for v in Uq]
assert any(x != 0 for x in lin)
e = [lin[1] * a - lin[0] * bb for a, bb in zip(Uq[0], Uq[1])]      # element of U' with no linear term
assert e[1] == 0 and any(x != 0 for x in e)
v = [e[i + 1] * (i + 1) for i in range(7)] + [Z]                   # derivative
rA = rank(Uq + [v, T(v, Z)[:8]])
print('test A: rank(U\', v, tv) =', rA, '(a type-A right end needs <= 3)')
assert rA == 4

# ---- test B ----
def coords(w, field_one):
    """coordinates of w in the basis B7 (pivot columns); asserts membership"""
    a = [w[j] for j in piv7]
    res = [x - sum((a[i] * B7[i][x_idx] for i in range(5)), 0 * field_one) for x_idx, x in enumerate(w)]
    assert all(r == 0 for r in res), 'vector not in U_7'
    return a


def Jl(f):
    return J(f, Z)[:8]


for w in (U[0], U[1], T(U[0], Z)[:8], T(U[1], Z)[:8], Jl(U[0]), Jl(U[1]), Kp):
    coords(w, O)


def bmat(y):
    rows = [[a - y * bb for a, bb in zip(T(u, Z)[:8], u)] for u in U] + [Jl(u) for u in U] + [Kp]
    return [coords(r, O) for r in rows]


# the quadratic by interpolation at 0, 1, -1 (degree <= 2 since only two rows depend on y)
d0, d1, dm1 = det(bmat(F(0))), det(bmat(F(1))), det(bmat(F(-1)))
a2 = (d1 + dm1) / 2 - d0; a1 = (d1 - dm1) / 2
for yy in (2, 3, 5):
    assert det(bmat(F(yy))) == a2 * yy * yy + a1 * yy + d0
Qy = nmod_poly([int(d0), int(a1), int(a2)], l)
print('test B: quadratic (in coordinates of a basis of U_7) =', Qy, ' leading coefficient nonzero:', a2 != 0)
theirs = nmod_poly([-376810, 463124, -231832], l)
assert Qy * theirs.coeffs()[2] == theirs * Qy.coeffs()[2]
print('  proportional to the quadratic of check.py')
fq = Qy.factor()
print('  factorization mod l:', [(f.degree(), e2) for f, e2 in fq[1]])
# roots in the field of degree 2 (or 1)
ctx2 = fq_default_ctx(l, 2)
X = ctx2.gen()
# find roots of Qy in F_{l^2}: y = (-a1 +- sqrt(disc)) / (2 a2)
disc = a1 * a1 - 4 * a2 * d0
assert disc != 0
D2 = ctx2(int(disc))
sq = D2.sqrt()
assert sq * sq == D2
ys = [(ctx2(int(-a1)) + sgn * sq) / ctx2(int(2 * a2)) for sgn in (1, -1)]
print('  discriminant is', 'a square in F_l' if nmod_poly([int(-disc), 0, 1], l).factor()[1][0][0].degree() == 1 else 'a non-square in F_l (roots in F_{l^2})')


def lift_vec(vv):
    return [ctx2(int(x)) for x in vv]


U2 = [lift_vec(u) for u in U]
K2 = lift_vec(Kp)
B72 = [lift_vec(r) for r in B7]
Z2, O2 = ctx2(0), ctx2(1)


def coords2(w):
    a = [w[j] for j in piv7]
    for x_idx, x in enumerate(w):
        assert x - sum((a[i] * B72[i][x_idx] for i in range(5)), Z2) == 0
    return a


def J2(f):
    return ([Z2] + [a / ctx2(i + 1) for i, a in enumerate(f)])[:8]


def T2(f):
    return ([Z2] + list(f))[:8]


for y in ys:
    assert ctx2(int(a2)) * y * y + ctx2(int(a1)) * y + ctx2(int(d0)) == 0
    vecs = [[a - y * bb for a, bb in zip(T2(u), u)] for u in U2] + [J2(u) for u in U2] + [K2]
    Cm = [coords2(r) for r in vecs]                      # 5 x 5, rows = the five vectors
    rk = rank(Cm)
    # left kernel: a with sum a_i row_i = 0
    ker = kernel([[Cm[i][j] for i in range(5)] for j in range(5)], 5, Z2, O2)
    assert rk == 4 and len(ker) == 1
    a = ker[0]
    us = [a[0] * x + a[1] * yv for x, yv in zip(U2[0], U2[1])]
    up = [a[2] * x + a[3] * yv for x, yv in zip(U2[0], U2[1])]
    indep = rank([us, up]) == 2
    rel = [a[0] * x + a[1] * yv for x, yv in zip(vecs[0], vecs[1])]
    rel = [r0 + a[2] * x + a[3] * yv + a[4] * kz for r0, x, yv, kz in zip(rel, vecs[2], vecs[3], vecs[4])]
    assert all(r == 0 for r in rel)
    r5 = rank([up, J2(us), K2, J2(up), T2(up)])
    print('  root y: rank of the five vectors', rk, '(kernel a line); u_s, u_p independent:', indep,
          '; rank(u_p, J u_s, K, J u_p, t u_p) =', r5, '(Lemma 2 (i) needs <= 4)')
    assert indep and r5 == 5

# ---- test P ----
from flint import fq_default_poly_ctx
Kt = nmod_poly([int(x) for x in KC[1:]], l)               # K/t
fk = Kt.factor()
print('test P: K/t mod l factors with degrees', sorted(f.degree() for f, e2 in fk[1]), ' leading coefficient 429 is a unit')
assert sum(f.degree() * e2 for f, e2 in fk[1]) == 6 and all(e2 == 1 for f, e2 in fk[1])
KROOTS = []                                                 # (Y, conv, zero, factor degree) over all roots of K/t
for f, _ in fk[1]:
    dg = f.degree()
    ctxe = fq_default_ctx(l, dg)
    pctx = fq_default_poly_ctx(ctxe)
    fe = pctx([ctxe(int(x)) for x in f.coeffs()])
    Ys = [r for r, _ in fe.roots()]
    assert len(Ys) == dg
    for Y in Ys:
        KROOTS.append((Y, ctxe, dg))


def testP_ranks(Ulist, extra=None):
    """rank(U, K/(t-Y)) for every root Y of K/t; extra(Y, ctxe) may return a further row (for the control)"""
    out = []
    for Y, ctxe, dg in KROOTS:
        conv = lambda x: ctxe(int(x))
        Ze = ctxe(0)
        Kc = [conv(x) for x in KC]
        quo = [Ze] * 7; acc = Ze
        for i in range(7, 0, -1):
            acc = acc * Y + Kc[i]
            quo[i - 1] = acc
        assert acc * Y + Kc[0] == 0                       # K(Y) = 0, so quo = K/(t-Y)
        Ue = [[conv(x) for x in u] for u in Ulist] if extra is None else extra(quo + [Ze], ctxe)
        out.append((dg, rank(Ue + [quo + [Ze]])))
    return out


rP = testP_ranks(U)
print('  rank(U, K/(t-Y)) over all six roots Y (degree of the field of Y, rank):', rP, '(a right P4 end needs 2)')
assert all(r == 3 for _, r in rP)

# ---- positive controls of the three test implementations ----
random.seed(1)
rnd = lambda: F(random.randrange(l))
# A: planted U' = <J v, (t-w) v>, v in V_5
for trial in range(20):
    vv = [Z] + [rnd() for _ in range(5)] + [Z, Z]
    w = rnd()
    Up = [Jl(vv), [a - w * bb for a, bb in zip(T(vv, Z)[:8], vv)]]
    lin = [x[1] for x in Up]
    e = [lin[1] * a - lin[0] * bb for a, bb in zip(Up[0], Up[1])]
    vd = [e[i + 1] * (i + 1) for i in range(7)] + [Z]
    assert rank(Up + [vd, T(vd, Z)[:8]]) == 3
print('control A: 20 planted planes <Jv,(t-w)v> give rank 3')
# P: planted U = <K/(t-Y0), random> for each root Y0: the test must give rank 2 at Y = Y0
for Y0, ctx0, dg0 in KROOTS:
    def plant(quo, ctxe):
        return None
    hits = []
    for Y, ctxe, dg in KROOTS:
        Ze = ctxe(0); Kc = [ctxe(int(x)) for x in KC]
        quo = [Ze] * 7; acc = Ze
        for i in range(7, 0, -1):
            acc = acc * Y + Kc[i]; quo[i - 1] = acc
        quo = quo + [Ze]
        if Y == Y0 and ctxe is ctx0:
            planted = [quo, [Ze] + [ctxe(random.randrange(l)) for _ in range(6)] + [Ze]]
    rr = []
    for Y, ctxe, dg in KROOTS:
        if ctxe is not ctx0:
            continue
        Ze = ctxe(0); Kc = [ctxe(int(x)) for x in KC]
        quo = [Ze] * 7; acc = Ze
        for i in range(7, 0, -1):
            acc = acc * Y + Kc[i]; quo[i - 1] = acc
        rr.append(rank(planted + [quo + [Ze]]))
    assert min(rr) == 2
print('control P: for each of the six roots Y0, the planted plane <K/(t-Y0), random> gives rank 2 at Y0')
# B: planted configuration (t-y)u_s + J u_p + al K = 0 and (t-z)u_p + la J u_s + mu1 K = 0 (la chosen to make it solvable)
def lagrange_poly(xs, vs):
    out = nmod_poly([0], l)
    for i, xi in enumerate(xs):
        basis = nmod_poly([1], l); den = F(1)
        for j, xj in enumerate(xs):
            if j != i:
                basis = basis * nmod_poly([int(-xj), 1], l); den = den * (xi - xj)
        out = out + basis * int(vs[i] / den)
    return out


nB = 0; tried = 0
for trial in range(60):
    y, z = rnd(), rnd()
    Ky = sum((F(KC[i]) * y ** i for i in range(8)), Z)
    if Ky == 0:
        continue

    def us_of(up):
        Ju = Jl(up)
        al = -sum((Ju[i] * y ** i for i in range(8)), Z) / Ky
        num = [a + al * kk for a, kk in zip(Ju, Kp)]
        quo = [Z] * 8; acc = Z
        for i in range(7, 0, -1):
            acc = acc * y + num[i]; quo[i - 1] = acc
        assert acc * y + num[0] == 0
        return [-x for x in quo]
    basis_up = []
    for i in range(1, 7):
        up = [Z] * 8; up[i] = O
        basis_up.append(up)
    c0 = [[a - z * bb for a, bb in zip(T(up, Z)[:8], up)] for up in basis_up]
    c1 = [Jl(us_of(up)) for up in basis_up]
    Mla = lambda la: [[c0[i][r] + la * c1[i][r] for i in range(6)] + [Kp[r]] for r in range(1, 8)]
    xs = [F(i) for i in range(1, 9)]
    dp = lagrange_poly(xs, [det(Mla(x0)) for x0 in xs])
    assert dp.degree() <= 6 and det(Mla(F(20))) == dp(F(20))
    for la, _ in dp.roots():
        tried += 1
        ker = kernel(Mla(la), 7, Z, O)
        if len(ker) != 1:
            continue
        up = [Z] + ker[0][:6] + [Z]
        if all(x == 0 for x in up):
            continue
        us = us_of(up)
        mix = [[rnd(), rnd()], [rnd(), rnd()]]
        Upl = [[mix[i][0] * a + mix[i][1] * bb for a, bb in zip(us, up)] for i in range(2)]
        gensP = [x for u in Upl for x in (u, T(u, Z)[:8], Jl(u))] + [Kp]
        if rank(gensP) != 5 or rank(Upl) != 2:
            continue
        B7p, pv = rref(gensP)

        def cp(w):
            a = [w[j] for j in pv]
            assert all(w[xi] - sum((a[i] * B7p[i][xi] for i in range(5)), Z) == 0 for xi in range(8))
            return a

        def bm(yy):
            rows = [[a - yy * bb for a, bb in zip(T(u, Z)[:8], u)] for u in Upl] + [Jl(u) for u in Upl] + [Kp]
            return [cp(r) for r in rows]
        assert det(bm(y)) == 0                                   # y is a root of the quadratic of test B
        Cm = bm(y)
        kr = kernel([[Cm[i][j] for i in range(5)] for j in range(5)], 5, Z, O)
        if len(kr) != 1:
            continue
        a = kr[0]
        us2 = [a[0] * x + a[1] * yv for x, yv in zip(*Upl)]
        up2 = [a[2] * x + a[3] * yv for x, yv in zip(*Upl)]
        assert rank([us2, up2]) == 2
        assert rank([up2, Jl(us2), Kp, Jl(up2), T(up2, Z)[:8]]) <= 4
        nB += 1
print('control B: planted configurations with dim U_7 = 5 and a one-dimensional kernel:', nB, 'of', tried,
      '; in all of them y is a root of the quadratic and rank(u_p, J u_s, K, J u_p, t u_p) <= 4')
assert nB >= 5
print('elapsed', round(time.perf_counter() - T0, 2))
