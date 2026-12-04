"""Independent check of lean/notes/p2d_thmA_steps123_blueprint.md (thm:A setup, Steps 1-3).

Written without reading or importing lean/scripts/p2d_steps123.py. Exact arithmetic (sympy over Q(n)),
plus random rational tableaux for the purely combinatorial vector identities.
Conventions: <f>_a := int_0^1 (1-t)^a f(t) dt (unnormalized); L_N(f) = <f>_N / N!.
Run: python3 check_p2d_steps123.py  (a few seconds).
"""
import random
from fractions import Fraction as Fr
import sympy as sp

t, n, x, y, c8 = sp.symbols("t n x y c8")
h0, h1, h2, al, be, ga = sp.symbols("h0 h1 h2 alpha beta gamma")
FAIL = []


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAIL.append(name)


def I(i, a):
    """int_0^1 t^i (1-t)^a dt = i!/((a+1)...(a+i+1)), valid for symbolic a."""
    return sp.factorial(i) / sp.prod([a + l for l in range(1, i + 2)])


def br(f, a):
    f = sp.Poly(sp.expand(f), t)
    return sp.together(sum(c * I(m[0], a) for m, c in zip(f.monoms(), f.coeffs())))


def nL(f, j):
    """n! * L_{n+j}(f)  (the n! is a common factor and never matters)."""
    return sp.together(br(f, n + j) / sp.prod([n + l for l in range(1, j + 1)]))


def J(f):
    return sp.integrate(sp.expand(f), (t, 0, t))


def zero(e):
    return sp.simplify(sp.together(e)) == 0


def factor_ok(e):
    """e is a nonzero rational constant times a product of powers of (n+l), l >= 1 (num and den)."""
    e = sp.factor(sp.together(e))
    num, den = sp.fraction(e)
    for part in (num, den):
        for fac, _ in sp.factor_list(part)[1]:
            p = sp.Poly(fac, n)
            if p.degree() != 1:
                return False
            c1, c0 = p.all_coeffs()
            if c1 != 1 or not (c0.is_integer and c0 >= 1):
                return False
    return num != 0


# ----------------------------------------------------------------------------------------------
print("== 0. calculus facts used by the blueprint")
def Jj(f, j):
    for _ in range(j):
        f = J(f)
    return f


check("lem:calc(iv): L_n(J^j t^k) = L_{n+j}(t^k), k<=6, j<=3",
      all(zero(nL(Jj(t**k, j), 0) - nL(t**k, j)) for k in range(7) for j in range(4)))
h = t * (al + be * t + ga * t**2)
check("lem:calc(ii): t Jh - J(th) - J^2 h = 0", zero(t * J(h) - J(t * h) - J(J(h))))
# catMom_sub at n+1 (used by A0h): (m_{n+1}(k) - m_{n+1}(k+1))/(n+2) = m_{n+2}(k)  [with L normalization]
check("A0h: (L_{n+1}(t^k) - L_{n+1}(t^{k+1}))/(n+2) = L_{n+2}(t^k), k<=6",
      all(zero((nL(t**k, 1) - nL(t**(k + 1), 1)) / (n + 2) - nL(t**k, 2)) for k in range(7)))

# ----------------------------------------------------------------------------------------------
print("== 1. Step 1")
ht = h0 + h1 * t + h2 * t**2
hh = t * ht
M3 = sp.Matrix([[nL(t**(i + 1), j) for i in range(3)] for j in (1, 2, 3)])
d3 = sp.factor(M3.det())
print("   A1c det (n!-scaled L_{n+j}, j=1..3, of t,t^2,t^3) =", d3)
# blueprint's determinant is for the unnormalized <.>; rows differ by (n+1)...(n+j)
d3u = sp.factor(sp.Matrix([[br(t**(i + 1), n + j) for i in range(3)] for j in (1, 2, 3)]).det())
print("   A1c det (unnormalized <.>_{n+j}) =", d3u)
check("A1c: unnormalized det = -24/((n+2)(n+3)^2(n+4)^3(n+5)^3(n+6)^2(n+7))",
      zero(d3u + 24 / ((n + 2) * (n + 3)**2 * (n + 4)**3 * (n + 5)**3 * (n + 6)**2 * (n + 7))))
check("A1c: det is (const) * prod (n+l)^e, l>=1", factor_ok(d3))
hk = sp.factor(sp.Matrix([[I(1 + i + j, n + 1) for j in range(3)] for i in range(3)]).det())
print("   Hankel(1,3;n+1) =", hk)
check("Hankel(1,3;n+1) nonzero product form", factor_ok(hk))
# A1d
e3, e4 = nL(hh, 3), nL(hh, 4)
sol = sp.solve([e3, e4], [h0, h1], dict=True)
print("   A1d solve:", sol)
check("A1d: unique solution h0=6h2/((n+7)(n+8)), h1=-6h2/(n+8)",
      len(sol) == 1 and zero(sol[0][h0] - 6 * h2 / ((n + 7) * (n + 8))) and zero(sol[0][h1] + 6 * h2 / (n + 8)))
d2 = sp.factor(sp.Matrix([[sp.diff(e, v) for v in (h0, h1)] for e in (e3, e4)]).det())
print("   A1d 2x2 det in (h0,h1):", d2)
check("A1d: 2x2 det nonzero product form", factor_ok(d2))
pi_ = t**2 - 6 * t / (n + 8) + 6 / ((n + 7) * (n + 8))
check("eq:quad: pi orthogonal to 1,t for t(1-t)^{n+3}",
      zero(br(t * pi_, n + 3)) and zero(br(t * t * pi_, n + 3)))
# point mass: (h0,h1,h2) = gamma(x^2/2, -3x/2, 1)
Aq = 3 * x * (n + 8) - 12
Bq = x**2 * (n + 7) * (n + 8) - 12
# do the H5 reduction directly
sub = {h0: x**2 / 2, h1: -3 * x / 2, h2: 1}
r1 = sp.expand((h0 * (n + 7) * (n + 8) - 6 * h2).subs(sub))
r2 = sp.expand((h1 * (n + 8) + 6 * h2).subs(sub))
check("A1g H5: h0(n+7)(n+8)-6h2 = B/2 and h1(n+8)+6h2 = -A/2", zero(r1 - Bq / 2) and zero(r2 + Aq / 2))
check("A1g certificate: 9(n+8)B - (3x(n+8)+12)(n+7)A = 36(n+4)",
      sp.expand(9 * (n + 8) * Bq - (3 * x * (n + 8) + 12) * (n + 7) * Aq - 36 * (n + 4)) == 0)
G = sp.groebner([Aq, Bq], x, n, order="lex")
print("   Groebner basis of {A,B} (lex x>n):", list(G))
# lem:hforms linear algebra (three conditions) in each support pattern
m1, m2, m3, m4 = sp.symbols("m1 m2 m3 m4")
conds = lambda M: [al * M[0] + be * M[1] + ga * M[2], al * M[1] + be * M[2] + ga * M[3],
                   al * M[1] / 2 + be * M[2] / 3 + ga * M[3] / 4]
# check the three conditions are int r h, int r t h, int r Jh for h = al t + be t^2 + ga t^3 (moments m_j)
hpoly = al * t + be * t**2 + ga * t**3


def pair(f):  # int r f with int r t^j = m_j, f in span{t..t^4}
    P = sp.Poly(sp.expand(f), t)
    return sum(c * [0, m1, m2, m3, m4][e[0]] for e, c in zip(P.monoms(), P.coeffs()))


check("hforms: conditions = int r h, int r t h, int r Jh",
      all(zero(a - b) for a, b in zip(conds([m1, m2, m3, m4]), [pair(hpoly), pair(t * hpoly), pair(J(hpoly))])))


def solspace(M):
    A = sp.Matrix([[sp.diff(c, v) for v in (al, be, ga)] for c in conds(M)])
    return A.nullspace()


X0 = sp.Symbol("X0", nonzero=True)
cases = {
    "H1 S<={1,2},m2!=0 -> K t^3": ([m1, X0, 0, 0], [sp.Matrix([0, 0, 1])]),
    "H2 S={1} -> span{t^2,t^3}": ([X0, 0, 0, 0], [sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])]),
    "H3 S<={1,4},m1m4!=0 -> K t^2": ([X0, 0, 0, X0], [sp.Matrix([0, 1, 0])]),
    "H4 S={4} -> span{t,t^2}": ([0, 0, 0, X0], [sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0])]),
    "H5 m_j = m1 x^{j-1} -> K(x^2/2,-3x/2,1)": ([X0, X0 * x, X0 * x**2, X0 * x**3], [sp.Matrix([x**2 / 2, -3 * x / 2, 1])]),
}
for nm, (M, expect) in cases.items():
    ns = solspace(M)
    # same span: rank of [ns | expect] equals len(expect) == len(ns)
    ok = len(ns) == len(expect) and sp.Matrix.hstack(*ns, *expect).rank(simplify=True) == len(expect)
    if nm.startswith("H5"):
        ok = ok and sp.Matrix([[1, x, x**2], [sp.Rational(1, 2), x / 3, x**2 / 4]]).extract([0, 1], [0, 1]).det() == -x / 6
    check("lem:hforms " + nm, ok)
# H1 with m1 = 0 is still S<={1,2}, m2!=0
check("lem:hforms H1 with m1=0", len(solspace([0, X0, 0, 0])) == 1)
# exhaustiveness of H1..H5 given prop:supp(r=5) and (m1..m4) != 0: enumerate zero patterns
pats_ok = True
for z in range(16):
    nz = [(z >> k) & 1 for k in range(4)]  # nz[j-1]=1 iff m_j != 0
    if sum(nz) == 0:
        continue
    S = {j + 1 for j in range(4) if nz[j]}
    supp_i, supp_ii, supp_iii = S <= {1, 2}, S <= {1, 4}, S == {1, 2, 3, 4}
    if not (supp_i or supp_ii or supp_iii):
        continue
    H = [S <= {1, 2} and 2 in S, S == {1}, S <= {1, 4} and S >= {1, 4}, S == {4}, S == {1, 2, 3, 4}]
    if not any(H):
        pats_ok = False
        print("   uncovered support", S)
check("H1..H5 exhaust prop:supp(r=5) with nonzero moment vector", pats_ok)
# Step 1 sparse branches force h = 0 together with A1d
ok = True
for zero_set in ([h0, h1], [h0], [h0, h2], [h2]):
    s_ = sp.solve([h0 * (n + 7) * (n + 8) - 6 * h2, h1 * (n + 8) + 6 * h2] + zero_set, [h0, h1, h2], dict=True)
    ok = ok and s_ == [{h0: 0, h1: 0, h2: 0}]
check("A1g: H1-H4 branches + A1d give h0=h1=h2=0", ok)

# ----------------------------------------------------------------------------------------------
print("== 2. Step 2(b): weights q_w of the seven left words (Lean list order: [Z1,Z2] = b^T Z1 Z2)")
act = {"A": J, "C": lambda f: sp.expand(t * f)}
qw = {
    (): sp.Integer(1), ("A",): (1 - t) / (n + 1), ("C",): t,
    ("A", "A"): (1 - t)**2 / ((n + 1) * (n + 2)), ("A", "C"): t * (1 - t) / (n + 1),
    ("C", "A"): (1 - t) * ((n + 1) * t + 1) / ((n + 1) * (n + 2)), ("C", "C"): t**2,
}
ok = True
for w, q in qw.items():
    for k in range(1, 8):
        f = t**k
        for Z in reversed(w):
            f = act[Z](f)
        ok = ok and zero(br(f, n) - br(q * t**k, n))
check("q_w: <w.(t^k)>_n = <q_w t^k>_n for the 7 words, k=1..7", ok)
check("rho onto P_2: q_[], q_C, q_CC = 1, t, t^2", qw[()] == 1 and qw[("C",)] == t and qw[("C", "C")] == t**2)
W = list(qw.keys())
xd = [-1 / (n + 1), 1, 1 / (n + 1), 0, 0, 0, 0]
xAd = [0, -1 / (n + 1), 0, 1, 0, 1 / (n + 1), 0]
xCd = [0, 0, -1 / (n + 1), 0, 1, 0, 1 / (n + 1)]
for nm, xv in (("delta", xd), ("A^T delta", xAd), ("C delta", xCd)):
    check("qcomb(x_%s) = 0" % nm, zero(sum(c * qw[w] for c, w in zip(xv, W))))


# random tableau checks of vector identities
def rand_tab(s, rng):
    a = [[Fr(rng.randint(-9, 9), rng.randint(1, 5)) if j < i else Fr(0) for j in range(s)] for i in range(s)]
    return a


def nodes(a):
    return [sum(a[i][:i], Fr(0)) for i in range(len(a))]


def mulA(a, v):
    return [sum((a[i][j] * v[j] for j in range(i)), Fr(0)) for i in range(len(a))]


def mulC(a, v):
    c = nodes(a)
    return [c[i] * v[i] for i in range(len(a))]


def peelB(a, b):
    s = len(a)
    return [sum((b[i] * a[i][j] for i in range(s) if i > j), Fr(0)) for j in range(s)]


rng = random.Random(20261204)
ok = True
for trial in range(10):
    a = rand_tab(11, rng)
    b = [Fr(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(11)]
    N = rng.randint(0, 5)
    lv = {(): b, ("A",): peelB(a, b), ("C",): mulC(a, b), ("A", "A"): peelB(a, peelB(a, b)),
          ("A", "C"): mulC(a, peelB(a, b)), ("C", "A"): peelB(a, mulC(a, b)), ("C", "C"): mulC(a, mulC(a, b))}
    c = nodes(a)
    delta = [peelB(a, b)[i] - (1 - c[i]) * b[i] / (N + 1) for i in range(11)]
    for xv, target in ((xd, delta), (xAd, peelB(a, delta)), (xCd, mulC(a, delta))):
        xs = [Fr(sp.Rational(e.subs(n, N)).p, sp.Rational(e.subs(n, N)).q) if not isinstance(e, int) else Fr(e) for e in xv]
        u = [sum((xs[k] * lv[W[k]][i] for k in range(7)), Fr(0)) for i in range(11)]
        ok = ok and u == target
    # lv-word duality: dot(lv[w], v) = dot(b, Z1 Z2 v)
    v = [Fr(rng.randint(-5, 5)) for _ in range(11)]
    for w, u in lv.items():
        f = v
        for Z in reversed(w):
            f = mulA(a, f) if Z == "A" else mulC(a, f)
        ok = ok and sum(u[i] * v[i] for i in range(11)) == sum(b[i] * f[i] for i in range(11))
check("ucomb(x_delta)=delta, ucomb(x_Adelta)=A^T delta, ucomb(x_Cdelta)=C delta; lv[w]^T v = b^T w v (10 random tableaux)", ok)

# ----------------------------------------------------------------------------------------------
print("== 3. Step 2(c),(d): vector identities on random tableaux (0-based)")
ok_c, ok_d, ok_e5 = True, True, True
for trial in range(20):
    a = rand_tab(11, rng)
    c = nodes(a)
    Ac, Cc = mulA(a, c), mulC(a, c)
    ok_c = ok_c and (2 * Ac[1] - Cc[1]) == -c[1]**2 and Ac[1] == 0
    v = [Fr(0)] * 5 + [Fr(rng.randint(-9, 9), rng.randint(1, 3)) for _ in range(6)]  # vanishes on 0..4
    u = [Fr(rng.randint(-9, 9), rng.randint(1, 3)) for _ in range(6)] + [Fr(1)] + [Fr(0)] * 4  # u6 = 1, 0 on 7..10
    Av, Cv = mulA(a, v), mulC(a, v)
    CAv, ACv, AAv = mulC(a, Av), mulA(a, Cv), mulA(a, Av)
    dot = lambda p, q: sum((p[i] * q[i] for i in range(11)), Fr(0))
    ok_d = ok_d and all(AAv[i] == 0 for i in range(7)) and dot(u, AAv) == 0
    ok_d = ok_d and dot(u, CAv) == c[6] * a[6][5] * v[5] and dot(u, ACv) == a[6][5] * c[5] * v[5]
    ok_d = ok_d and dot(u, [CAv[i] - ACv[i] - AAv[i] for i in range(11)]) == (c[6] - c[5]) * a[6][5] * v[5]
    # A2e5 / A2e1 supports with a65 = 0
    a[6][5] = Fr(0)
    Av = mulA(a, v)
    up = peelB(a, u)
    ok_e5 = ok_e5 and all(Av[i] == 0 for i in range(7)) and all(up[i] == 0 for i in range(5, 11))
check("A2c1: (2Ac-Cc) at index 1 = -c_1^2 (0-based), (Ac)_1 = 0", ok_c)
check("A2d: A^2v = 0 on 0..6, u^T A^2 v = 0, u^T CAv = c6 a65 v5, u^T ACv = a65 c5 v5, overlap formula", ok_d)
check("A2e1/A2e5: a65=0 => Av = 0 on 0..6 and A^T u = 0 on 5..10", ok_e5)
pc = al * t + be * J(t) + ga * t**2
check("A2c1: polynomial of al c + be Ac + ga Cc = al t + (be/2+ga) t^2", zero(pc - (al * t + (be / 2 + ga) * t**2)))

# ----------------------------------------------------------------------------------------------
print("== 4. Step 2(e)")
# peelPoly: J^*(omega_n q) = omega_{n+1} q'
qa = sp.symbols("q0:3")
q = sum(qa[i] * t**i for i in range(3))
Q = sp.Poly(sp.expand(q.subs(t, 1 - t)), t)
peel = sum(Q.coeff_monomial(t**j) * (n + 1) / (n + j + 1) * (1 - t)**j for j in range(3))
ok = all(zero(br(q * t**(k + 1), n) / (k + 1) - br(peel * t**k, n + 1) / (n + 1)) for k in range(6))
check("A0m momR_peel: m_n(q)(k+1)/(k+1) = m_{n+1}(peelPoly q)(k), k=0..5, generic quadratic q", ok)
Pn = lambda nu: (nu + 5) * (nu + 6) * (nu + 7) * x**3 - 12 * (nu + 5) * (nu + 6) * x**2 + 36 * (nu + 5) * x - 24
P1 = sp.expand(Pn(n + 1))
check("P_{n+1}(t) orthogonal to 1,t,t^2 for t(1-t)^{n+1}",
      all(zero(br(t**(i + 1) * P1.subs(x, t), n + 1)) for i in range(3)))
check("P_{n+1} has degree 3 in x with leading coeff (n+6)(n+7)(n+8)",
      sp.expand(sp.Poly(P1, x).LC() - (n + 6) * (n + 7) * (n + 8)) == 0)
rho = t * (t - x) * (t - x / 2)
Jr = J(rho)
check("J[t(t-x)(t-x/2)] = t^2(t-x)^2/4", zero(Jr - t**2 * (t - x)**2 / 4))
# H'_j unnormalized: <Jrho>_{n+j}
D2 = 2 * (n + 3) * (n + 4) * (n + 5) * (n + 6) * (n + 7)
N2 = n**2 * x**2 + 13 * n * x**2 - 6 * n * x + 42 * x**2 - 42 * x + 12
D3 = 2 * (n + 4) * (n + 5) * (n + 6) * (n + 7) * (n + 8)
N3 = n**2 * x**2 + 15 * n * x**2 - 6 * n * x + 56 * x**2 - 48 * x + 12
check("(n+2)! L_{n+2}(J rho) = N2/D2", zero(br(Jr, n + 2) - N2 / D2))
check("(n+3)! L_{n+3}(J rho) = N3/D3", zero(br(Jr, n + 3) - N3 / D3))
Ij = [br(t**j * Jr, n) for j in range(3)]
Gam = sp.factor(sp.together(Ij[0] * Ij[2] - Ij[1]**2))
NG, DG = sp.fraction(Gam)
print("   Gamma (unnormalized) =", Gam)
DGc = 4 * (n + 1) * (n + 2)**2 * (n + 3)**2 * (n + 4)**2 * (n + 5)**2 * (n + 6)**2 * (n + 7)


def sylv_res(f, g):
    """Resultant via the Sylvester determinant (independent of sympy.resultant)."""
    F, Gp = sp.Poly(f, x), sp.Poly(g, x)
    a_, b_ = F.all_coeffs(), Gp.all_coeffs()
    m_, k_ = len(a_) - 1, len(b_) - 1
    S = sp.zeros(m_ + k_)
    for i in range(k_):
        for j, cc in enumerate(a_):
            S[i, i + j] = cc
    for i in range(m_):
        for j, cc in enumerate(b_):
            S[k_ + i, i + j] = cc
    return sp.factor(S.det(method="berkowitz"))


NGam = sp.expand(sp.together(Gam * DGc))
check("Gamma * D_Gamma (blueprint's D_Gamma) is a polynomial in n, x", sp.denom(sp.together(NGam)) == 1)
print("   N_Gamma =", sp.factor(NGam), "; degree in x:", sp.Poly(NGam, x).degree())
claimed_res = {
    "H'_2": (N2, 576 * (n + 3)**2 * (n + 4) * (n + 6) * (n + 7)**2),
    "H'_3": (N3, 576 * (n + 4)**2 * (n + 5)**2 * (n + 7) * (n + 8)),
    "Gamma": (NGam, 26873856 * (n + 2)**2 * (n + 3)**4 * (n + 6)**4 * (n + 7)**2),
}
for nm, (Nq, R) in claimed_res.items():
    rs = sylv_res(P1, Nq)
    print("   Sylvester Res_x(P_{n+1}, N_%s) = %s" % (nm, rs))
    check("Res for %s equals blueprint value" % nm, sp.expand(rs - R) == 0)
    check("Res for %s: nonzero const * prod (n+l)^e, l>=1" % nm, factor_ok(R))
# blueprint / log cofactors (verify the identity U P + V N = Res by expansion)
U2 = 12 * (n + 3) * (n + 6) * (n + 7)**3 * (n**2 * x + 14 * n * x - 2 * n + 48 * x - 24)
V2 = -12 * (n + 3) * (n + 6)**2 * (n + 7)**2 * (n**3 * x**2 + 23 * n**2 * x**2 - 8 * n**2 * x + 176 * n * x**2 - 120 * n * x + 448 * x**2 - 448 * x + 48)
U3 = 12 * (n + 4) * (n + 7) * (n + 8)**2 * (n**3 * x + 21 * n**2 * x - 2 * n**2 + 146 * n * x - 30 * n + 336 * x - 106)
V3 = -12 * (n + 4) * (n + 6) * (n + 7) * (n + 8) * (n**4 * x**2 + 29 * n**3 * x**2 - 8 * n**3 * x + 314 * n**2 * x**2 - 166 * n**2 * x + 1504 * n * x**2 - 1138 * n * x + 36 * n + 2688 * x**2 - 2576 * x + 216)
UG = 46656 * (n + 3)**2 * (n + 6)**4 * (n + 7)**2 * (n**7 * x**3 + 41 * n**6 * x**3 - 12 * n**6 * x**2 + 685 * n**5 * x**3 - 436 * n**5 * x**2 + 44 * n**5 * x + 5987 * n**4 * x**3 - 6100 * n**4 * x**2 + 1424 * n**4 * x - 24 * n**4 + 28882 * n**3 * x**3 - 41532 * n**3 * x**2 + 15948 * n**3 * x - 1200 * n**3 + 72524 * n**2 * x**3 - 138944 * n**2 * x**2 + 76648 * n**2 * x - 11448 * n**2 + 71304 * n * x**3 - 186608 * n * x**2 + 141424 * n * x - 32160 * n - 10080 * x**3 - 13440 * x**2 + 30624 * x - 10464)
VG = -15552 * (n + 3)**2 * (n + 6)**4 * (n + 7)**2 * (n**6 * x**2 + 38 * n**5 * x**2 - 8 * n**5 * x + 565 * n**4 * x**2 - 248 * n**4 * x + 4112 * n**3 * x**2 - 2760 * n**3 * x + 96 * n**3 + 14596 * n**2 * x**2 - 13384 * n**2 * x + 1056 * n**2 + 19664 * n * x**2 - 25264 * n * x + 3072 * n - 2688 * x**2 - 6720 * x + 960)
NG_log = 3 * (n**4 * x**4 + 24 * n**3 * x**4 - 16 * n**3 * x**3 + 215 * n**2 * x**4 - 288 * n**2 * x**3 + 96 * n**2 * x**2 + 852 * n * x**4 - 1712 * n * x**3 + 1128 * n * x**2 - 240 * n * x + 1260 * x**4 - 3360 * x**3 + 3312 * x**2 - 1440 * x + 240)
check("N_Gamma (log) = my N_Gamma", sp.expand(NG_log - NGam) == 0)
for nm, U, V, Nq in (("H'_2", U2, V2, N2), ("H'_3", U3, V3, N3), ("Gamma", UG, VG, NGam)):
    check("Bezout identity U P_{n+1} + V N = Res for %s" % nm,
          sp.expand(U * P1 + V * Nq - claimed_res[nm][1]) == 0)
# direct gcd check at n = 0..40: P_{n+1} and each N have no common root
ok = True
for nn in range(41):
    for nm, (Nq, _) in claimed_res.items():
        g = sp.gcd(sp.Poly(P1.subs(n, nn), x), sp.Poly(Nq.subs(n, nn), x))
        ok = ok and g.degree() == 0
check("gcd(P_{n+1}, N) = 1 for n = 0..40 (all three)", ok)
# monomials
for a_ in (2, 3):
    Jm = t**(a_ + 1) / (a_ + 1)
    check("monomial t^%d: <J t^a>_{n+2}, <J t^a>_{n+3} nonzero product form" % a_,
          factor_ok(br(Jm, n + 2)) and factor_ok(br(Jm, n + 3)))
    hk2 = sp.factor(sp.Matrix([[I(a_ + 1 + i + j, n) for j in range(2)] for i in range(2)]).det())
    print("   Hankel(%d,2;n) =" % (a_ + 1), hk2)
    check("Hankel(%d,2;n) nonzero product form" % (a_ + 1), factor_ok(hk2))
# I1=c8 I0, I2=c8 I1 => Gamma = 0 (trivial algebra)
I0s, I1s, I2s = sp.symbols("I0 I1 I2")
check("I1 = c8 I0, I2 = c8 I1 => Gamma = 0", sp.expand((I0s * I2s - I1s**2).subs({I2s: c8 * I1s}).subs({I1s: c8 * I0s})) == 0)

# ----------------------------------------------------------------------------------------------
print("== 5. Step 3")
# G_j for monomial h = t^d
ok = True
for d in (1, 2, 3):
    g = (t - y) * t**d
    for j in range(5):
        # L_{n+j}(g) * (n+j)! = <g>_{n+j};  claimed G_j = d!/(n+j+d+1)! ((d+1)/(n+d+j+2) - y)
        lhs = br(g, n + j)
        rhs = sp.factorial(d) / sp.prod([n + j + l for l in range(1, d + 2)]) * ((d + 1) / (n + d + j + 2) - y)
        ok = ok and zero(lhs - rhs)
check("A3d: G_j closed form for h = t^d, d=1..3, j=0..4", ok)
ok = True
for d in (1, 2, 3):
    yj = lambda j: sp.Rational(1, 1) * (d + 1) / (n + d + j + 2)
    ok = ok and factor_ok(yj(1) - yj(2)) and factor_ok(yj(2) - yj(3)) and zero(1 - yj(3) - (n + 4) / (n + d + 5))
    hk3 = sp.factor(sp.Matrix([[I(d + i + j, n) for j in range(3)] for i in range(3)]).det())
    ok = ok and factor_ok(hk3)
    print("   d=%d: y1-y2 = %s, y2-y3 = %s, Hankel(%d,3;n) = %s" % (d, sp.factor(yj(1) - yj(2)), sp.factor(yj(2) - yj(3)), d, hk3))
check("A3d: R2/R3 values distinct, 1 - y3 = (n+4)/(n+d+5), Hankel(d,3;n) nonzero", ok)
# families: h of each family satisfies the three lem:hforms conditions with the normalized moments
fams = {"geo": ([1, x, x**2, x**3], t * (t - x) * (2 * t - x)), "m4": ([0, 0, 0, 1], t * (t - x)),
        "m1": ([1, 0, 0, 0], t**2 * (t - x))}
for nm, (M, hf) in fams.items():
    P = sp.Poly(sp.expand(hf), t)
    co = [P.coeff_monomial(t**k) for k in (1, 2, 3)]
    check("family %s: h satisfies the three conditions" % nm,
          all(zero(e.subs({al: co[0], be: co[1], ga: co[2]})) for e in conds(M)))
check("A3e H2: be t^2 + ga t^3 = ga t^2 (t - x), x = -be/ga",
      zero(be * t**2 + ga * t**3 - ga * t**2 * (t + be / ga)))
check("A3e H4: al t + be t^2 = be t (t - x), x = -al/be", zero(al * t + be * t**2 - be * t * (t + al / be)))
check("A3e H5: t(t-x)(t-x/2) = (1/2) t(t-x)(2t-x)", zero(t * (t - x) * (t - x / 2) - t * (t - x) * (2 * t - x) / 2))
check("Hankel(1,4;n) nonzero product form", factor_ok(sp.Matrix([[I(1 + i + j, n) for j in range(4)] for i in range(4)]).det()))
# weight of (C - y I) u is (t - y) q: momR shift
qq = sum(qa[i] * t**i for i in range(3))
check("A0l: m_{k+1}(q) - y m_k(q) = m_k((t-y) q)", all(zero(br(qq * t**(k + 1), n) - y * br(qq * t**k, n) - br((t - y) * qq * t**k, n)) for k in range(5)))

# ----------------------------------------------------------------------------------------------
print("== 6. Interface (blueprint section 4) against Steps 4-5")
a0, a1, a2, a3 = sp.symbols("a0:4")
psi = a0 + a1 * t + a2 * t**2 + a3 * t**3
dd = a3 * t**2 + (a2 + a3 * y) * t + (a1 + a2 * y + a3 * y**2)
check("divided difference: (psi(t) - psi(y)) = (t-y) * dd", zero(psi - psi.subs(t, y) - (t - y) * dd))
check("geo: J h = t^2 (t-x)^2 / 2", zero(J(t * (t - x) * (2 * t - x)) - t**2 * (t - x)**2 / 2))
for d, hf in ((1, t * (t - x)), (2, t**2 * (t - x))):
    F = sp.cancel(J(J(hf)) / t**d)
    check("Step 4 F = J^2h/t^d = t^2/(d+2) (t/(d+3) - x/(d+1)), d=%d" % d,
          zero(F - t**2 / (d + 2) * (t / (d + 3) - x / (d + 1))))
# (n+j)! G_j = (1-y) U_j - U_{j+1}, U_i = <(1-t)^i h>_n
hg = t * (t - x) * (2 * t - x)
ok = all(zero(br((t - y) * hg, n + j) - ((1 - y) * br((1 - t)**j * hg, n) - br((1 - t)**(j + 1) * hg, n))) for j in range(4))
check("(n+j)! G_j = (1-y) U_j - U_{j+1}", ok)
# R1: <t^i (t-c8) g> = 0  <=> kernel of [B_{i+j}] and I_{i+1} = c8 I_i with I_i = B_{i+1} - y B_i
Bs = sp.symbols("B0:5")
lhs = [sum(Bs[i + j] * cf for j, cf in enumerate(sp.Poly(sp.expand((t - y) * (t - c8)), t).all_coeffs()[::-1])) for i in range(3)]
Ii = [Bs[i + 1] - y * Bs[i] for i in range(4)]
check("R1: kernel row i = I_{i+1} - c8 I_i", all(sp.expand(lhs[i] - (Ii[i + 1] - c8 * Ii[i])) == 0 for i in range(3)))
# eq:evaluation: with <t^j psi_e> = x^{j-1} (j=1..4): <t psi_e F> = F(x) for F in P_3
fF = sp.symbols("f0:4")
Fp = sum(fF[k] * t**k for k in range(4))
mom = {j: x**(j - 1) for j in range(1, 5)}
val = sum(fF[k] * mom[k + 1] for k in range(4))
check("eq:evaluation corrected: <t psi F> = F(x) given <t^j psi> = x^{j-1}", zero(val - Fp.subs(t, x)))
# R4 Step 5: G3 = 0 with y = 1 <=> <(1-t)^{n+4} h> = 0 ; and integration by parts identity
check("Step 5 R4: <(t-1)h>_{n+3} = -<h>_{n+4}", zero(br((t - 1) * hg, n + 3) + br(hg, n + 4)))
check("Step 5 R4: <h>_{n+4} = (n+4) <t^2(t-x)^2/2>_{n+3}", zero(br(hg, n + 4) - (n + 4) * br(t**2 * (t - x)**2 / 2, n + 3)))
# MomNorm normalization: psi_e = psi/n!  (Lmom n (X^j psi) = <t^j psi>_n / n!)
print("   (psi_e = psi/n!: immediate from Lmom n f = <f>_n/n!)")

print()
print("ALL PASS" if not FAIL else "FAILURES: %s" % FAIL)
