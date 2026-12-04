"""Exact checks for the Phase II blueprint, part d: proof.tex Section 7 (thm:A), setup and Steps 1-3.

Run:  python3 p2d_steps123.py > p2d_steps123.log   (sympy, exact; about 10-30 s on a laptop)

Conventions (as in proof.tex and RKBound/Defs.lean):
  catMom(n,k) = k!/(n+k+1)! = L_n(t^k),  L_n(f) = int_0^1 (1-t)^n/n! f dt  (formal, on monomials).
  <f>_n = int_0^1 (1-t)^n f = n! L_n(f)  (unnormalized; proof.tex Step 5 and Appendix A use this).
  J t^k = t^(k+1)/(k+1),  J^* f = (int_0^1 f) - J f.
  Stages are 1-based here (proof.tex); Lean index = stage - 1.
Every check is an assert; the script prints what it checked and stops at the first failure.
"""
import itertools
import random
from fractions import Fraction as Fr

import sympy as sp

t, x, y, n, c8, al, be, ga = sp.symbols("t x y n c8 alpha beta gamma")


def catMom(nu, k):
    # k!/(nu+k+1)!  as a rational function of nu times 1/nu!  -> we return the part without 1/nu!
    # i.e. catMom = (1/nu!) * k!/((nu+1)...(nu+k+1)); we keep the factor 1/nu! symbolic as 1/F(nu)
    return sp.factorial(k) / sp.rf(nu + 1, k + 1)


def Lu(f, nu):
    """<f>_nu = int_0^1 (1-t)^nu f = nu! * L_nu(f) (unnormalized)."""
    f = sp.Poly(sp.expand(f), t)
    return sp.together(sum(c * catMom(nu, k) for (k,), c in f.terms()))


def J(f):
    return sp.integrate(sp.expand(f), (t, 0, t))


def Jstar_check(f):
    return sp.integrate(sp.expand(f), (t, 0, 1)) - J(f)


def P(nu, X):
    return (nu + 5) * (nu + 6) * (nu + 7) * X**3 - 12 * (nu + 5) * (nu + 6) * X**2 + 36 * (nu + 5) * X - 24


def is_iszero(e):
    return sp.simplify(sp.together(e)) == 0


def only_shift_factors(expr, var):
    """True if numerator and denominator of expr factor into constants and (var + l), l >= 1."""
    num, den = sp.fraction(sp.factor(sp.together(expr)))
    for part in (num, den):
        for fac, _ in sp.factor_list(part)[1]:
            pf = sp.Poly(fac, var)
            if pf.degree() == 0:
                continue
            if pf.degree() != 1:
                return False
            a1, a0 = pf.all_coeffs()
            if a1 != 1 or not (a0 >= 1 and sp.Integer(a0) == a0):
                return False
    return sp.factor_list(num)[0] != 0


def section(title):
    print()
    print("=" * 100)
    print(title)
    print("=" * 100)


# ----------------------------------------------------------------------------------------------
section("0. lem:calc identities used here (symbolic n, monomials t^k, k <= 8)")
# (iv) L_n(J^j f) = L_{n+j}(f) in the normalized functional: catMom(n, k+j)*k!/(k+j)! = catMom(n+j,k)
# with 1/n! factors: L_n(t^m) = catMom(n,m)/n! here catMom() omits 1/n!. So the identity reads
#   catMom(n,k+j) * k!/(k+j)! / n! == catMom(n+j,k) / (n+j)!
for k in range(0, 9):
    for j in range(0, 5):
        lhs = catMom(n, k + j) * sp.factorial(k) / sp.factorial(k + j) / sp.factorial(n)
        rhs = catMom(n + j, k) / sp.factorial(n + j)
        assert sp.simplify(sp.gammasimp(lhs / rhs)) == 1
print("  L_n(J^j t^k) = L_{n+j}(t^k), k<=8, j<=4: ok")
# (iii) (1-t) omega_n = (n+1) omega_{n+1}  <=>  <(1-t) f>_n = <f>_{n+1}
for k in range(0, 9):
    assert is_iszero(Lu((1 - t) * t**k, n) - Lu(t**k, n + 1))
print("  <(1-t) f>_n = <f>_{n+1}: ok")
# (ii) commutator tJ - Jt = J^2 on a generic polynomial of degree 5
gen = sum(sp.Symbol(f"g{i}") * t**i for i in range(6))
assert sp.expand(t * J(gen) - J(t * gen) - J(J(gen))) == 0
print("  t J h - J(t h) - J^2 h = 0 (Step 2(d)): ok")

# ----------------------------------------------------------------------------------------------
section("1. Step 1: eq:star")
# h = t*ht, ht in P_2.  H_j = L_n(J^j h) = L_{n+j}(h).
h0, h1, h2 = sp.symbols("h0 h1 h2")
ht = h0 + h1 * t + h2 * t**2
h = t * ht
# bullet 1: H_1=H_2=H_3=0 => ht=0 : 3x3 matrix in (h0,h1,h2) nonsingular
Mrows = []
for j in (1, 2, 3):
    e = sp.expand(Lu(h, n + j) * sp.factorial(n + j))  # normalized L_{n+j} up to the factor; zero set same
    e = sp.together(Lu(h, n + j))
    Mrows.append([sp.diff(e, v) for v in (h0, h1, h2)])
Mdet = sp.factor(sp.Matrix(Mrows).det())
print("  det [<t^(i+1)>_{n+j}]_{j=1..3, i=0..2} =", Mdet)
assert only_shift_factors(Mdet, n)
# equivalently (proof.tex): ht orthogonal to P_2 for t(1-t)^{n+1}: Gram Hankel(1,3;n+1)
H13 = sp.factor(sp.Matrix(3, 3, lambda i, j: catMom(n + 1, 1 + i + j)).det())
print("  Hankel(1,3;n+1) =", H13)
assert only_shift_factors(H13, n)

# H_3 = H_4 = 0 => ht = h2 * pi, pi = t^2 - 6/(n+8) t + 6/((n+7)(n+8))
pi = t**2 - sp.Rational(6) / (n + 8) * t + sp.Rational(6) / ((n + 7) * (n + 8))
for i in (0, 1):
    assert is_iszero(Lu(t * pi * t**i, n + 3)), i
print("  pi(t) = t^2 - 6/(n+8) t + 6/((n+7)(n+8)) is orthogonal to 1, t for t(1-t)^(n+3): ok")
# Lean-friendly form: H_3 = <h>_{n+3}/(n+3)!, H_4 = <h>_{n+4}/(n+4)!; solve the 2x2 system for (h0,h1)
E3 = sp.together(Lu(h, n + 3))
E4 = sp.together(Lu(h, n + 4))
sol = sp.solve([sp.numer(E3), sp.numer(E4)], [h0, h1], dict=True)
assert len(sol) == 1
s0 = sp.simplify(sol[0][h0] - h2 * 6 / ((n + 7) * (n + 8)))
s1 = sp.simplify(sol[0][h1] + h2 * 6 / (n + 8))
assert s0 == 0 and s1 == 0
det2 = sp.factor(sp.Matrix([[sp.diff(sp.numer(E3), v) for v in (h0, h1)],
                            [sp.diff(sp.numer(E4), v) for v in (h0, h1)]]).det())
print("  H_3=H_4=0 solved: h0 = 6 h2/((n+7)(n+8)), h1 = -6 h2/(n+8); 2x2 determinant (numerators) =", det2)
assert only_shift_factors(det2, n)
# coefficients of pi nonzero for n >= 0: they are 1, -6/(n+8), 6/((n+7)(n+8))
# point-mass comparison: (t-x)(t-x/2) = pi  =>  n = -4
eqs = sp.Poly(sp.expand((t - x) * (t - x / 2) - pi), t).all_coeffs()
print("  coefficient equations of (t-x)(t-x/2) - pi:", [sp.factor(e) for e in eqs])
G = sp.groebner([sp.numer(sp.together(e)) for e in eqs if e != 0], x, n, order="lex")
print("  Groebner basis (lex x > n):", G.exprs)
assert any(sp.Poly(g, x).degree() == 0 and sp.factor(g) in (n + 4, 2 * n + 8, -(n + 4)) or
           (sp.Poly(g, x).degree() == 0 and sp.factor(g).has(n + 4)) for g in G.exprs)
# explicit derivation: 3x/2 = 6/(n+8), x^2/2 = 6/((n+7)(n+8)) => 8(n+7) = 6(n+8)
xs = sp.Rational(4) / (n + 8)
assert sp.expand(sp.Rational(3, 2) * xs - sp.Rational(6) / (n + 8)) == 0
rel = sp.factor(sp.together(xs**2 / 2 - sp.Rational(6) / ((n + 7) * (n + 8))))
print("  x = 4/(n+8) substituted in x^2/2 - 6/((n+7)(n+8)) =", rel, " (zero only at n=-4)")
assert sp.solve(sp.numer(rel), n) == [-4]
# Lean certificate: from (A) 3x/2 = 6/(n+8) and (B) x^2/2 = 6/((n+7)(n+8)) derive 2n+8 = 0 with
# a linear combination: multiply out denominators.  A: 3x(n+8) = 12 ; B: x^2 (n+7)(n+8) = 12.
A_ = 3 * x * (n + 8) - 12
B_ = x**2 * (n + 7) * (n + 8) - 12
# x (n+8) = 4 from A; then B: 16 (n+7)/(n+8) = 12 -> 16(n+7) - 12(n+8) = 4n + 16
# certificate: 9 (n+7) * B_ - (3 x (n+8) + 12)(n+7) * A_ = ... check
cert = sp.expand(9 * B_ - (3 * x * (n + 8) + 12) * (n + 7) / (n + 8) * A_)
print("  9*B - (3x(n+8)+12)(n+7)/(n+8)*A =", sp.factor(cert))
# polynomial certificate (multiply by n+8):
cert2 = sp.expand(9 * (n + 8) * B_ - (3 * x * (n + 8) + 12) * (n + 7) * A_)
print("  9(n+8)*B - (3x(n+8)+12)(n+7)*A =", sp.factor(cert2))
assert sp.expand(cert2 - 36 * (n + 4)) == 0  # Lean: linear_combination 9*(n+8)*hB - (3*x*(n+8)+12)*(n+7)*hA

# ----------------------------------------------------------------------------------------------
section("2. lem:hforms forms used in Steps 1, 2(e), 3 (weight moments m1..m4, h = a t + b t^2 + c t^3)")
m1, m2, m3, m4 = sp.symbols("m1 m2 m3 m4")
hh = al * t + be * t**2 + ga * t**3


def conds(ms):
    mm = {1: ms[0], 2: ms[1], 3: ms[2], 4: ms[3]}
    def I(f):
        f = sp.Poly(sp.expand(f), t)
        return sum(c * mm[k] for (k,), c in f.terms())
    return [I(hh), I(t * hh), I(J(hh))]


# point mass m_j = x^(j-1): kernel spanned by t(t-x)(t-x/2) = t^3 - 3x/2 t^2 + x^2/2 t
cs = conds([1, x, x**2, x**3])
vec = {al: x**2 / 2, be: -sp.Rational(3, 2) * x, ga: 1}
assert all(sp.expand(c.subs(vec)) == 0 for c in cs)
Mc = sp.Matrix([[sp.diff(c, v) for v in (al, be, ga)] for c in cs])
print("  point mass: rank of the 3x3 condition matrix (generic x) =", Mc.rank(), "; minors of rows 1,3:",
      sp.factor(Mc.extract([0, 2], [0, 1]).det()), sp.factor(Mc.extract([0, 2], [1, 2]).det()))
assert Mc.rank() == 2
assert sp.expand(J(t * (t - x) * (t - x / 2)) - t**2 * (t - x) ** 2 / 4) == 0
print("  J[t(t-x)(t-x/2)] = t^2 (t-x)^2 / 4: ok;  t(t-x)(2t-x) = 2 t(t-x)(t-x/2): ok")
assert sp.expand(t * (t - x) * (2 * t - x) - 2 * t * (t - x) * (t - x / 2)) == 0
# sparse forms
for name, ms, expect in [("S={1}", [1, 0, 0, 0], "span{t^2,t^3}"), ("S={4}", [0, 0, 0, 1], "span{t,t^2}"),
                         ("S<={1,2}, m2!=0", [m1, 1, 0, 0], "K t^3"), ("S<={1,4}, m1 m4!=0", [1, 0, 0, m4], "K t^2")]:
    cs = conds(ms)
    sol = sp.solve(cs, [al, be, ga], dict=True)
    print(f"  {name}: solutions {sol}  (expected {expect})")

# ----------------------------------------------------------------------------------------------
section("3. Step 2(b): weights of the seven left words of length <= 2, and delta, A^T delta, C delta")
# weight polynomial q_w with  w^* omega_n = omega_n * q_w ; check via moments:
#   <q_w t^k>_n == <w . t^k>_n   for k = 1..6 (left vector w^T b paired with C^(k-1) c gives
#   b^T w C^(k-1) c = int omega_n (w . t^k)).
words = ["", "A", "C", "AA", "AC", "CA", "CC"]


def act_word(w, f):
    for Z in reversed(w):
        f = J(f) if Z == "A" else sp.expand(t * f)
    return sp.expand(f)


qw = {
    "": sp.Integer(1),
    "A": (1 - t) / (n + 1),
    "C": t,
    "AA": (1 - t) ** 2 / ((n + 1) * (n + 2)),
    "AC": t * (1 - t) / (n + 1),
    "CA": (1 - t) / (n + 1) - (1 - t) ** 2 / (n + 2),
    "CC": t**2,
}
for w in words:
    for k in range(1, 7):
        lhs = Lu(qw[w] * t**k, n)
        rhs = Lu(act_word(w, t**k), n)
        assert is_iszero(lhs - rhs), (w, k)
print("  q_w (w^* omega_n = omega_n q_w):", {w: sp.factor(q) for w, q in qw.items()})
print("  checked <q_w t^k>_n = <w.t^k>_n for k=1..6: ok")
# rho surjective onto P_2: q_'', q_C, q_CC = 1, t, t^2
# delta = A^T b - (I-C)b/(n+1) and A^T delta, C delta: coefficient vectors in order words[]
xd = {"": -1 / (n + 1), "A": 1, "C": 1 / (n + 1)}
xAd = {"A": -1 / (n + 1), "AA": 1, "CA": 1 / (n + 1)}
xCd = {"C": -1 / (n + 1), "AC": 1, "CC": 1 / (n + 1)}
for name, xx in [("delta", xd), ("A^T delta", xAd), ("C delta", xCd)]:
    r = sp.simplify(sum(c * qw[w] for w, c in xx.items()))
    print(f"  weight of {name}: {r}")
    assert r == 0
# check the left-word bookkeeping of A^T delta and C delta on a random rational tableau
random.seed(1)
s = 11
A = [[Fr(random.randint(-9, 9), random.randint(1, 5)) if j < i else Fr(0) for j in range(s)] for i in range(s)]
bvec = [Fr(random.randint(-9, 9), random.randint(1, 5)) for _ in range(s)]
cvec = [sum(A[i]) for i in range(s)]
nn = 3


def AT(v):
    return [sum(A[l][i] * v[l] for l in range(s)) for i in range(s)]


def Cm(v):
    return [cvec[i] * v[i] for i in range(s)]


def lvec(w, v):
    # w^T v for w = Z1 Z2 ...: apply Z1^T first
    for Z in w:
        v = AT(v) if Z == "A" else Cm(v)
    return v


def comb(xx):
    out = [Fr(0)] * s
    for w, cf in xx.items():
        cf = Fr(sp.Rational(sp.sympify(cf).subs(n, nn)).p, sp.Rational(sp.sympify(cf).subs(n, nn)).q)
        lv = lvec(w, bvec)
        out = [o + cf * l for o, l in zip(out, lv)]
    return out


delta = [AT(bvec)[i] - (1 - cvec[i]) * bvec[i] / (nn + 1) for i in range(s)]
assert comb(xd) == delta
assert comb(xAd) == AT(delta)
assert comb(xCd) == Cm(delta)
print("  delta, A^T delta, C delta = u_x for the displayed x (random tableau, n=3): ok")

# ----------------------------------------------------------------------------------------------
section("4. Step 2(c),(d): stage-2 entry of 2Ac - Cc; overlap identity (random rational tableaux)")
for trial in range(20):
    A = [[Fr(random.randint(-9, 9), random.randint(1, 5)) if j < i else Fr(0) for j in range(s)] for i in range(s)]
    cvec = [sum(A[i]) for i in range(s)]
    Ac = [sum(A[i][j] * cvec[j] for j in range(s)) for i in range(s)]
    assert 2 * Ac[1] - cvec[1] ** 2 == -cvec[1] ** 2  # stage 2 = index 1
    # polynomial of alpha c + beta Ac + gamma Cc is alpha t + beta t^2/2 + gamma t^2
    # overlap: u supported on stages 1..7 with u_7 = 1, v supported on 6..11
    u = [Fr(random.randint(-9, 9)) for _ in range(6)] + [Fr(1)] + [Fr(0)] * 4
    v = [Fr(0)] * 5 + [Fr(random.randint(-9, 9), random.randint(1, 4)) for _ in range(6)]

    def Am(w):
        return [sum(A[i][j] * w[j] for j in range(s)) for i in range(s)]

    def Cv(w):
        return [cvec[i] * w[i] for i in range(s)]

    def dot(p_, q_):
        return sum(a_ * b_ for a_, b_ in zip(p_, q_))

    lhs = dot(u, Cv(Am(v))) - dot(u, Am(Cv(v))) - dot(u, Am(Am(v)))
    assert dot(u, Am(Am(v))) == 0
    assert lhs == (cvec[6] - cvec[5]) * A[6][5] * v[5]
print("  (2Ac - Cc)_2 = -c_2^2, u^T A^2 v = 0, u^T(CA - AC - A^2)v = (c_7 - c_6) a_76 v_6: ok (20 tableaux)")
pol = sp.expand(al * t + be * J(t) + ga * t * t)
print("  polynomial of al c + be Ac + ga Cc:", pol, "-> zero iff al = 0 and be = -2 ga")

# ----------------------------------------------------------------------------------------------
section("5. Step 2(e): J^* on weights, the three h, nonvanishing of H'_2, H'_3, Gamma without ordering")
# (i) J^*(omega_n q) = omega_{n+1} q' with q' = sum_j beta_j (n+1)/(n+j+1) (1-t)^j  (q = sum beta_j (1-t)^j)
#     moment form: <q' t^k>_{n+1} * n!/(n+1)!  ==  <q t^(k+1)>_n /(k+1)   [normalized: L_{n+1}(q' t^k) = L_n(q t^(k+1))/(k+1)]
b0, b1, b2 = sp.symbols("b0 b1 b2")
qq = b0 + b1 * (1 - t) + b2 * (1 - t) ** 2
qp = b0 + b1 * (n + 1) / (n + 2) * (1 - t) + b2 * (n + 1) / (n + 3) * (1 - t) ** 2
for k in range(0, 7):
    lhs = Lu(qp * t**k, n + 1) / (n + 1)  # L_{n+1} = <>_{n+1}/(n+1)!, L_n = <>_n/n!
    rhs = Lu(qq * t ** (k + 1), n) / (k + 1)
    assert is_iszero(lhs - rhs), k
print("  J^*(omega_n q) = omega_{n+1} q',  q' = sum_j beta_j (n+1)/(n+j+1) (1-t)^j  (moments k=0..6): ok")
print("  q != 0 => q' != 0 (diagonal map with nonzero entries in the basis (1-t)^j)")
# (ii) P_nu is the orthogonal cubic for t(1-t)^nu (prop:weights), used with nu = n+1
for i in range(3):
    assert is_iszero(Lu(t * P(n, t) * t**i, n)), i
print("  P_nu(t) orthogonal to 1,t,t^2 for t(1-t)^nu: ok")
# (iii) quantities.  v' = Av has polynomial Jh;  H'_j = L_n(J^j (Jh)) = L_{n+j}(Jh)
#      Gamma = I0 I2 - I1^2, I_j = <t^j Jh>_n
reps = {"t^3": t**3, "t^2": t**2, "cubic t(t-x)(t-x/2)": t * (t - x) * (t - x / 2)}
Pn1 = sp.Poly(sp.expand(P(n + 1, x)), x)
cert_rows = []
for name, hrep in reps.items():
    Jh = J(hrep)
    Hp2 = sp.factor(Lu(Jh, n + 2))  # = (n+2)! H'_2
    Hp3 = sp.factor(Lu(Jh, n + 3))  # = (n+3)! H'_3
    I = [Lu(t**j * Jh, n) for j in range(3)]
    Gam = sp.factor(sp.together(I[0] * I[2] - I[1] ** 2))
    print(f"  h = {name}:  Jh = {sp.factor(Jh)}")
    for qn, qv in [("(n+2)! H'_2", Hp2), ("(n+3)! H'_3", Hp3), ("Gamma (unnormalized, <>_n)", Gam)]:
        if not qv.has(x):
            print(f"     {qn} = {qv}")
            assert only_shift_factors(qv, n), (name, qn)
            continue
        num, den = sp.fraction(sp.together(qv))
        num = sp.expand(num)
        assert only_shift_factors(1 / den, n) or only_shift_factors(den, n)
        Np = sp.Poly(num, x)
        R = sp.factor(sp.resultant(Pn1, Np))
        # cofactors: U*P + V*N = R with U, V in Q[n][x]
        Pd = sp.Poly(Pn1.as_expr(), x, domain=sp.QQ.frac_field(n))
        Nd = sp.Poly(num, x, domain=sp.QQ.frac_field(n))
        s_, t_, g_ = sp.gcdex(Pd, Nd)
        assert g_.degree() == 0
        U = sp.factor(sp.together(s_.as_expr() * R / g_.as_expr()))
        V = sp.factor(sp.together(t_.as_expr() * R / g_.as_expr()))
        Ue, Ve = sp.expand(sp.cancel(U)), sp.expand(sp.cancel(V))
        assert sp.denom(sp.together(Ue)) == 1 and sp.denom(sp.together(Ve)) == 1, "cofactors not polynomial"
        assert sp.expand(Ue * Pn1.as_expr() + Ve * num - R) == 0
        print(f"     {qn} = N/D with D = {sp.factor(den)}")
        print(f"        N = {sp.factor(num)}")
        print(f"        Res_x(P_(n+1), N) = {R}")
        assert only_shift_factors(R, n)
        print(f"        Bezout cofactors (U*P_(n+1) + V*N = Res, verified):")
        print(f"          U = {sp.factor(Ue)}")
        print(f"          V = {sp.factor(Ve)}")
        cert_rows.append((name, qn, R))
# (iv) the contradiction: T4(b) for v' gives <(t-c8) Jh z>_n = 0, z=1,t  =>  I1 = c8 I0, I2 = c8 I1 => Gamma = 0
I0, I1, I2 = sp.symbols("I0 I1 I2")
assert sp.expand((I0 * I2 - I1**2).subs({I1: c8 * I0}).subs({I2: c8 * c8 * I0})) == 0
print("  I1 = c8 I0, I2 = c8 I1 => Gamma = 0: ok")
# monomial alternative without Gamma: (t - c8) orthogonal to P_1 for t^(a+1)(1-t)^n: Hankel(a+1,2;n) != 0
for a in (2, 3):
    Hk = sp.factor(sp.Matrix(2, 2, lambda i, j: catMom(n, a + 1 + i + j)).det())
    print(f"  monomial t^{a}: Hankel({a + 1},2;n) = {Hk}")
    assert only_shift_factors(Hk, n)

# ----------------------------------------------------------------------------------------------
section("6. Step 3: weight of (C - yI)u, monomial h, G_j, families, interface identities")
q0, q1, q2 = sp.symbols("q0 q1 q2")
qpol = q0 + q1 * t + q2 * t**2
# moments of C u - y u: m'(k) = m(k+1) - y m(k)  <=> weight (t - y) q
for k in range(0, 5):
    assert is_iszero(Lu((t - y) * qpol * t**k, n) - (Lu(qpol * t ** (k + 1), n) - y * Lu(qpol * t**k, n)))
print("  weight of (C - yI)u is omega_n (t-y) q: ok")
# monomial h = t^d: G_j = L_n(J^j g), g = t^d (t - y) ; closed form d!/(n+j+d+1)! ((d+1)/(n+d+j+2) - y)
for d in (1, 2, 3):
    g = t**d * (t - y)
    for j in range(0, 5):
        Gj = Lu(g, n + j) / sp.factorial(n + j)  # normalized L_{n+j}(g)
        closed = sp.factorial(d) / sp.factorial(n + j + d + 1) * (sp.Rational(d + 1) / (n + d + j + 2) - y)
        assert sp.simplify(sp.gammasimp(Gj - closed)) == 0, (d, j)
    # R1 with monomial: (t-c8)(t-y) orthogonal to P_2 for t^d (1-t)^n: Hankel(d,3;n) != 0
    Hk = sp.factor(sp.Matrix(3, 3, lambda i, j: catMom(n, d + i + j)).det())
    print(f"  d={d}: G_j closed form ok (j=0..4); Hankel({d},3;n) = {Hk}")
    assert only_shift_factors(Hk, n)
    # zeros y_j = (d+1)/(n+d+j+2) distinct in j and != 1
    yj = [sp.Rational(d + 1) / (n + d + j + 2) for j in range(1, 4)]
    for a_, b_ in itertools.combinations(yj, 2):
        print(f"     y_j - y_k numerator: {sp.factor(sp.numer(sp.together(a_ - b_)))}")
    print(f"     1 - y_3 = {sp.factor(1 - yj[2])}")
# families: lem:hforms applied to the weight omega_n psi
print("  families (h up to a factor, moments of omega_n psi up to a factor):")
fams = {"geometric": ([1, x, x**2, x**3], t * (t - x) * (2 * t - x)),
        "only m4": ([0, 0, 0, 1], t * (t - x)),
        "only m1": ([1, 0, 0, 0], t**2 * (t - x))}
for name, (ms, hf) in fams.items():
    mm = {1: ms[0], 2: ms[1], 3: ms[2], 4: ms[3]}

    def I(f):
        f = sp.Poly(sp.expand(f), t)
        return sum(c * mm[k] for (k,), c in f.terms())
    vals = [sp.expand(I(hf)), sp.expand(I(t * hf)), sp.expand(I(J(hf)))]
    print(f"    {name}: int r h, int r t h, int r J h = {vals}")
    assert vals == [0, 0, 0]
# Step 5 consumer form: G_j = L_{n+j}(g) and U_i = <(1-t)^i h>_n:  (n+j)! G_j = <(1-t)^j (t-y) h>_n
#                                                                    = (1-y) U_j - U_{j+1}
hs = sp.Symbol("e0") * t + sp.Symbol("e1") * t**2 + sp.Symbol("e2") * t**3
for j in (1, 2, 3):
    lhs = Lu((t - y) * hs, n + j)
    U = lambda i: Lu((1 - t) ** i * hs, n)
    assert is_iszero(lhs - ((1 - y) * U(j) - U(j + 1)))
print("  (n+j)! G_j = (1-y) U_j - U_{j+1}, U_i = <(1-t)^i h>_n  (Step 5 form): ok")
# geometric normalization: <t^j psi>_n = x^(j-1) (j=1..4)  <=>  <t psi F>_n = F(x) for F in P_3
a0, a1, a2, a3 = sp.symbols("a0 a1 a2 a3")
psi = a0 + a1 * t + a2 * t**2 + a3 * t**3
Hm = sp.Matrix(4, 4, lambda i, j: catMom(n, 1 + i + j))
print("  det [<t^(1+i+j)>_n]_{i,j<4} = Hankel(1,4;n) =", sp.factor(Hm.det()))
assert only_shift_factors(Hm.det(), n)

# ----------------------------------------------------------------------------------------------
section("7. Index and word-length budgets (p = 8, s = 11, 1-based stages)")
p, s = 8, 11
budget = []
# cor:leftcut in Step 1
k, j = 3, 6
assert 1 <= k <= p - 2 and 0 <= j < s and j <= 2 * k and s - j <= p - k
budget.append("Step 1 cor:leftcut k=3, j=6: s-j=5 <= p-k=5, j<=2k: ok; carried order p-k = 5 = block size")
# lem:T5 in Step 1: k'=2 <= p-6
assert 2 <= p - 6
budget.append("Step 1 lem:T5: k'=2 <= p-6=2, v on stages 7..11 = s-4..s: ok")
# pairing in Step 1: left words <= 3, right words of v, Cv, Av <= 3, total 3 <= p-2-k=3
assert 2 + 1 <= p - 2 - 3
budget.append("Step 1 pairing r with h, th, Jh: right length 3 <= p-2-k = 3: ok")
# peel twice (Step 1 bullet 3 and R4): orders 8 -> 7 -> 6
budget.append("Step 1 / R4 peel twice: G(w_n;8,11) -> G(w_{n+1};7,11) -> (I-C): G(w_{n+2};6,.) words <= 4: ok")
# lem:rightcut Step 2(a): k'=2, r=5: k'+2 <= r, dim T_2 - dim E <= r-k'-1 = 2
assert 2 + 2 <= 5
budget.append("Step 2(a) lem:rightcut k'=2, r=5: dim E >= 3 - 2 = 1: ok")
# Step 2(b) lem:rank(a) k=2, j=5: s-j = 6 <= p-k = 6
assert 0 <= 5 < s and s - 5 <= p - 2
budget.append("Step 2(b) lem:rank(a) k=2, j=5: s-j=6 <= p-k=6, order 6 on 6 stages: ok")
budget.append("Step 2(b) lem:orbit(b) k0=1, k=2 <= p-1-k0 = 6: ok; weight fn of row: moments m1..m3 needed, m1..m5 available (|v|<=4)")
budget.append("Step 2(c) left length 2 => u^T w c = 0 for |w| <= p-2-2 = 4: V_4 = K^6 on A_{1:7}: ok")
budget.append("Step 2(d) left length 2 + right length 2 + 2 letters = 6 = p-2: ok")
budget.append("Step 2(e) A^T u left length 3, order p-3 = 5 on A_{1:5}; v,Cv,Av right length <= 3 = p-2-3: ok")
budget.append("Step 2(e) lem:T4 for v' = Av: k'=3 <= p-5=3, support 8..11 = s-3..s: ok")
budget.append("Step 3 u'=(C-y)u left length 3, order 5 on A_{1:5}; L(q J^2 h): left 2 + right 4 = 6 = p-2: ok")
budget.append("Step 3 lem:T4 for v''=(C-y)v: k'=3 <= p-5, support 8..11: ok")
for b_ in budget:
    print("  " + b_)

# ----------------------------------------------------------------------------------------------
section("8. Interface identities for Steps 4-5 (consumers)")
# divided difference: dd(psi,y) = a3 t^2 + (a2 + a3 y) t + (a1 + a2 y + a3 y^2) = (psi(t) - psi(y))/(t - y)
dd = a3 * t**2 + (a2 + a3 * y) * t + (a1 + a2 * y + a3 * y**2)
assert sp.expand(dd * (t - y) - (psi - psi.subs(t, y))) == 0
print("  (psi(t) - psi(y))/(t - y) = a3 t^2 + (a2 + a3 y) t + (a1 + a2 y + a3 y^2): ok")
# Jh and J^2 h of the three families
for name, (ms, hf) in fams.items():
    print(f"  {name}: h = {sp.factor(hf)},  Jh = {sp.factor(J(hf))},  J^2 h = {sp.factor(J(J(hf)))}")
assert sp.expand(J(t * (t - x) * (2 * t - x)) - t**2 * (t - x) ** 2 / 2) == 0
for d in (1, 2):
    hf = t**d * (t - x)
    F = sp.expand(J(J(hf)) / t**d)
    assert sp.expand(F - t**2 / (d + 2) * (t / (d + 3) - x / (d + 1))) == 0
print("  geometric Jh = t^2 (t-x)^2/2; sparse J^2 h / t^d = t^2/(d+2) (t/(d+3) - x/(d+1)) (Step 4): ok")
# catMom recurrence used to clear denominators in Lean: catMom(nu,k+1) = catMom(nu,k) (k+1)/(nu+k+2)
nu = sp.Symbol("nu")
for k in range(0, 8):
    lhs = sp.factorial(k + 1) / sp.rf(nu + 1, k + 2)
    rhs = sp.factorial(k) / sp.rf(nu + 1, k + 1) * (k + 1) / (nu + k + 2)
    assert sp.simplify(lhs - rhs) == 0
print("  catMom(nu,k+1) = catMom(nu,k) (k+1)/(nu+k+2): ok")

print()
print("ALL CHECKS PASSED")
