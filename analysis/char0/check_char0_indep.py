"""Independent check of the characteristic-0 audit (analysis/char0/CHAR0.md).

Written from scratch by the char-0 checker (2026-12-04); it does not import char0_checks.py.
Exact sympy arithmetic only.  Run:  python3 check_char0_indep.py  (about 10-30 s on a laptop).

Notation.
  nu, m, n, N : the integer weight parameter (kept symbolic).
  L_nu(f) = int_0^1 (1-t)^nu f(t) dt, so L_nu(t^k) = k!/((nu+1)(nu+2)...(nu+k+1)).
  Hk(a, k; nu) = det[L_nu(t^(a+i+j))]_{i,j=0..k-1}, the Gram (Hankel) determinant of the
                 fixed measure t^a (1-t)^nu dt on polynomials of degree < k.
  P_nu(x) = (nu+5)(nu+6)(nu+7) x^3 - 12 (nu+5)(nu+6) x^2 + 36 (nu+5) x - 24   (NOTES Sec. 2b).
  J f = int_0^t f.
A rational function of an integer parameter is called "safe" below when its numerator and
denominator have no root at the relevant integers (checked by listing integer roots).
"""
import sympy as sp

t, x, y, c, nu, sig = sp.symbols('t x y c nu sigma')
n = nu  # same symbol, different names in different sections


def Lmom(k, v=nu):
    return sp.factorial(k) / sp.rf(v + 1, k + 1)


def L(f, v=nu):
    f = sp.Poly(sp.expand(f), t)
    return sp.together(sum(coef * Lmom(mon[0], v) for mon, coef in f.terms()))


def J(f):
    return sp.integrate(sp.expand(f), (t, 0, t))


def Hk(a, k, v=nu):
    return sp.factor(sp.Matrix(k, k, lambda i, j: Lmom(a + i + j, v)).det())


def nonneg_int_zero(expr, var=nu, lo=0, hi=300):
    num = sp.fraction(sp.factor(sp.together(expr)))[0]
    return [k for k in range(lo, hi + 1) if num.subs(var, k) == 0]


def show(label, expr, lo=0):
    e = sp.factor(expr)
    z = nonneg_int_zero(e, lo=lo)
    print(f"  {label}: {e}")
    print(f"      zeros of numerator at integers {lo}..300: {z}")
    return z


P = lambda v, X: (v + 5) * (v + 6) * (v + 7) * X**3 - 12 * (v + 5) * (v + 6) * X**2 + 36 * (v + 5) * X - 24

print("=" * 100)
print("(1) Gram/Hankel determinants of the fixed measures t^a (1-t)^nu dt used in place of positivity")
uses = {
    (1, 2): 'injectivity on (1-t)^nu W_1',
    (1, 3): ('injectivity on (1-t)^nu W_2 (Sec.13 step 2); Sec.10 step 6 uniqueness of monic orth. cubic; '
             'Sec.13 step 1 (nu=m+1); Sec.13 step 3 monomial d=1'),
    (1, 4): 'injectivity on (1-t)^nu W_3 (Sec.11 step 3, Sec.13 step 3); Sec.11 singleton {5}',
    (2, 4): 'Sec.11 singleton {1}',
    (2, 2): 'Sec.10 step 6, h=t^2',
    (3, 2): 'Sec.10 step 6, h=t^3; Sec.13 step 2 a76=0, h=t^2 (Jh=t^3/3)',
    (4, 2): 'Sec.13 step 2 a76=0, h=t^3 (Jh=t^4/4)',
    (3, 3): 'Sec.12.1 / 13 step 2: quadratic weight with m3=m4=m5=0',
    (2, 3): 'Sec.12.1 / 13 step 2: quadratic weight with m2=m3=m4=0; Sec.13 step 3 monomial d=2',
}
for a in range(0, 6):
    for k in (2, 3, 4):
        d = Hk(a, k)
        num, den = sp.fraction(d)
        ok = num.is_number and num > 0 and all(
            (fac.as_base_exp()[0] - nu).is_Integer and (fac.as_base_exp()[0] - nu) >= 1
            for fac in sp.Mul.make_args(den))
        tag = uses.get((a, k), '')
        print(f"  Hk({a},{k};nu) = {d}   [positive constant over prod (nu+j), j>=1: {ok}]  {tag}")
print("  Hk(3,3) also covers Sec.13 step 3 monomial d=3 (measure t^3(1-t)^m).")

print("=" * 100)
print("(2) NOTES Sec. 2b / Sec. 8 at r=5: (5,5) weights (1-t)^nu q, moments m_j = L_nu(t^j q), j=1..4")
# W_1: q = q0 + q1 t
mom = lambda deg: sp.Matrix(4, deg + 1, lambda j, i: Lmom(j + 1 + i))  # rows j=1..4, cols t^i
M1 = mom(1)
print(" W_1 (q linear):")
show("support <= {1,2} (m3=m4=0): det rows 3,4", M1.extract([2, 3], [0, 1]).det())
show("support <= {1,4} (m2=m3=0): det rows 2,3", M1.extract([1, 2], [0, 1]).det())
# geometric: m_j = sigma x^j, j=1..4, (q0,q1,sigma) != 0 -> all 3x3 minors of [M1 | -x^j] vanish
G1 = M1.row_join(sp.Matrix([-x**j for j in range(1, 5)]))
minors = [sp.factor(sp.numer(sp.together(G1.extract(list(r), [0, 1, 2]).det())))
          for r in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]]
gb = sp.groebner(minors, x, nu, order='lex', domain='QQ')
print("  geometric (point mass) case, Groebner basis of the 3x3 minors (lex x > nu):")
for g in gb.exprs:
    print("     ", sp.factor(g))
print("  -> requires nu in {-1,-2}: no solution for integer nu >= 0 (any char-0 field)")

M2 = mom(2)
print(" W_2 (q quadratic):")
for rows, lab in [((2, 3), 'support <= {1,2} (ii)'), ((1, 2), 'support <= {1,4} (iii)')]:
    ns = M2.extract(list(rows), [0, 1, 2]).nullspace()
    assert len(ns) == 1
    v = ns[0] / ns[0][2]
    q = sp.factor(v[0]) + sp.factor(v[1]) * t + t**2
    ms = [sp.factor(L(q * t**j)) for j in range(1, 5)]
    print(f"  {lab}: q = {sp.collect(sp.expand(q), t)}")
    print(f"      moments m1..m4 = {ms}")
for rows in [(0, 2, 3), (1, 2, 3), (0, 1, 2), (0, 1, 3), (0, 2, 3)]:
    show(f"three zero moments rows {tuple(r + 1 for r in rows)} (forces q=0 if nonzero)",
         M2.extract(list(rows), [0, 1, 2]).det())
G2 = M2.row_join(sp.Matrix([-x**j for j in range(1, 5)]))
dg = sp.factor(sp.together(G2.det()))
print(f"  geometric: det[M2 | -x^j] = {dg}")
ratio = sp.factor(sp.together(dg / P(nu, x)))
print(f"      det / P_nu(x) = {ratio}   (so x must be a root of P_nu, x != 0)")
print(f"      disc_x P_nu = {sp.factor(sp.discriminant(P(nu, x), x))}")

print("=" * 100)
print("(3) NOTES Sec. 13 Step 2, case a_76 = 0 (row 14 of CHAR0): x root of P_{m+1}")
m = sp.Symbol('m')
h = t * (t - x) * (t - x / 2)
Jh = sp.factor(J(h))
print(f"  h = {h},  Jh = {Jh}")
Hp2 = L(J(J(J(h))), m)  # H'_2 = L(J^2 Jh)
Hp3 = L(J(J(J(J(h)))), m)
I = [L(t**j * J(h), m) for j in range(3)]
D = sp.together(I[0] * I[2] - I[1]**2)
Pm1 = sp.Poly(P(m + 1, x), x)
for lab, e in [("H'_2 = L_m(J^3 h)", Hp2), ("H'_3 = L_m(J^4 h)", Hp3), ("D = I0 I2 - I1^2, I_j = L_m(t^j Jh)", D)]:
    num, den = sp.fraction(sp.factor(sp.together(e)))
    num = sp.Poly(sp.expand(num), x)
    R = sp.factor(sp.resultant(Pm1, num))
    print(f"  {lab}:")
    print(f"      denominator = {sp.factor(den)}")
    show("      Res_x(P_{m+1}, numerator), written with nu = m", R.subs(m, nu))
    lcn = sp.factor(num.LC())
    print(f"      leading coeff of numerator in x: {lcn}")
print("  Leading coefficient of P_{m+1}: (m+6)(m+7)(m+8) != 0, so the generic resultant specializes")
print("  correctly at every integer m >= 0.")
# monomial cases
for hm in (t**2, t**3):
    Jm = J(hm)
    Im = [L(t**j * Jm, m) for j in range(3)]
    Dm = sp.factor(Im[0] * Im[2] - Im[1]**2)
    print(f"  h = {hm}: L_m(J^3h) = {sp.factor(L(J(J(Jm)), m))}, L_m(J^4h) = {sp.factor(L(J(J(J(Jm))), m))}, D = {Dm}")
# numeric sanity: real roots for m = 0..30
allreal = all(all(r.is_real for r in sp.Poly(P(k + 1, x), x).all_roots()) for k in range(0, 31))
print(f"  all roots of P_(m+1) real for m = 0..30: {allreal}")

print("=" * 100)
print("(4) NOTES Sec. 10 (A' tail; also the tail lemma reused in Sec. 13)")
hc = t * (t - x) * (t - x / 2)
# orthogonal cubic for t(1-t)^n: check monic P_n is orthogonal to 1, t, t^2
Pm = sp.expand(P(n, t) / ((n + 5) * (n + 6) * (n + 7)))
print("  <P_n, t^i>_{t(1-t)^n}, i=0,1,2:", [sp.simplify(L(t * Pm * t**i)) for i in range(3)])
for j in (2, 3):
    Hj = L(J(J(hc)) if j == 2 else J(J(J(hc))))
    num = sp.Poly(sp.expand(sp.fraction(sp.factor(Hj))[0]), x)
    show(f"Res_x(P_n, num H_{j}), H_j = L_n(J^j h)", sp.resultant(sp.Poly(P(n, x), x), num))
show("Res_x(P_n(x), 8 P_n(x/2))", sp.resultant(sp.Poly(P(n, x), x), sp.Poly(sp.expand(8 * P(n, x / 2)), x)))
print("  P_n(0) =", P(n, 0))

print("=" * 100)
print("(5) NOTES Sec. 11 (B) step 4 and Sec. 13 step 1")
u, z, d = sp.symbols('u z d')
for dd in (2, 3):
    hh = t**dd * (u + z * t)
    Hlist = []
    f = hh
    for j in range(5):
        Hlist.append(sp.factor(L(f)))
        f = J(f)
    # any two vanish -> (u,z)=0 ?
    bad = []
    for i1 in range(5):
        for i2 in range(i1 + 1, 5):
            Mx = sp.Matrix([[sp.diff(Hlist[i], u), sp.diff(Hlist[i], z)] for i in (i1, i2)])
            dt = sp.factor(Mx.det())
            if nonneg_int_zero(dt):
                bad.append((i1, i2, dt))
    print(f"  d={dd}: every pair (H_i,H_j), 0<=i<j<=4, has a nonsingular 2x2 system in (u,z) for all integer n>=0: {not bad}")
Mq = m + 3
qd = t**2 - 6 * t / (Mq + 5) + 6 / ((Mq + 4) * (Mq + 5))
print("  Sec.13 step1: (2) orthogonal to 1,t for t(1-t)^(m+3):",
      [sp.simplify(L(t * qd * t**i, Mq)) for i in range(2)])
sol = sp.solve([sp.Eq(3 * x / 2, 6 / (Mq + 5)), sp.Eq(x**2 / 2, 6 / ((Mq + 4) * (Mq + 5)))], [x, m], dict=True)
print("  (2) has roots x and x/2 only if (x, m) =", sol, " i.e. m+3 = -1: impossible for m >= 0")

print("=" * 100)
print("(6) Butcher 1985, case 0 (pp. 528-530)")
Ps, Qs, Rs, Ss, c4, c5, c6, c7 = sp.symbols('P Q R S c4 c5 c6 c7')
fi = lambda k: 1 / sp.rf(n + 1, k)  # = n!/(n+k)!; the common factor 1/n! is dropped throughout
uu = [Ps * fi(8 - k) + Qs * fi(7 - k) for k in range(5)]  # u_k = P/(8+n-k)! + Q/(7+n-k)!
# recurrence and "two u's vanish => P=Q=0"
print("  u2 - [2(n+7)u1 - (n+7)(n+8)u0] =", sp.simplify(uu[2] - (2 * (n + 7) * uu[1] - (n + 7) * (n + 8) * uu[0])))
pairdets = [sp.factor(sp.Matrix([[sp.diff(uu[i], Ps), sp.diff(uu[i], Qs)], [sp.diff(uu[j], Ps), sp.diff(uu[j], Qs)]]).det())
            for i in range(4) for j in range(i + 1, 5)]
print("  2x2 dets for pairs (u_i,u_j): integer zeros n>=0:", [nonneg_int_zero(e) for e in pairdets])
U0, U1, U2, U3 = sp.symbols('u0 u1 u2 u3')
Uv = [U0, U1, U2, U3]
Y1 = Uv[0] * Rs + Uv[1] * Ss
Y2 = (12 * Uv[0] * Rs + 6 * Uv[1] * Ss) - (c4 + c6) * (3 * Uv[1] * Rs + 2 * Uv[2] * Ss) + c4 * c6 * (Uv[2] * Rs + Uv[3] * Ss)
Y3 = (3 * Uv[0] * Rs + 2 * Uv[1] * Ss) - c4 * (Uv[1] * Rs + Uv[2] * Ss)
Y4 = (4 * Uv[0] * Rs + 3 * Uv[1] * Ss) - c6 * (Uv[1] * Rs + Uv[2] * Ss)
E = sp.expand(Y1 * Y2 - Y3 * Y4)
M = sp.Matrix(2, 2, lambda i, j: E.coeff(c4, i).coeff(c6, j))
assert sp.expand(E - (sp.Matrix([[1, c4]]) * M * sp.Matrix([1, c6]))[0]) == 0
# Butcher's printed M (p. 528; entry 11 is garbled in the OCR, read as u0 u1 R S)
Mprint = sp.Matrix([[U0 * U1 * Rs * Ss, (U0 * U2 - U1**2) * Rs * Ss],
                    [U0 * U1 * Rs**2 + 2 * U0 * U2 * Rs * Ss + U1 * U2 * Ss**2,
                     (U0 * U2 - U1**2) * Rs**2 + (U0 * U3 - U1 * U2) * Rs * Ss + (U1 * U3 - U2**2) * Ss**2]])
print("  M from Y1Y2 - Y3Y4 = [1 c4] M [1 c6]^T, with u0..u3 free symbols:")
print("    M - (Butcher's printed M) =", sp.simplify(M - Mprint))
detM = sp.factor(M.det())
print("    det M =", detM)
E35 = uu[0] * uu[1] * uu[3] - 2 * uu[0] * uu[2]**2 + uu[1]**2 * uu[2]
print("    with u_k = P/(8+n-k)! + Q/(7+n-k)! (n! dropped): u0u1u3 - 2u0u2^2 + u1^2u2 =", sp.factor(sp.together(E35)))
print("    (Butcher (3.5): 2PQ^2/((6+n)!(7+n)!(8+n)!); after dropping n!^3 the denominator is rf(n+1,6) rf(n+1,7) rf(n+1,8))")
print("    check:", sp.simplify(E35 - 2 * Ps * Qs**2 * fi(6) * fi(7) * fi(8)) == 0)
# (3.12): kernel of the 3x4 matrix contains (1,-e1,e2,-e3) of p
rows = [[24 * fi(8 - k), 6 * fi(7 - k), 2 * fi(6 - k), 1 * fi(5 - k)] for k in range(3)]
A312 = sp.Matrix(rows)
pB = (8 + n) * (7 + n) * (6 + n) * x**3 - 12 * (7 + n) * (6 + n) * x**2 + 36 * (6 + n) * x - 24
lc = (8 + n) * (7 + n) * (6 + n)
vec = sp.Matrix([1, -(12 * (7 + n) * (6 + n) / lc), 36 * (6 + n) / lc, -(24 / lc)])  # (1,-e1,e2,-e3)
print("  (3.12) matrix * (1,-e1,e2,-e3)_p =", [sp.simplify(e) for e in A312 * vec])
print("  (3.12) 3x3 minors:", [sp.factor(A312.extract([0, 1, 2], cols).det()) for cols in ([0, 1, 2], [1, 2, 3])])
print("  p = P_{n+1}:", sp.expand(pB - P(n + 1, x)) == 0)
# quintic
Kx = 10 * fi(7) - 6 * x * fi(6) + x**2 * fi(5)
A4 = 36 * fi(8) - 16 * x * fi(7) + 2 * x**2 * fi(6)
A7 = 60 * fi(8) - 30 * x * fi(7) + 4 * x**2 * fi(6)
prod = sp.together(lc * x * A4 * A7 - 24 * Kx**2)
quint_printed = (2 * (8 + n)**2 * (7 + n)**3 * (6 + n) * x**5 - (284 + 37 * n) * (8 + n) * (7 + n)**2 * (6 + n) * x**4
                 + 6 * (321 + 43 * n) * (8 + n) * (7 + n) * (6 + n) * x**3 - 18 * (294 + 47 * n) * (8 + n) * (7 + n) * x**2
                 + 180 * (50 + 7 * n) * (7 + n) * x - 600 * (8 + n))
print("  product form / printed quintic =", sp.factor(sp.together(prod / quint_printed)))
Rq = sp.factor(sp.resultant(sp.Poly(pB, x), sp.Poly(quint_printed, x)))
print("  Res_x(p, printed quintic) =", Rq)
g = 17 * n**3 - 5 * n**2 - 680 * n - 1600
print("  g(7), g(8) =", g.subs(n, 7), g.subs(n, 8), "; real roots of g:", [sp.N(r, 6) for r in sp.Poly(g, n).real_roots()])
print("  integer zeros n>=0 of Res:", nonneg_int_zero(Rq))
# My extra check: the step "Q/P = -(1-x)/(2+n)" from (3.11) needs (coef of P, coef of Q) != (0,0) at roots of p.
e1 = 12 / (8 + n); e3 = 24 / lc
s_ = e1 - x; p_ = e3 / x  # c4+c6, c4c6 when {c4,c6,x} are the roots of p
alpha = 20 * fi(8) - 4 * s_ * fi(7) + p_ * fi(6)
beta = 20 * fi(7) - 4 * s_ * fi(6) + p_ * fi(5)
print("  (3.11) alpha*(n+2) - beta*(1-x) reduced mod p:",
      sp.factor(sp.rem(sp.numer(sp.together(alpha * (n + 2) - beta * (1 - x))), pB, x)))
nb = sp.Poly(sp.numer(sp.together(beta)), x)
show("Res_x(p, numerator of coefficient of Q in (3.11))", sp.resultant(sp.Poly(pB, x), nb))

print("=" * 100)
print("(7) Butcher 1985, other cases: fixed matrices and pairs (pp. 530-540)")
Nn = sp.Symbol('N')
M8 = sp.Matrix([[20, 4 * (Nn + 8), (Nn + 7) * (Nn + 8)], [12, 3 * (Nn + 7), (Nn + 6) * (Nn + 7)], [6, 2 * (Nn + 6), (Nn + 5) * (Nn + 6)]])
print("  case 8 det =", sp.factor(M8.det()), " integer zeros N>=-1:", nonneg_int_zero(M8.det(), Nn, lo=-1))
M14a = sp.Matrix([[12, 3 * (n + 8), (n + 7) * (n + 8)], [12, 3 * (n + 7), (n + 6) * (n + 7)], [12, 3 * (n + 6), (n + 5) * (n + 6)]])
M14b = sp.Matrix([[6, 2 * (n + 7), (n + 6) * (n + 7)], [6, 2 * (n + 6), (n + 5) * (n + 6)], [6, 2 * (n + 5), (n + 4) * (n + 5)]])
print("  case 14 dets =", sp.factor(M14a.det()), ",", sp.factor(M14b.det()))
q1 = 4 * U1**2 - (64 + 8 * n) * U0 * U1 + 5 * U0**2 * (7 + n) * (8 + n)
q2 = 4 * U1**2 - (70 + 10 * n) * U0 * U1 + 5 * U0**2 * (7 + n) * (8 + n)
q3 = 3 * U1**2 - (48 + 6 * n) * U0 * U1 + 4 * U0**2 * (7 + n) * (8 + n)
q4 = 3 * U1**2 - (56 + 8 * n) * U0 * U1 + 4 * U0**2 * (7 + n) * (8 + n)
print("  case 2 difference:", sp.factor(q1 - q2), "; case 4 difference:", sp.factor(q3 - q4))
Pst, Qst = sp.symbols('Pst Qst')
e52 = 4 * Pst + 4 * Qst * (Nn + 8) - c4 * (Nn + 8) * (Pst + Qst * (Nn + 7))
e53 = 3 * Pst + 3 * Qst * (Nn + 7) - c4 * (Nn + 7) * (Pst + Qst * (Nn + 6))
e54 = 2 * Pst + 2 * Qst * (Nn + 6) - c4 * (Nn + 6) * (Pst + Qst * (Nn + 5))
cmb1 = sp.expand((Nn + 7) * (Nn + 6) * e52 + (Nn + 8) * (Nn + 7) * e54 - 2 * (Nn + 8) * (Nn + 6) * e53)
cmb2 = sp.expand((Nn + 6) * e52 - (Nn + 8) * e53)
print("  case 10 (5.2-5.4): combination 1 =", sp.factor(cmb1), "; combination 2 =", sp.factor(cmb2.subs(Pst, 0)))
Pt, Qt = sp.symbols('Pt Qt')
print("  case 11 pair (N=n) det:", sp.factor(sp.Matrix([[1, 2 * (n + 7)], [n + 4, 2 * (n + 3) * (n + 7)]]).det()))
print("  case 11 pair (N=n-1): from 1=(n+7)(n+8)Q: (n+5)-(n+3) =", sp.simplify((n + 5) - (n + 3)))
print("  case 15 pair (K=n) det:", sp.factor(sp.Matrix([[1, 2 * (n + 7)], [4, 6 * (n + 7)]]).det()),
      "; (K=n-1): 5 - 3*1 =", 5 - 3)
# case 10 H-equations: [3R, 2S - c4 R, -c4 S] . (row) = 0 for 3 rows inconsistent with nonzero vector
Hrows = sp.Matrix([[fi(8 + 0 - k) , fi(7 - k), fi(6 - k)] for k in range(0, 4)])  # H_k = 3R/(n+8-k)! + (2S - c4R)/(n+7-k)! - c4S/(n+6-k)!
for trip in [(0, 1, 2), (1, 2, 3)]:
    print(f"  case 10: det of H rows {trip} =", sp.factor(Hrows.extract(list(trip), [0, 1, 2]).det()))

print("=" * 100)
print("(8) Butcher 1965 Lemmas 9, 10, 12, 13: fixed matrices")
mk = lambda k: sp.factorial(k) * fi(k + 1)  # sum b_i c_i^k = k!/(n+k+1)!  (n! dropped)
W9 = sp.Matrix([[mk(1), mk(2)], [mk(2), mk(3)]])
print("  Lemma 9 leading 2x2 of U^T V:", sp.factor(W9.det()), " zeros n>=0:", nonneg_int_zero(W9.det()))
W10 = sp.Matrix([[mk(1) - mk(2), mk(2) - mk(3)], [mk(2) - mk(3), mk(3) - mk(4)]])
print("  Lemma 10 leading 2x2 (weights b(1-c)):", sp.factor(W10.det()), " zeros:", nonneg_int_zero(W10.det()))
W12 = sp.Matrix(3, 3, lambda i, j: mk(i + j + 1))
print("  Lemma 12 W (c,c^2,c^3 vs b,bc,bc^2):", sp.factor(W12.det()), " zeros:", nonneg_int_zero(W12.det()))
W13 = sp.Matrix(3, 3, lambda i, j: mk(i + j + 1) - mk(i + j + 2))
print("  Lemma 13 W (weights b(1-c)):", sp.factor(W13.det()), " zeros:", nonneg_int_zero(W13.det()))
print("done")
