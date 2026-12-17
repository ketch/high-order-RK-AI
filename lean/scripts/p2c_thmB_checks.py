"""Phase II part c: exact checks for thm:B (proof.tex Section 6, Steps 0-4).

Run: python3 p2c_thmB_checks.py   (sympy; a few seconds).  Output recorded in p2c_thmB_checks.log.

Conventions: 1-based stages as in proof.tex; catMom(N,k) = k!/(N+k+1)! (Lean RK.catMom).
A weight r = (1-t)^n q with q = sum_i q_i t^i (deg <= 3) is normalized as r = q * omega_n,
omega_n = (1-t)^n/n!, so m_k(r) = sum_i q_i catMom(n, i+k).
"""
import itertools
import random
import sympy as sp

n, N = sp.symbols("n N", integer=True, nonnegative=True)
t = sp.symbols("t")
FAIL = []


def ok(name, cond):
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        FAIL.append(name)


def catMom(NN, k):
    return sp.factorial(k) / sp.factorial(NN + k + 1)


def cm(NN, k):
    """catMom as a rational function of a symbolic NN (k a concrete integer)."""
    return sp.factorial(k) / sp.rf(NN + 1, k + 1) / sp.factorial(NN)


# ---------------------------------------------------------------- 1. tool parameters
print("== 1. parameters of every tool instance (p=9, s=12)")
p, s = 9, 12
# cor:leftcut, k=3, j=6
k, j = 3, 6
ok("leftcut: 1<=k<=p-2", 1 <= k <= p - 2)
ok("leftcut: 0<=j<s", 0 <= j < s)
ok("leftcut: j<=2k", j <= 2 * k)
ok("leftcut: s-j<=p-k", s - j <= p - k)
ok("leftcut: orbit range k<=p-1-k0 (k0=1)", k <= p - 1 - 1)
ok("leftcut: block has s-j=6 stages, order p-k=6", (s - j, p - k) == (6, 6))
ok("leftcut: dim D_k <= j-(k+1) = 2 < k = 3", j - (k + 1) < k)
# prop:weights(b): r0 = 6, deg q <= k = 3
ok("weights(b): r0=s-j=6, deg q<=3", s - j == 6 and k == 3)
# leftid: words of length <= p-2-k = 4; we use v (len<=3) and Cv (len<=4); Av (len<=4) unused
ok("leftid budget: |Cw|<=4=p-2-k for |w|<=3", 3 + 1 <= p - 2 - k)
# lem:rightcut, k'=3, r=6 (proof.tex) and r=7 (variant)
kp = 3
for r in (6, 7):
    ok(f"rightcut r={r}: 2<=r<=s", 2 <= r <= s)
    ok(f"rightcut r={r}: k'+2<=r", kp + 2 <= r)
    ok(f"rightcut r={r}: cor:Wdim q=k'+2 in [2,r]", 2 <= kp + 2 <= r)
    bound = r - kp - 1
    print(f"   r={r}: dim T_3 = {kp+1}, codim E <= {bound}, so dim E >= {kp+1-bound}")
ok("rightcut r=6: dim E >= 2", (kp + 1) - (6 - kp - 1) == 2)
ok("rightcut r=7: dim E >= 1", (kp + 1) - (7 - kp - 1) == 1)
# lem:T5: k' <= p-6, v supported on s-4..s = 8..12
ok("T5: k'<=p-6", kp <= p - 6)
ok("T5: support s-4..s = 8..12", (s - 4, s) == (8, 12))
ok("T5: word budget for b: 4+k' <= p-2 (H_4 = b^T A^4 v)", 4 + kp <= p - 2)
ok("T5: word budget for delta: 3+k' <= p-3", 3 + kp <= p - 3)
# Step 0: peeling Sp_n(9,11) -> Sp_{n+1}(8,10); Sp_n(9,12) -> Sp_{n+1}(8,11)
ok("Step0: (9,11) peels to (8,10)", (9 - 1, 11 - 1) == (8, 10))

# ---------------------------------------------------------------- 2. eq:Bsupp (Gram parts of prop:weights(b))
print("== 2. eq:Bsupp: moment patterns of r = q*omega_n, deg q <= 3")
qs = sp.symbols("q0:4")


def mom(kk, NN=n):
    return sum(qs[i] * cm(NN, i + kk) for i in range(4))


def gram_det(idx):
    M = sp.Matrix([[cm(n, i + kk) for i in range(4)] for kk in idx])
    return sp.factor(sp.simplify(M.det()))


for idx, label in [((2, 3, 4, 5), "m2..m5=0 => q=0 (so case (i) has m2!=0)"),
                   ((1, 2, 3, 4), "m1..m4=0 => q=0 (so case (ii) has m1!=0)"),
                   ((2, 3, 4, 5), "m2..m5=0 => q=0 (so case (ii) has m5!=0)")]:
    D = gram_det(idx)
    print("   det", idx, "=", D)
    num, den = sp.fraction(sp.together(D))
    # nonzero for every integer n >= 0: numerator is a nonzero constant times products of (n+l), l>=1
    numf = sp.factor_list(num)
    good = all((sp.Poly(f, n).degree() == 1 and sp.Poly(f, n).all_coeffs()[0] > 0
                and sp.Poly(f, n).all_coeffs()[1] > 0) for f, _ in numf[1]) and numf[0] != 0
    ok("Gram det nonzero for n>=0: " + label, good)

# The one-dimensional solution families and their surviving moments.
sol1 = sp.solve([mom(3), mom(4), mom(5)], qs[:3], dict=True)[0]
m2_1 = sp.factor(sp.simplify(mom(2).subs(sol1)))
print("   case (i) family m3=m4=m5=0: m2 =", m2_1)
ok("case (i) family: m2 = (nonzero for n>=0) * q3", sp.simplify(m2_1 / qs[3]).free_symbols <= {n})
sol2 = sp.solve([mom(2), mom(3), mom(4)], qs[:3], dict=True)[0]
m1_2 = sp.factor(sp.simplify(mom(1).subs(sol2)))
m5_2 = sp.factor(sp.simplify(mom(5).subs(sol2)))
print("   case (ii) family m2=m3=m4=0: m1 =", m1_2, "; m5 =", m5_2)
for NN in range(0, 30):
    for expr, nm in ((m2_1, "m2 case i"), (m1_2, "m1 case ii"), (m5_2, "m5 case ii")):
        if sp.simplify((expr / qs[3]).subs(n, NN)) == 0:
            ok(f"{nm} nonzero at n={NN}", False)
ok("surviving moments nonzero for n=0..29 (q3 != 0)", True)

# ---------------------------------------------------------------- 3. Step 2: the two consecutive-monomial spans
print("== 3. Step 2: solution spaces of the moment conditions on h = sum_{i=1..4} al_i t^i")
m = sp.symbols("m1:6")      # m[0]=m1 ... m[4]=m5
al = sp.symbols("al1:5")    # al[0]=alpha_1 (coefficient of t) ... al[3]=alpha_4 (t^4)
eq_h = sum(al[i] * m[i] for i in range(4))                 # int r h
eq_th = sum(al[i] * m[i + 1] for i in range(4))            # int r t h
eq_Jh = sum(al[i] * m[i + 1] / (i + 2) for i in range(4))  # int r J h ;  J t^i = t^{i+1}/(i+1), i = idx+1


def nullspace(eqs, subs):
    Mx = sp.Matrix([[sp.diff(e, a) for a in al] for e in eqs]).subs(subs)
    return [sp.simplify(v.T) for v in Mx.nullspace()]


case1 = {m[2]: 0, m[3]: 0, m[4]: 0}   # m3=m4=m5=0, m2 != 0 (m1 free)
case2 = {m[1]: 0, m[2]: 0, m[3]: 0}   # m2=m3=m4=0, m1 m5 != 0
for nm, cs, expect in (("case (i)", case1, {2, 3}), ("case (ii)", case2, {1, 2})):
    for eqs, lab in (([eq_h, eq_th, eq_Jh], "3 conditions"), ([eq_h, eq_th], "2 conditions (int r Jh dropped)")):
        ns = nullspace(eqs, cs)
        supp = set()
        for v in ns:
            supp |= {i for i in range(4) if v[i] != 0}
        print(f"   {nm}, {lab}: nullspace", ns)
        ok(f"{nm}, {lab}: nullspace = span of t^i, i in {sorted(e+1 for e in expect)}",
           len(ns) == 2 and supp == expect)
# explicit Lean certificates (case (i)): eq_th = al1*m2 ; eq_h - (m1/m2)*... use al1 = 0 then eq_h = al2*m2
ok("case (i): eq_th reduces to al1*m2", sp.expand(eq_th.subs(case1) - al[0] * m[1]) == 0)
ok("case (i): eq_h reduces to al1*m1 + al2*m2", sp.expand(eq_h.subs(case1) - al[0] * m[0] - al[1] * m[1]) == 0)
ok("case (ii): eq_h reduces to al1*m1", sp.expand(eq_h.subs(case2) - al[0] * m[0]) == 0)
ok("case (ii): eq_th reduces to al4*m5", sp.expand(eq_th.subs(case2) - al[3] * m[4]) == 0)

# ---------------------------------------------------------------- 4. Step 3: H_j formula and "two cannot vanish"
print("== 4. Step 3")
# (a) L_n(J^j t^i) = catMom(n+j, i), checked against literal integration for small n, i, j
def Jop(f):
    return sp.integrate(f, (t, 0, t))


good = True
for nn in range(0, 4):
    om = (1 - t) ** nn / sp.factorial(nn)
    for i in range(0, 6):
        f = t ** i
        for jj in range(0, 5):
            val = sp.integrate(om * f, (t, 0, 1))
            if val != catMom(nn + jj, i):
                good = False
            f = Jop(f)
ok("L_n(J^j t^i) = catMom(n+j,i) for n<=3, i<=5, j<=4 (literal integrals)", good)
# (b) H_j = d!/(n+d+j+1)! (alpha + (d+1) beta/(n+d+j+2))
a_, b_ = sp.symbols("alpha beta")
for d in (2, 3):
    for jj in range(0, 5):
        H = a_ * cm(n + jj, d) + b_ * cm(n + jj, d + 1)
        paper = sp.factorial(d) / sp.factorial(n + d + jj + 1) * (a_ + (d + 1) * b_ / (n + d + jj + 2))
        paper = sp.factorial(d) / (sp.rf(n + 1, d + jj + 1) * sp.factorial(n)) * (a_ + (d + 1) * b_ / (n + d + jj + 2))
        if sp.simplify(H - paper) != 0:
            ok(f"H_j formula d={d} j={jj}", False)
ok("H_j formula of Step 3 (d=2,3; j=0..4)", True)
# (c) catMom(N,d+1) = catMom(N,d)*(d+1)/(N+d+2)
for d in range(0, 6):
    ok(f"catMom(N,{d+1}) = catMom(N,{d})*({d+1})/(N+{d+2})",
       sp.simplify(cm(N, d + 1) - cm(N, d) * (d + 1) / (N + d + 2)) == 0)
# (d) certificate: G_j := alpha (n+d+j+2) + beta (d+1) = H_j (n+d+j+2)/catMom(n+j,d); G_j - G_k = alpha (j-k)
for d in (2, 3):
    for jj in range(0, 5):
        H = a_ * cm(n + jj, d) + b_ * cm(n + jj, d + 1)
        G = a_ * (n + d + jj + 2) + b_ * (d + 1)
        if sp.simplify(H * (n + d + jj + 2) / cm(n + jj, d) - G) != 0:
            ok(f"G_j identity d={d} j={jj}", False)
ok("G_j = H_j (n+d+j+2)/catMom(n+j,d) (d=2,3; j=0..4)", True)
# (e) determinant of the 2x2 systems that Step 4 needs: (j,k) = (1,2) [T5(a)] and (3,4) [T5(b)]
for d in (2, 3):
    for (jj, kk) in ((1, 2), (3, 4), (1, 3), (2, 3)):
        Mx = sp.Matrix([[cm(n + jj, d), cm(n + jj, d + 1)], [cm(n + kk, d), cm(n + kk, d + 1)]])
        D = sp.factor(sp.simplify(Mx.det()))
        num, den = sp.fraction(sp.together(D))
        print(f"   d={d} (j,k)=({jj},{kk}): det =", D)
        ok(f"det d={d} ({jj},{kk}) numerator is a nonzero constant", sp.Poly(num, n).degree() == 0 and num != 0)

# ---------------------------------------------------------------- 5. bridge b^T A^j (wc) = L_n(J^j (w.t))
print("== 5. bridge (eq:pair): lam(A^j w) catMom(n,|w|+j+1) = lam(w) catMom(n+j,|w|+1)")
Lw = sp.symbols("L", integer=True, nonnegative=True)
good = True
for L in range(0, 6):
    for jj in range(0, 6):
        lamratio = sp.Integer(1)
        for e in range(jj):            # A prepended to a word of length L+e: divide by (L+e)+2
            lamratio /= (L + e + 2)
        lhs = lamratio * cm(n, L + jj + 1)
        rhs = cm(n + jj, L + 1)
        if sp.simplify(lhs - rhs) != 0:
            good = False
ok("bridge identity for |w|<=5, j<=5", good)

# ---------------------------------------------------------------- 6. Step 0 index facts
print("== 6. Step 0")
# (A^T b)_11 = b_12 a_{12,11}, (A^T b)_12 = 0 for a generic 12-stage tableau (symbolic)
Asym = sp.Matrix(12, 12, lambda i, jx: sp.Symbol(f"a{i+1}_{jx+1}") if jx < i else 0)
bsym = sp.Matrix(12, 1, lambda i, _: sp.Symbol(f"b{i+1}"))
ATb = Asym.T * bsym
ok("(A^T b)_12 = 0", ATb[11] == 0)
ok("(A^T b)_11 = b12*a12_11", sp.expand(ATb[10] - sp.Symbol("b12") * sp.Symbol("a12_11")) == 0)
# delta_12 = -(1-c12) b12/(n+1)
c = Asym * sp.ones(12, 1)
delta = ATb - (sp.eye(12) - sp.diag(*c)) * bsym / (n + 1)
ok("delta_12 = -(1-c12) b12/(n+1)", sp.simplify(delta[11] + (1 - c[11]) * bsym[11] / (n + 1)) == 0)

# ---------------------------------------------------------------- 7. sanity test of lem:rightcut instances
print("== 7. lem:rightcut instances on concrete tableaux (generic and with an order-5 block)")
words3 = [w for L in range(0, 4) for w in itertools.product("AC", repeat=L)]
ok("|L_3| = 15", len(words3) == 15)


def lam(w):
    val = sp.Integer(1)
    for i, Z in enumerate(reversed(w)):   # w = Z1...Zl acts right to left; Z at position from right
        if Z == "A":
            val /= (i + 2)               # lam_{Aw'} = lam_{w'}/(|w'|+2), |w'| = i
    return val


def wc(A, w):
    cvec = A * sp.ones(A.shape[0], 1)
    v = cvec
    for Z in reversed(w):
        v = A * v if Z == "A" else sp.diag(*cvec) * v
    return v


def dims(A, r):
    S = A.shape[0]
    V = sp.Matrix.hstack(*[wc(A, w) for w in words3])          # S x 15
    Hm = sp.zeros(4, 15)
    for col, w in enumerate(words3):
        Hm[len(w), col] = lam(w)
    Y = V[1:r, :].nullspace()                                    # vanish on stages 2..r
    E = sp.Matrix.hstack(*[Hm * y for y in Y]) if Y else sp.zeros(4, 0)
    dimE = E.rank()
    # Wt_5(A_{1:r}): u in Q^r with u^T wc = lam_w u^T C^{|w|} c, |w| <= 3
    Ar = A[:r, :r]
    cr = Ar * sp.ones(r, 1)
    rows = []
    for w in words3:
        Cw = wc(Ar, ("C",) * len(w))
        rows.append((wc(Ar, w) - lam(w) * Cw).T)
    Wt = sp.Matrix.vstack(*rows).nullspace()
    PW = sp.Matrix.hstack(*[u[1:, :] for u in Wt]).rank() if Wt else 0
    # irreducibility of A_{1:r}: span of P(wc) over |w| <= r-2
    wr = [w for L in range(0, r - 1) for w in itertools.product("AC", repeat=L)]
    irr = sp.Matrix.hstack(*[wc(Ar, w)[1:, :] for w in wr]).rank() == r - 1
    return dimE, PW, irr


random.seed(1)


def randA(S):
    # nonzero entries (a zero a_21 would make c_2 = 0 and the tableau reducible)
    return sp.Matrix(S, S, lambda i, jx: sp.Rational(random.choice([-1, 1]) * random.randint(1, 5), random.randint(1, 3)) if jx < i else 0)


A1 = randA(12)
# a 6-stage order-5 method as stages 1..6 (the member gamma = 1/4, sigma = 1/32 of Lawson's 1966 family as given by
# Ruuth and Spiteri 2004, eq. (2.4); not Butcher's, despite the label printed below) (its b is a nonzero weight in Wt_5 of the block)
B6 = sp.zeros(6, 6)
B6[1, 0] = sp.Rational(1, 4)
B6[2, 0] = sp.Rational(1, 8); B6[2, 1] = sp.Rational(1, 8)
B6[3, 1] = sp.Rational(-1, 2); B6[3, 2] = 1
B6[4, 0] = sp.Rational(3, 16); B6[4, 3] = sp.Rational(9, 16)
B6[5, 0] = sp.Rational(-3, 7); B6[5, 1] = sp.Rational(2, 7); B6[5, 2] = sp.Rational(12, 7)
B6[5, 3] = sp.Rational(-12, 7); B6[5, 4] = sp.Rational(8, 7)
A2 = randA(12)
A2[:6, :6] = B6
for nm, A in (("random", A1), ("Butcher RK5 block", A2)):
    for r in (6, 7):
        dimE, PW, irr = dims(A, r)
        print(f"   {nm}, r={r}: dim E = {dimE}, dim P Wt_5(A_1:r) = {PW}, A_1:r irreducible: {irr}")
        if irr:
            ok(f"{nm} r={r}: 4 - dim E <= dim PWt <= r-4", 4 - dimE <= PW <= r - 4)

print()
print("ALL PASS" if not FAIL else f"{len(FAIL)} FAILURES: {FAIL}")
