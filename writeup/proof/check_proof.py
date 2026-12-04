"""Independent check of writeup/proof/proof.tex (Thm A Steps 1-5, Prop weights, Appendix A).

Written by the manager without using cgpt/check-proof-resultants.py. Exact sympy arithmetic, nu symbolic.
Part 1: small identities (quick). Part 2: the geometric-family eliminations (R1)-(R3) of Appendix A.
Names here vs the paper: E = Phi, T = Theta, Dm = Gamma, Ax/Bx = Q_1/Q_2, p = psi; the paper's n is nu here.
"""
import sys, time
import sympy as sp

t, x, y, nu, c8 = sp.symbols("t x y nu c8")
T0 = time.time()


def M(i, a=nu):
    """int_0^1 t^i (1-t)^a dt."""
    return sp.factorial(i) / sp.rf(a + 1, i + 1)


def bracket(F, a=nu):
    """int_0^1 (1-t)^a F(t) dt for a polynomial F in t (coefficients may involve x, y, nu)."""
    P = sp.Poly(sp.expand(F), t)
    return sp.together(sum(coef * M(k[0], a) for k, coef in P.terms()))


def J(F):
    return sp.integrate(F, (t, 0, t))


def ok(name, cond):
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    if not cond:
        ok.failed += 1
ok.failed = 0

f = 17*nu**3 - 56*nu**2 - 619*nu - 942
g = 17*nu**3 - 5*nu**2 - 680*nu - 1600
e = 1019*nu**3 + 1387*nu**2 - 13031*nu - 25663
P10 = (181897*nu**10 + 3754408*nu**9 + 89596044*nu**8 + 1275659528*nu**7 + 13565439206*nu**6
       + 110529346632*nu**5 + 610179068588*nu**4 + 2120860570232*nu**3 + 4421968363929*nu**2
       + 5053769416720*nu + 2436961000000)

# ---------------- Part 1 ----------------
m = sp.Symbol("m")
# Lemma calc (iv)/(v) spot checks on monomials, with L_n(f) = int (1-t)^n/n! f
n_ = sp.Symbol("n")
def L(F, n=n_):
    return sp.simplify(bracket(F, n) / sp.factorial(n))
for k in range(4):
    for jj in range(3):
        fk = t**k
        Jj = fk
        for _ in range(jj):
            Jj = J(Jj)
        lhs = Jj
        for _ in range(1):
            pass
        tf = t*fk
        Jtf = tf
        for _ in range(jj):
            Jtf = J(Jtf)
        ok(f"calc(v) k={k} j={jj}", sp.simplify(L(Jtf) - (L(Jj) - (n_+jj+1)*L(J(Jj)))) == 0)
# P_nu is orthogonal cubic for t(1-t)^nu
Pnu = (nu+5)*(nu+6)*(nu+7)*t**3 - 12*(nu+5)*(nu+6)*t**2 + 36*(nu+5)*t - 24
ok("P_nu orthogonal to 1,t,t^2 for t(1-t)^nu",
   all(sp.simplify(bracket(t*t**i*Pnu)) == 0 for i in range(3)))
# eq:quad: monic orthogonal quadratic of t(1-t)^(m+3)
pi_q = t**2 - 6/(m+8)*t + 6/((m+7)*(m+8))
ok("eq:quad orthogonal to 1,t for t(1-t)^(m+3)",
   all(sp.simplify(bracket(t*t**i*pi_q, m+3)) == 0 for i in range(2)))
# Step 1 elimination: 3x/2 = 6/(m+8), x^2/2 = 6/((m+7)(m+8))  =>  m = -4
xs = sp.Symbol("xs")
sol = sp.solve([sp.Rational(3, 2)*xs - 6/(m+8), xs**2/2 - 6/((m+7)*(m+8))], [xs, m], dict=True)
ok("Step 1: only m=-4", all(s[m] == -4 for s in sol) and len(sol) > 0)
# Jh for h = t(t-x)(t-x/2)
ok("J of t(t-x)(t-x/2) = t^2(t-x)^2/4", sp.expand(J(t*(t-x)*(t-x/2)) - t**2*(t-x)**2/4) == 0)
# Thm B Step 3 formula for H_j
d_, al, be = sp.symbols("d alpha beta")
for d in (2, 3):
    for jj in range(5):
        hB = t**d*(al + be*t)
        F = hB
        for _ in range(jj):
            F = J(F)
        val = L(F)
        claim = sp.factorial(d)/sp.factorial(n_+d+jj+1)*(al + (d+1)*be/(n_+d+jj+2))
        ok(f"Thm B H_j d={d} j={jj}", sp.simplify(sp.gammasimp(val - claim)) == 0)
# Step 3 monomial G_j formula
for d in (1, 2, 3):
    for jj in range(4):
        F = t**d*(t - y)
        for _ in range(jj):
            F = J(F)
        claim = sp.factorial(d)/sp.factorial(m+jj+d+1)*((d+1)/sp.Integer(1)/(m+d+jj+2) - y)
        ok(f"G_j monomial d={d} j={jj}", sp.simplify(sp.gammasimp(L(F, m) - claim)) == 0)
# Step 4: F = J^2 h / t^d for h = t^d (t-x)
for d in (1, 2):
    hS = t**d*(t - x)
    Fd = sp.cancel(J(J(hS))/t**d)
    ok(f"Step 4 F d={d}", sp.expand(Fd - t**2/(d+2)*(t/(d+3) - x/(d+1))) == 0)
    # S, P of monic orthogonal quadratic for t^d (1-t)^a
    a_ = sp.Symbol("a")
    S_, P_ = sp.symbols("S P")
    eqs = [sp.simplify(bracket(t**d*t**i*(t**2 - S_*t + P_), a_)) for i in range(2)]
    solSP = sp.solve(eqs, [S_, P_], dict=True)[0]
    ok(f"Step 4 S d={d}", sp.simplify(solSP[S_] - 2*(d+2)/(d+a_+4)) == 0)
    ok(f"Step 4 P d={d}", sp.simplify(solSP[P_] - (d+1)*(d+2)/((d+a_+3)*(d+a_+4))) == 0)
    k = sp.Rational(d+3, d+1)
    # the paper's linear relation (d+a+3)(d+3) = (d+2)(d+a+4), equivalent to S^2/P = (1+k)^2/k, and its root a = -1
    Sc = 2*(d+2)/(d+a_+4); Pc = (d+1)*(d+2)/((d+a_+3)*(d+a_+4))
    ok(f"Step 4 S^2/P = (1+k)^2/k <=> (d+a+3)(d+3)=(d+2)(d+a+4), d={d}",
       sp.simplify((Sc**2/Pc - (1+k)**2/k) - 4*(d+2)*((d+a_+3)*(d+3) - (d+2)*(d+a_+4))/((d+1)*(d+3)*(d+a_+4))) == 0)
    ok(f"Step 4 relation gives a=-1, d={d}", sp.solve((d+a_+3)*(d+3) - (d+2)*(d+a_+4), a_) == [-1])
    # pi_d formula and resultants
    pid = sum((-1)**i*sp.binomial(3, i)*sp.rf(d+nu+4, i)/sp.rf(d+1, i)*t**i for i in range(4))
    ok(f"pi_d orthogonal d={d}", all(sp.simplify(bracket(t**d*t**i*pid)) == 0 for i in range(3)))
    res = sp.factor(sp.resultant(sp.Poly(pid, t), sp.Poly(pid.subs(t, k*t), t)).as_expr())
    claim = (-(nu+5)**3*(nu+6)**2*(nu+7)*f/13824 if d == 1
             else -(nu+6)**3*(nu+7)**2*(nu+8)*e/132860250)
    ok(f"resultant pi_d(t), pi_d(kt), d={d}: {res}", sp.simplify(res - claim) == 0)
ok("f(nu) = g(nu-1)", sp.expand(f - g.subs(nu, nu-1)) == 0)
ok("f(8),f(9),g(7),g(8),e(3),e(4)",
   [f.subs(nu, 8), f.subs(nu, 9), g.subs(nu, 7), g.subs(nu, 8), e.subs(nu, 3), e.subs(nu, 4)]
   == [-774, 1344, -774, 1344, -24760, 9621])
ok("P10 positive coefficients", all(cf > 0 for cf in sp.Poly(P10, nu).all_coeffs()))
for name, pol in (("f", f), ("g", g), ("e", e), ("P10", P10)):
    ok(f"{name} has no root in 0..200", all(pol.subs(nu, i) != 0 for i in range(201)))
# (R4) geometric: int (1-t)^(m+4) h = (m+4) int (1-t)^(m+3) Jh  for h = t(t-x)(2t-x)
hG = t*(t-x)*(2*t-x)
ok("R4 integration by parts", sp.simplify(bracket(hG, m+4) - (m+4)*bracket(J(hG), m+3)) == 0)
ok("Jh geometric = t^2(t-x)^2/2", sp.expand(J(hG) - t**2*(t-x)**2/2) == 0)
print("part 1 done, %.1fs" % (time.time()-T0), flush=True)
if len(sys.argv) > 1 and sys.argv[1] == "quick":
    print("FAILURES:", ok.failed)
    sys.exit(0)

# ---------------- Part 2: geometric family, Appendix A ----------------
def harmless(expr):
    """Nonzero constant times a product of (nu + l), l a positive integer."""
    if expr.is_number:
        return expr != 0
    for fac, _ in sp.factor_list(expr)[1]:
        if not (sp.Poly(fac, nu).degree() == 1 and fac.free_symbols == {nu}):
            return False
        l = sp.solve(fac, nu)[0]
        if not (l.is_integer and -l >= 1):
            return False
    return True


def N(expr, var):
    num, den = sp.fraction(sp.factor(sp.together(expr)))
    if not den.has(x) and not den.has(y):
        assert harmless(den), ("denominator", den)
    P = sp.Poly(sp.expand(num), var)
    cont, prim = P.primitive()
    assert harmless(sp.factor(cont)), ("content", var, cont)
    return prim.as_expr(), den


def report(name, R):
    R = sp.factor(R)
    assert R != 0, name + " is identically zero"
    facs = sp.factor_list(R)[1]
    bad = [(fac, mult) for fac, mult in facs if not harmless(fac)]
    print(name, "non-harmless factors:", bad, flush=True)
    return bad

# p from the moment conditions int (1-t)^nu t^(j+1) p = x^j, j = 0..3 (solve directly, not via the Gram inverse)
a = sp.symbols("a0:4")
pp = sum(a[i]*t**i for i in range(4))
eqs = [bracket(t**(jj+1)*pp) - x**jj for jj in range(4)]
solA = sp.solve(eqs, a, dict=True)[0]
p = sp.expand(pp.subs(solA))
# check the evaluation identity eq:evaluation
ok("eq:evaluation <t p F> = F(x)", all(sp.simplify(bracket(t*p*t**i) - x**i) == 0 for i in range(4)))
J2h = J(J(hG))
# q_y = (p(t)-p(y))/(t-y) as an explicit polynomial in t, y
coeffs = [sp.Poly(p, t).coeff_monomial(t**i) for i in range(4)]
qy = sum(coeffs[i]*sum(t**kk*y**(i-1-kk) for kk in range(i)) for i in range(1, 4))
ok("divided difference", sp.expand(qy*(t-y) - (p - p.subs(t, y))) == 0)
E = bracket(qy*J2h)
print("built p, E, %.1fs" % (time.time()-T0), flush=True)

# (R1)
B = [bracket(t**i*hG) for i in range(5)]
Tdet = sp.Matrix(3, 3, lambda i, j: B[i+j]).det()
Ix = [B[i+1] - y*B[i] for i in range(4)]
# sanity: R1 conditions <(t-c8)(t-y)h t^i> = 0 <=> I_{i+1} = c8 I_i
Dm = Ix[0]*Ix[2] - Ix[1]**2
Ax, _ = N(Tdet, x)
Dy, _ = N(Dm, y)
Ey, _ = N(E, y)
print("deg_x A =", sp.Poly(Ax, x).degree(), flush=True)
Ryx = sp.resultant(sp.Poly(Dy, y), sp.Poly(Ey, y)).as_expr()
Bx, _ = N(Ryx, x)
print("deg_x B =", sp.Poly(Bx, x).degree(), " %.1fs" % (time.time()-T0), flush=True)
R1 = sp.resultant(sp.Poly(Ax, x), sp.Poly(Bx, x)).as_expr()
print("R1 resultant computed %.1fs" % (time.time()-T0), flush=True)
bad = report("R1", R1)
ok("R1 exceptional = f^6 g^2 P10",
   {sp.Poly(b[0], nu).monic(): b[1] for b in bad} ==
   {sp.Poly(f, nu).monic(): 6, sp.Poly(g, nu).monic(): 2, sp.Poly(P10, nu).monic(): 1})

# (R2), (R3)
for jj, label, expect in ((1, "R2", {f: 1, g: 1}), (2, "R3", {g: 2})):
    U = [bracket((1-t)**i*hG) for i in range(jj, jj+3)]
    Y = sp.together(1 - U[1]/U[0])
    Tj, _ = N(U[0]*U[2] - U[1]**2, x)
    Rs = []
    for V in (p.subs(t, Y), E.subs(y, Y)):
        Vx, den = N(V, x)
        # the only x-dependent denominator allowed is a power of (numerator of) U_j
        if den.has(x):
            U0num = sp.factor(sp.numer(sp.together(U[0])))
            rest = sp.factor(den)
            for fac, mult in sp.factor_list(rest)[1]:
                assert (not fac.has(x)) or sp.rem(sp.Poly(U0num, x), sp.Poly(fac, x)).is_zero, ("den", fac)
        Rs.append(sp.resultant(sp.Poly(Tj, x), sp.Poly(Vx, x)).as_expr())
    G = sp.gcd(sp.Poly(Rs[0], nu), sp.Poly(Rs[1], nu)).as_expr()
    bad = report(label, G)
    ok(label + " exceptional factors as claimed",
       {sp.Poly(b[0], nu).monic(): b[1] for b in bad} == {sp.Poly(k_, nu).monic(): v for k_, v in expect.items()})
print("FAILURES:", ok.failed, " total %.1fs" % (time.time()-T0))
