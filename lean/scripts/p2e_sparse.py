"""Phase II part (e): exact certificates for thm:A Step 4 (the sparse families), recomputed.

For d = 1 (only m_4 nonzero) and d = 2 (only m_1 nonzero), with mu_d = t^d (1-t)^nu dt:
 1. pi_d of app:computer is orthogonal to P_2 for mu_d; integer form Pd = lcm * pi_d.
 2. psi orthogonal to P_2 for mu_d  =>  lc * psi = psi_3 * Pd  (explicit linear combination).
 3. Pd(nu,0) = lcm != 0 and Pd(nu,1) != 0 at natural nu (y != 0, 1).
 4. Overlap: F(t) = J^2 h / t^d,  F(y) = 0  =>  y = k x  (y != 0).
 5. (R2)/(R3): (t-x)(t-y) orthogonal to 1, 1-t for t^d (1-t)^a  and y = kx  =>  a = -1.
    Explicit certificate: integer combination of the two cleared equations giving c*(a+1)*x^2...
 6. (R1): (t-c8)(t-x)(t-y) orthogonal to P_2 for mu_d  =>  Pd(nu,x) = 0 (explicit combination
    of the three cleared orthogonality equations), and Res_t(Pd(t), Pd(kt)) with cofactors.
Run: python3 p2e_sparse.py > p2e_sparse.log
"""
import sys, os, time, json
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p2e_common import *

T0 = time.time()
a_ = sp.Symbol("a")
s1, s2, s3 = sp.symbols("s1 s2 s3")
OUT = {}


def check(name, cond):
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    if not cond:
        check.failed += 1
check.failed = 0


def clear_eq(expr):
    """expr rational in nu (and polynomial in other symbols): return integer numerator after
    multiplying by the (harmless) denominator; asserts the denominator is harmless."""
    num, den = sp.fraction(sp.together(expr))
    assert harmless(den), den
    return sp.expand(num), sp.factor(den)


for d in (1, 2):
    print(f"\n================ d = {d} ================")
    k = sp.Rational(d + 3, d + 1)
    pid = sum((-1)**i*sp.binomial(3, i)*sp.rf(d+nu+4, i)/sp.rf(d+1, i)*t**i for i in range(4))
    lcm = sp.ilcm(*[sp.rf(d+1, i) for i in range(4)])
    Pd = sp.expand(lcm*pid)
    check(f"Pd integer, d={d}", all(c.is_integer for c in sp.Poly(Pd, t, nu).coeffs()))
    print("Pd =", sp.collect(sp.factor_terms(Pd), t), "  (lcm =", lcm, ")")
    for j in range(3):
        check(f"pi_d orthogonal to t^{j}", sp.simplify(bracket(t**(d+j)*pid)) == 0)
    OUT[f"P{d}"] = str(Pd)

    # 2. psi orthogonal to P2 for mu_d  =>  lc*psi = psi3*Pd
    p0, p1, p2, p3 = sp.symbols("p0:4")
    psi = p0 + p1*t + p2*t**2 + p3*t**3
    eqs = []
    for j in range(3):
        num, den = clear_eq(bracket(t**(d+j)*psi))
        eqs.append(num)
        print(f"  psi-orth eq{j} (cleared by {den}): {sp.factor(num)}")
    lcP = sp.Poly(Pd, t).coeff_monomial(t**3)
    # find lambda_j(nu) with  lcP*psi - p3*Pd = sum lambda_j eq_j  (coefficientwise in t, p_i)
    lam = sp.symbols("l0:3")
    target = sp.expand(lcP*psi - p3*Pd)
    # Match coefficients of t^i (i=0..2) as linear in p0,p1,p2,p3: unknowns lambda in QQ(nu)
    resid = sp.expand(sum(lam[j]*eqs[j] for j in range(3)))
    # target is polynomial in t; resid has no t: need target coefficientwise. Use: target coefficient
    # of t^i is a linear form in p's; we need  sum_i t^i * (lin form) = combination; so look for
    # lambda_{ij}(nu): coeff_t^i(target) = sum_j lambda_ij eq_j.
    LAM = {}
    for i in range(3):
        ti = sp.Poly(target, t).coeff_monomial(t**i)
        L = sp.symbols(f"L{i}_0:3")
        sol = sp.solve(sp.Poly(sp.expand(ti - sum(L[j]*eqs[j] for j in range(3))), p0, p1, p2, p3).coeffs(), L, dict=True)
        assert len(sol) == 1
        LAM[i] = [sp.factor(sol[0][L[j]]) for j in range(3)]
        print(f"  coeff t^{i} of lc*psi - p3*Pd = sum_j", LAM[i], "* eq_j")
    dens = [sp.denom(sp.together(v)) for i in range(3) for v in LAM[i]]
    Dl = sp.lcm_list(dens)
    print("  common denominator of the lambdas:", sp.factor(Dl), " harmless:", harmless(Dl))
    combo = sum(t**i*LAM[i][j]*eqs[j] for i in range(3) for j in range(3))
    check(f"psi certificate d={d}", sp.simplify(combo - target) == 0)

    # 3. Pd(nu,0) and Pd(nu,1)
    P1v = sp.factor(Pd.subs(t, 1))
    print("  Pd(nu,0) =", Pd.subs(t, 0), "  Pd(nu,1) =", P1v)
    N0, vals, cf = nonvanishing_natural(-P1v if sp.Poly(P1v, nu).LC() < 0 else P1v)
    print(f"  Pd(nu,1) nonvanishing: N0={N0}, values {vals}, shifted coefficients {cf}")
    OUT[f"P{d}_at1"] = str(P1v)

    # 4. overlap: F = J^2 h / t^d
    h = t**d*(t - x)
    F = sp.cancel(J(J(h))/t**d)
    check(f"F formula d={d}", sp.expand(F - t**2/(d+2)*(t/(d+3) - x/(d+1))) == 0)
    Fy = sp.factor(F.subs(t, y))
    print("  F(y) =", Fy)
    check(f"F(y)=0, y!=0 => y = k x (k={k})", sp.simplify(F.subs(t, y).subs(y, k*x)) == 0)
    # divided-difference identity: int q F dmu = F(y) int q dmu when psi(y)=0, psi orth P2
    # (q = psi/(t-y)); check for symbolic F in P3, psi = (t-y) q
    q0, q1, q2, F0, F1, F2, F3 = sp.symbols("q0 q1 q2 F0 F1 F2 F3")
    qq = q0 + q1*t + q2*t**2
    FF = F0 + F1*t + F2*t**2 + F3*t**3
    D = sp.cancel((FF - FF.subs(t, y))/(t - y))
    check("q*F - F(y)*q = psi * D with deg D <= 2",
          sp.expand(qq*FF - FF.subs(t, y)*qq - (t - y)*qq*D) == 0 and sp.Poly(D, t).degree() <= 2)

    # 5. (R2)/(R3): (t-x)(t-y) orthogonal to 1, 1-t for t^d (1-t)^a
    g2 = t**d*(t**2 - s1*t + s2)
    E = []
    for j in range(2):
        num, den = clear_eq(bracket(g2*(1-t)**j, nu))
        num = num.subs(nu, a_)
        E.append(num)
    solS = sp.solve(E, [s1, s2], dict=True)[0]
    Sig = sp.factor(solS[s1]); Pi_ = sp.factor(solS[s2])
    check(f"Sigma d={d}", sp.simplify(Sig - 2*(d+2)/(d+a_+4)) == 0)
    check(f"Pi d={d}", sp.simplify(Pi_ - (d+1)*(d+2)/((d+a_+3)*(d+a_+4))) == 0)
    # certificate: with s1 = (1+k) x, s2 = k x^2 substituted into E (the cleared equations with
    # the true roots x, y = kx), find a combination giving a polynomial in a only times x^0.
    Ex = [sp.expand(e.subs({s1: (1+k)*x, s2: k*x**2})) for e in E]
    print("  R2/R3 cleared equations with y = kx:", [sp.factor(e) for e in Ex])
    # E0 = alpha0 + beta0 x + gamma0 x^2 style (linear in s1,s2): eliminate x by resultant
    R23 = sp.factor(sp.resultant(Ex[0], Ex[1], x))
    print("  Res_x of the two equations:", R23)
    U, V, G = None, None, None
    Fq = sp.Poly(Ex[0], x, domain=sp.QQ.frac_field(a_)); Gq = sp.Poly(Ex[1], x, domain=sp.QQ.frac_field(a_))
    s_, t_, hh = sp.gcdex(Fq, Gq)
    den = sp.lcm_list([sp.denom(sp.together(c)) for c in s_.all_coeffs() + t_.all_coeffs()])
    Uc = sp.expand(sp.cancel(s_.as_expr()*den)); Vc = sp.expand(sp.cancel(t_.as_expr()*den))
    rr = sp.factor(sp.expand(Uc*Ex[0] + Vc*Ex[1]))
    print("  Bezout U*E0 + V*E1 =", rr, " with U =", sp.factor(Uc), " V =", sp.factor(Vc))
    check(f"R2/R3 Bezout identity d={d} has no x", not sp.expand(Uc*Ex[0] + Vc*Ex[1]).has(x))
    c_, lm, rest = split_harmless(sp.expand(Uc*Ex[0] + Vc*Ex[1]).subs(a_, nu))
    print("  harmless part (a->nu):", c_, lm, " remaining factors:", rest)
    OUT[f"R23_d{d}"] = dict(E=[str(e) for e in Ex], U=str(Uc), V=str(Vc), r=str(rr))

    # 6. (R1): monic cubic orthogonal: three cleared equations in s1,s2,s3
    g3 = t**d*(t**3 - s1*t**2 + s2*t - s3)
    E3 = []
    for j in range(3):
        num, den = clear_eq(bracket(g3*t**j))
        E3.append(num)
        print(f"  R1 eq{j} cleared by {den}")
    sol3 = sp.solve(E3, [s1, s2, s3], dict=True)[0]
    mon = sp.expand(t**3 - sol3[s1]*t**2 + sol3[s2]*t - sol3[s3])
    check(f"monic orthogonal cubic = pi_d / lc, d={d}", sp.simplify(mon - Pd/lcP) == 0)
    # certificate: Pd(nu, x) * D = sum_j lam_j(nu, x) * E3_j  where s1,s2,s3 = e.s.f. of c8,x,y
    esf = {s1: c8 + x + y, s2: c8*x + c8*y + x*y, s3: c8*x*y}
    # x^3 - s1 x^2 + s2 x - s3 = 0 identically; Pd(x)/lcP = x^3 - S1 x^2 + S2 x - S3, so
    # Pd(x)/lcP = (s1-S1) x^2 - (s2-S2) x + (s3-S3); and s_i - S_i = sum_j Hinv_ij E3_j
    L = sp.symbols("m0:3")
    lamx = []
    for si in (s1, s2, s3):
        sol = sp.solve(sp.Poly(sp.expand(si - sol3[si] - sum(L[j]*E3[j] for j in range(3))), s1, s2, s3).coeffs(), L, dict=True)
        assert len(sol) == 1
        lamx.append([sp.factor(sol[0][L[j]]) for j in range(3)])
    lam_final = [sp.factor(lcP*(x**2*lamx[0][j] - x*lamx[1][j] + lamx[2][j])) for j in range(3)]
    Dd = sp.lcm_list([sp.denom(sp.together(v)) for v in lam_final])
    lam_int = [sp.expand(sp.cancel(v*Dd)) for v in lam_final]
    lhs = sp.expand(Dd*Pd.subs(t, x))
    rhs = sp.expand(sum(lam_int[j]*E3[j].subs(esf) for j in range(3)))
    check(f"R1: D*Pd(nu,x) = sum lam_j E_j (s = esf(c8,x,y)), d={d}", sp.expand(lhs - rhs) == 0)
    print("  D =", sp.factor(Dd), "; harmless:", harmless(Dd))
    for j in range(3):
        print(f"  lam_{j} =", sp.factor(lam_int[j]), size_stats(lam_int[j], [nu, x]))
    OUT[f"R1_d{d}"] = dict(E=[str(e) for e in E3], lam=[str(l) for l in lam_int], D=str(Dd))

    # resultant Res_t(Pd(t), Pd(kt)) and cofactors
    A_ = sp.Poly(Pd, t)
    B_ = sp.Poly(sp.expand(Pd.subs(t, k*t)*(d+1)**3), t)  # integer form of Pd(kt)
    Bexpr = B_.as_expr()
    Res = sp.factor(sp.resultant(A_.as_expr(), Bexpr, t))
    print("  Res_t(Pd(t), (d+1)^3 Pd(kt)) =", Res)
    Fq = sp.Poly(A_.as_expr(), t, domain=sp.QQ.frac_field(nu)); Gq = sp.Poly(Bexpr, t, domain=sp.QQ.frac_field(nu))
    s_, t_, hh = sp.gcdex(Fq, Gq)
    assert hh.as_expr() == 1
    den = sp.lcm_list([sp.denom(sp.together(c)) for c in s_.all_coeffs() + t_.all_coeffs()])
    Uc = sp.expand(sp.cancel(s_.as_expr()*den)); Vc = sp.expand(sp.cancel(t_.as_expr()*den))
    # remove integer content common to U, V, den
    g_int = sp.gcd_list([sp.Poly(Uc, t, nu).content(), sp.Poly(Vc, t, nu).content(), sp.Poly(den, nu).content()])
    rr = sp.expand(Uc*A_.as_expr() + Vc*Bexpr)
    check(f"Bezout identity has no t, d={d}", not rr.has(t))
    print("  Bezout: U*Pd(t) + V*Pd'(kt) =", sp.factor(rr))
    print("    U:", size_stats(Uc, [nu, t]), " V:", size_stats(Vc, [nu, t]))
    c_, lm, rest = split_harmless(rr)
    print("    constant", c_, " (nu+l) powers", lm, " remaining", rest)
    exc = f_pol if d == 1 else e_pol
    check(f"remaining factor is {'f' if d==1 else 'e'}", len(rest) == 1 and sp.expand(rest[0][0] - exc) == 0
          or len(rest) == 1 and sp.expand(rest[0][0] + exc) == 0)
    OUT[f"res_d{d}"] = dict(A=str(A_.as_expr()), B=str(Bexpr), U=str(Uc), V=str(Vc), r=str(rr))

# nonvanishing of f, e, g at natural numbers
for name, pol in (("f", f_pol), ("g*", g_pol), ("e", e_pol), ("P10", P10_pol)):
    N0, vals, cf = nonvanishing_natural(pol)
    print(f"{name}: N0={N0}; values at 0..N0-1 = {vals}; coefficients of {name}(m+N0) = {cf}")
check("f(nu) = g*(nu-1)", sp.expand(f_pol - g_pol.subs(nu, nu-1)) == 0)
json.dump(OUT, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "p2e_sparse_certs.json"), "w"), indent=1)
print("FAILURES:", check.failed, " time %.1fs" % (time.time() - T0))
