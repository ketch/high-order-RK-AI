"""Stub S-e (Phase II part e): exact checks of the statements written in RKBound/P2/ThmA/*.lean.

Everything is re-derived from the definitions in `RKBound/P2/ThmA/System.lean`:
  LmomA N f = sum_k f_k * catMom N k,  catMom N k = k!/(N+k+1)!,
  hFam, hJ2Fam, psiA, qdivA, MomNorm, RowCond (rows R1, R2, R3 after interface fix 19 / E5).
The data arrays emitted into GeoInput.lean (p2stub_e_emit.py) are compared with these derivations,
and the small certificates (R2, R3, sparse) from the part-e JSON files are re-verified against them.
Run: python3 p2stub_e_check.py > p2stub_e_check.log   (laptop, about 1 min)
"""
import sys, os, json, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
n, t, x, y, c8, a = sp.symbols("n t x y c8 a")
A = sp.symbols("a0:4")
T0 = time.time()
fails = 0


def check(name, cond):
    global fails
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    fails += (not cond)


def catMom(N, k):
    # k!/(N+k+1)! divided by 1/N! :  catMom N k * N! = k!/((N+1)...(N+k+1))
    return sp.factorial(k) / sp.prod([N + l for l in range(1, k + 2)])


def L(N, F):
    """N! * LmomA N F (the factor N! is common to all equations at one N)."""
    P = sp.Poly(sp.expand(F), t)
    return sp.together(sum(c * catMom(N, k[0]) for k, c in P.terms()))


def num(e):
    return sp.expand(sp.fraction(sp.together(e))[0])


def harmless(e, var=n):
    e = sp.factor(e)
    if e.is_number:
        return e != 0
    c, fl = sp.factor_list(e)
    for fc, _ in fl:
        if fc.free_symbols != {var}:
            return False
        P = sp.Poly(fc, var)
        if P.degree() != 1:
            return False
        a1, b1 = P.all_coeffs()
        l = sp.Rational(b1, a1)
        if not (l.is_integer and l >= 1):
            return False
    return True


psi = sum(A[i] * t**i for i in range(4))
qdiv = A[3] * t**2 + (A[2] + A[3] * y) * t + (A[1] + A[2] * y + A[3] * y**2)
check("qdivA is the divided difference", sp.expand(qdiv * (t - y) - (psi - psi.subs(t, y))) == 0)
hFam = {"geo": t * (t - x) * (2 * t - x), "m4": t * (t - x), "m1": t**2 * (t - x)}
hJ2 = {"geo": t**5 / 10 - x / 4 * t**4 + x**2 / 6 * t**3,
       "m4": t**4 / 12 - x / 6 * t**3, "m1": t**5 / 20 - x / 12 * t**4}
for k in hFam:
    J1 = sp.integrate(hFam[k], (t, 0, t)); J2 = sp.integrate(J1, (t, 0, t))
    check(f"hJ2Fam {k} = J(J(hFam))", sp.expand(J2 - hJ2[k]) == 0)

# ---------------- sparse families ----------------
cub = {1: 24 - 36*(n+5)*t + 12*(n+5)*(n+6)*t**2 - (n+5)*(n+6)*(n+7)*t**3,
       2: 60 - 60*(n+6)*t + 15*(n+6)*(n+7)*t**2 - (n+6)*(n+7)*(n+8)*t**3}
lc = {1: -(n+5)*(n+6)*(n+7), 2: -(n+6)*(n+7)*(n+8)}
fam = {1: "m4", 2: "m1"}
kd = {1: sp.Integer(2), 2: sp.Rational(5, 3)}
f_pol = 17*n**3 - 56*n**2 - 619*n - 942
e_pol = 1019*n**3 + 1387*n**2 - 13031*n - 25663
g_pol = 17*n**3 - 5*n**2 - 680*n - 1600
P10_pol = (181897*n**10 + 3754408*n**9 + 89596044*n**8 + 1275659528*n**7 + 13565439206*n**6
           + 110529346632*n**5 + 610179068588*n**4 + 2120860570232*n**3 + 4421968363929*n**2
           + 5053769416720*n + 2436961000000)
for d in (1, 2):
    # MomNorm: Lmom n (X^j psi) for j = 1..4; m4: (0,0,0,1); m1: (1,0,0,0). Orthogonality j = d..d+2.
    orth = [L(n, t**(d + j) * psi) for j in range(3)]
    sol = sp.solve(orth, A[:3], dict=True)[0]
    psis = sp.expand(psi.subs(sol))
    check(f"d={d}: psi_line: lc*psi = a3*cub (all t)", sp.simplify(lc[d] * psis - A[3] * cub[d]) == 0)
    check(f"d={d}: cub(0) = {24 if d == 1 else 60}", cub[d].subs(t, 0) == (24 if d == 1 else 60))
    # normalizing moment (j = 4 for m4, j = 1 for m1) is nonzero multiple of a3 -> a3 != 0
    jn = 4 if d == 1 else 1
    mn = sp.factor(L(n, t**jn * psis))
    print(f"  d={d}: n!*Lmom n (X^{jn} psi) = {mn}")
    check(f"d={d}: normalizing moment = a3 * harmless^(+-1)", harmless(sp.numer(sp.together(mn / A[3]))) and harmless(sp.denom(sp.together(mn / A[3]))))
    # overlap = F(y) * Q0 with F = J2h/t^d
    F = sp.cancel(hJ2[fam[d]] / t**d)
    Fy = sp.factor(F.subs(t, y))
    print(f"  d={d}: F(y) = {Fy}")
    ov = L(n, qdiv.subs(sol) * hJ2[fam[d]])
    Q0 = L(n, t**d * qdiv.subs(sol))
    psiy = psis.subs(t, y)
    # ov - F(y) Q0 must vanish modulo psi(y) = 0: it is a multiple of psi(y)
    rem = sp.simplify(sp.together(ov - Fy * Q0))
    quo = sp.simplify(rem / psiy) if psiy != 0 else None
    check(f"d={d}: overlap - F(y) Q0 is a polynomial multiple of psi(y)",
          quo is not None and sp.together(quo).free_symbols <= {n, x, y, A[3]} and sp.denom(sp.together(quo)).free_symbols <= {n})
    check(f"d={d}: F(y) = 0 and y != 0 give y = k_d x", sp.solve(sp.cancel(Fy / y**2), y) == [kd[d] * x])
    # Q0 = 0 & psi(y) = 0 -> a3 = 0 : Hankel 3x3 with weight t^d (1-t)^n
    H = sp.Matrix(3, 3, lambda i, j: catMom(n, d + i + j))
    check(f"d={d}: Hankel(d,3;n) det harmless", harmless(sp.numer(sp.factor(H.det()))) and harmless(sp.denom(sp.factor(H.det()))))
    # S9: (t-c)(t-s) h_r orthogonal for i<3 (weight (1-t)^n, t^i) -> cub(r) = 0
    s1, s2, s3 = sp.symbols("s1 s2 s3")
    r, s, c = sp.symbols("r s c")
    hr = hFam[fam[d]].subs(x, r)
    eqs = [num(L(n, t**i * (t - c) * (t - s) * hr)) for i in range(3)]
    # the cubic (t-c)(t-s)(t-r) is monic orthogonal => equals cub/lc ; check: cub(r) in ideal
    # via elementary symmetric functions: solve linear system for (e1,e2,e3)
    E1, E2, E3 = sp.symbols("E1 E2 E3")
    cubic = t**3 - E1*t**2 + E2*t - E3
    lin = [num(L(n, t**(d + i) * cubic)) for i in range(3)]
    solE = sp.solve(lin, [E1, E2, E3], dict=True)
    check(f"d={d}: monic orthogonal cubic unique and = cub/lc",
          len(solE) == 1 and sp.simplify(cubic.subs(solE[0]) - cub[d] / lc[d]) == 0)
    # and our three equations are the same conditions for the cubic (t-c)(t-s)(t-r)
    check(f"d={d}: orth_root hypothesis = orthogonality of (t-c)(t-s)(t-r) * t^d",
          all(sp.simplify(sp.together(L(n, t**i * (t - c) * (t - s) * hr) - L(n, t**(d + i) * (t - c) * (t - s) * (t - r)))) == 0 for i in range(3)))
    # S10: Res_t(cub(t), cub(k t)) harmless * f (d=1) or e (d=2)
    R = sp.factor(sp.resultant(sp.Poly(cub[d], t), sp.Poly(sp.expand(cub[d].subs(t, kd[d] * t)), t)))
    print(f"  d={d}: Res_t(cub(t), cub(k t)) = {R}")
    target = f_pol if d == 1 else e_pol
    check(f"d={d}: Res = harmless * {'f' if d == 1 else 'e'}", harmless(sp.cancel(R / target)) or harmless(sp.numer(sp.together(sp.cancel(R / target)))))
    # S8: R2/R3 rows with y = k x at N = a, a+1 (a = n+1 or n+2; any natural a)
    g = (t - kd[d] * x) * hFam[fam[d]]
    E0, E1_ = num(L(a, g)), num(L(a + 1, g))
    Rx = sp.factor(sp.resultant(sp.Poly(E0, x), sp.Poly(E1_, x)))
    print(f"  d={d}: Res_x(<g>_a, <g>_(a+1)) = {Rx}")
    check(f"d={d}: R23 resultant harmless in a (nonzero for every natural a)", harmless(Rx, a))
    # JSON Bezout for R23
    C = json.load(open(os.path.join(HERE, "p2e_sparse_certs.json")))
    cc = C[f"R23_d{d}"]
    loc = {"a": a, "x": x}
    EJ = [sp.sympify(e, locals=loc) for e in cc["E"]]
    U_, V_, r_ = (sp.sympify(cc[k], locals=loc) for k in ("U", "V", "r"))
    check(f"d={d}: JSON R23 Bezout U*E0+V*E1 = r", sp.expand(U_*EJ[0] + V_*EJ[1] - r_) == 0)
    check(f"d={d}: JSON E' proportional to <g>_a, <g>_(a+1) (harmless factor)",
          all(harmless(sp.numer(sp.factor(sp.cancel(EJ[k] / [E0, E1_][k]))), a) and harmless(sp.denom(sp.factor(sp.cancel(EJ[k] / [E0, E1_][k]))), a) for k in range(2)))
print(f"[{time.time()-T0:.1f}s] sparse done", flush=True)

# nonvanishing at naturals of f, g*, e, P10 (exact shift identities)
m = sp.Symbol("m")
for nm, pol, N0 in (("f", f_pol, 9), ("g*", g_pol, 8), ("e", e_pol, 4)):
    vals = [pol.subs(n, k) for k in range(N0)]
    sh = sp.Poly(sp.expand(pol.subs(n, N0 + m)), m).all_coeffs()
    check(f"{nm}: values at 0..{N0-1} nonzero and shifted coefficients positive {sh}", all(v != 0 for v in vals) and all(cf > 0 for cf in sh))
check("P10: all coefficients positive", all(cf > 0 for cf in sp.Poly(P10_pol, n).all_coeffs()))

# ---------------- geometric family ----------------
G = json.load(open(os.path.join(HERE, "p2e_geom_data.json")))
nu = sp.Symbol("nu")
S = lambda s_: sp.sympify(s_, locals={"nu": nu, "x": x, "y": y, "t": t}).subs(nu, n)
psiN = sp.expand(S(G["psiN"]))
psiNi = [sp.Poly(psiN, t).coeff_monomial(t**i) for i in range(4)]
# MomNorm geo: Lmom n (X^j psi) = x^(j-1); with psi = (n!/144) psiN: n!*Lmom = n! x^(j-1)
check("geo_psi: Lmom n (X^j * psiN/144) = x^(j-1)/n!  (i.e. n!-scaled moments of psiN/144 = x^(j-1))",
      all(sp.simplify(L(n, t**j * psiN / 144) - x**(j - 1)) == 0 for j in range(1, 5)))
Hg = sp.Matrix(4, 4, lambda i, j: catMom(n, 1 + i + j))
check("geo_psi: Hankel(1,4;n) harmless (uniqueness)", harmless(sp.numer(sp.factor(Hg.det()))) and harmless(sp.denom(sp.factor(Hg.det()))))
# Py: overlap with a_i = kappa psiN_i
qN = qdiv.subs({A[i]: psiNi[i] for i in range(4)})
ovN = sp.factor(L(n, qN * hJ2["geo"]))
Py = sp.expand(S(G["Py"]))
ratio = sp.factor(sp.cancel(ovN / Py))
print("  overlap(psiN) / Py =", ratio)
check("Py_zero: overlap(psiN) = harmless^(-1) * Py", harmless(sp.numer(ratio)) and harmless(sp.denom(ratio)))
# R1: Q1 and Gy
B = [L(n, t**i * hFam["geo"]) for i in range(5)]
Iq = [L(n, t**i * (t - y) * hFam["geo"]) for i in range(4)]
R1eq = [L(n, t**i * (t - c8) * (t - y) * hFam["geo"]) for i in range(3)]
check("R1 equations are I_{i+1} - c8 I_i", all(sp.simplify(R1eq[i] - (Iq[i+1] - c8*Iq[i])) == 0 for i in range(3)))
Theta = sp.Matrix(3, 3, lambda i, j: B[i + j]).det()
Q1 = sp.expand(S(G["Q1"]))
rt = sp.factor(sp.cancel(Theta / Q1))
print("  Theta / Q1 =", rt)
check("Q1_zero: Theta = harmless^(+-1) * Q1", harmless(sp.numer(rt)) and harmless(sp.denom(rt)))
Gam = Iq[0] * Iq[2] - Iq[1]**2
Gy = sp.expand(S(G["Gy"]))
rg = sp.factor(sp.cancel(Gam / Gy))
print("  Gamma / Gy =", rg)
check("Gy_zero: Gamma = harmless^(+-1) * Gy", harmless(sp.numer(rg)) and harmless(sp.denom(rg)))
print(f"[{time.time()-T0:.1f}s] R1 inputs done", flush=True)
# R2/R3
B2 = json.load(open(os.path.join(HERE, "p2e_bezout_R2.json")))["R2"]["psi"]
B3 = json.load(open(os.path.join(HERE, "p2e_bezout_R3.json")))["R3"]["psi"]
for row, j, Bz in (("R2", 1, B2), ("R3", 2, B3)):
    UN = [sp.expand(S(u)) for u in G[row]["UN"]]
    Uden = S(G[row]["Uden"])
    # U_i = <(1-t)^i h>_n ; UN_k = Uden * U_{j+k} (with the N! scaling of L at N = n: n!*Lmom n)
    for k in range(3):
        check(f"{row}: UN_{k} = Uden * n!*Lmom n ((1-X)^{j+k} h)", sp.simplify(Uden * L(n, (1 - t)**(j + k) * hFam["geo"]) - UN[k]) == 0)
    # row equations: (n+j')!*Lmom(n+j') g = (1-y) U_j' - U_{j'+1}, for j' = j, j+1
    for k in range(2):
        jj = j + k
        lhs = L(n + jj, (t - y) * hFam["geo"])  # (n+jj)! * Lmom (n+jj) g
        rhs = (1 - y) * L(n, (1 - t)**jj * hFam["geo"]) - L(n, (1 - t)**(jj + 1) * hFam["geo"])
        check(f"{row}: (n+{jj})!Lmom(n+{jj}) g = (1-y)U_{jj} - U_{jj+1}", sp.simplify(lhs - rhs) == 0)
    Th = sp.expand(S(G[row]["Thj"]))
    rT = sp.factor(sp.cancel((UN[0] * UN[2] - UN[1]**2) / Th))
    check(f"{row}: UN0*UN2 - UN1^2 = harmless * Th  ({rT})", harmless(rT))
    Vpsi = sp.expand(S(G[row]["Vpsi"]))
    psiY = sp.expand(sum(psiNi[i] * (UN[0] - UN[1])**i * UN[0]**(3 - i) for i in range(4)))
    rV = sp.factor(sp.cancel(psiY / Vpsi))
    check(f"{row}: sum psiN_i (UN0-UN1)^i UN0^(3-i) = harmless * Vpsi  ({rV})", harmless(rV))
    # U_j != 0: Res_x(UN0, UN1) harmless
    r01 = sp.factor(sp.resultant(sp.Poly(UN[0], x), sp.Poly(UN[1], x)))
    check(f"{row}: Res_x(UN0, UN1) harmless ({r01})", harmless(r01))
    # Bezout from JSON: U*Th + V*Vpsi = D
    dd = lambda Lst: sp.Add(*[sp.Integer(int(cf)) * n**int(i) * x**int(jx) for i, jx, cf in Lst])
    U_, V_, D_ = dd(Bz["U"]), dd(Bz["V"]), dd(Bz["D"])
    check(f"{row}: JSON Bezout U*Th + V*Vpsi = D (exact)", sp.expand(U_ * Th + V_ * Vpsi - D_) == 0)
    check(f"{row}: D free of x", sp.expand(D_).free_symbols <= {n})
    Df = sp.factor(D_)
    print(f"  {row}: D = {Df}")
    cD, flD = sp.factor_list(D_)
    ok_ = True
    for fc, mlt in flD:
        if harmless(fc):
            continue
        if sp.expand(fc - f_pol) == 0 or sp.expand(fc + f_pol) == 0 or sp.expand(fc - g_pol) == 0 or sp.expand(fc + g_pol) == 0:
            continue
        ok_ = False
    check(f"{row}: D = harmless * f^a * g*^b (nonzero at naturals)", ok_)
print(f"[{time.time()-T0:.1f}s] R2/R3 done", flush=True)
# R1 data consistency (the full Bezout identity is checked in check_p2e_geom.py; here only D)
B1 = json.load(open(os.path.join(HERE, "p2e_bezout_R1.json")))["R1"]
D1 = sp.Add(*[sp.Integer(int(cf)) * n**int(i) * x**int(jx) for i, jx, cf in B1["D"]])
check("R1: D free of x", sp.expand(D1).free_symbols <= {n})
c1, fl1 = sp.factor_list(sp.expand(D1))
bad = [fc for fc, _ in fl1 if not (harmless(fc) or sp.expand(fc**2 - f_pol**2) == 0 or sp.expand(fc**2 - g_pol**2) == 0 or sp.expand(fc**2 - P10_pol**2) == 0)]
check("R1: D = harmless * f^6 g* P10", bad == [])
print("FAILURES:", fails)
print(f"[{time.time()-T0:.1f}s] all done")
