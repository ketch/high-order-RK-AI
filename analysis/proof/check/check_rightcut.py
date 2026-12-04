"""Symbolic checks for the right-cut proof of F(n,7,9) (proof NOTES Sec. 10; cgpt/right-cut-proof.md).
Proof checker, 2026-12-04. Everything is exact in sympy with n symbolic unless said otherwise.
L(f) = int_0^1 (1-t)^n f, so L(t^a) = a!/((n+1)(n+2)...(n+a+1)).  J f = int_0^t f."""
import sympy as sp

n, t, x, s, c6 = sp.symbols("n t x s c6")
L_mono = lambda a: sp.factorial(a) / sp.rf(n + 1, a + 1)
def L(f):
    P = sp.Poly(sp.expand(f), t)
    return sp.simplify(sum(co * L_mono(m[0]) for m, co in zip(P.monoms(), P.coeffs())))
J = lambda f: sp.integrate(f, (t, 0, t))
def Jp(f, j):
    for _ in range(j):
        f = J(f)
    return sp.expand(f)

out = []
# 1. identities used in steps 4-6
a = sp.symbols("a0:5")
f = sum(a[i] * t**i for i in range(5))
for j in range(4):
    ok1 = sp.expand(Jp(t * f, j) - (t * Jp(f, j) - j * Jp(f, j + 1))) == 0
    ok2 = sp.simplify(L(Jp(t * f, j)) - (L(Jp(f, j)) - (n + j + 1) * L(Jp(f, j + 1)))) == 0
    # L(J^j g) = n!/(n+j)! * int (1-t)^(n+j) g  (adjoint of J^j), written with L shifted:
    Lsh = lambda g, k: sp.simplify(sum(co * sp.factorial(m[0]) / sp.rf(n + k + 1, m[0] + 1)
                                       for m, co in zip(sp.Poly(sp.expand(g), t).monoms(), sp.Poly(sp.expand(g), t).coeffs())))
    ok3 = sp.simplify(L(Jp(f, j)) - Lsh(f, j) / sp.rf(n + 1, j)) == 0
    out.append(f"j={j}: J^j(tf) = tJ^j f - jJ^(j+1)f: {ok1}; L(J^j(tf)) = F_j-(n+j+1)F_(j+1): {ok2}; "
               f"L(J^j g) = int(1-t)^(n+j) g /((n+1)...(n+j)): {ok3}")

# 2. step 3: h from the three conditions L_r(h) = L_r(t h) = L_r(J h) = 0 for each admissible weight
h1, h2, h3 = sp.symbols("h1 h2 h3")
h = h1 * t + h2 * t**2 + h3 * t**3
P = (n + 5) * (n + 6) * (n + 7) * x**3 - 12 * (n + 5) * (n + 6) * x**2 + 36 * (n + 5) * x - 24
qii = t**2 - 10 * t / (n + 7) + 20 / ((n + 6) * (n + 7))
qiii = t**2 - 8 * t / (n + 6) + 12 / ((n + 5) * (n + 6))
def conds_weight(q):
    Lr = lambda g: L(sp.expand(q * g))
    return [Lr(h), Lr(t * h), Lr(J(h))]
for name, q in (("(ii) m3=m4=0", qii), ("(iii) m2=m3=0", qiii)):
    eqs = conds_weight(q)
    M = sp.Matrix([[sp.diff(e, v) for v in (h1, h2, h3)] for e in eqs])
    ns = M.nullspace()
    out.append(f"step 3 {name}: nullity {len(ns)}, h coefficients (t,t^2,t^3) = {[sp.simplify(v) for v in ns[0]]}")
# point mass at x (moments m_k = x^k): conditions h(x) = 0, x h(x) = 0, int_0^x h = 0
eqs = [h.subs(t, x), x * h.subs(t, x), J(h).subs(t, x)]
M = sp.Matrix([[sp.diff(e, v) for v in (h1, h2, h3)] for e in eqs])
ns = M.nullspace()
hc = sp.factor(sum(v * t**(i + 1) for i, v in enumerate(ns[0])))
out.append(f"step 3 point mass: nullity {len(ns)}, h = {hc}  (rank of M for x != 0: {M.rank()})")
hcub = t * (t - x) * (t - x / 2)
out.append(f"  t(t-x)(t-x/2) proportional: {sp.simplify(sp.cancel(hc / hcub)).free_symbols <= {x}}")
# also check that the point-mass weight (1-t)^n q_x for a root x of P has moments x^k up to scale
# (re-derivation of 2b already done in check_weights55.py)

# 3. step 4: H_j for h = t(t-x)(t-x/2), Q_j and resultants
for j in range(4):
    Hj = sp.factor(L(Jp(hcub, j)))
    Qj = (n + j + 3) * (n + j + 4) * x**2 - 6 * (n + j + 4) * x + 12
    ratio = sp.factor(sp.simplify(Hj / Qj))
    out.append(f"H_{j} = {Hj};  H_{j}/Q_{j} = {ratio} (x-free: {x not in ratio.free_symbols})")
    if j >= 2:
        out.append(f"  Res_x(P_n, Q_{j}) = {sp.factor(sp.resultant(P, Qj, x))}")
for e, name in ((2, "t^2"), (3, "t^3")):
    out.append(f"H_j for h = {name}: {[sp.factor(L(Jp(t**e, j))) for j in range(4)]}")

# 4. step 6: P_n / ((n+5)(n+6)(n+7)) is the monic orthogonal cubic for t(1-t)^n dt
Pt = P.subs(x, t)
orth = [sp.simplify(L(t * Pt * t**i)) for i in range(3)]
out.append(f"step 6: L(t P_n(t) t^i), i=0,1,2 = {orth}")
R = sp.factor(sp.resultant(P, 8 * P.subs(x, x / 2), x))
out.append(f"Res_x(P_n(x), 8 P_n(x/2)) = {R}")
cub = 17 * n**3 - 56 * n**2 - 619 * n - 942
out.append(f"roots of 17n^3-56n^2-619n-942: {[sp.N(r, 8) for r in sp.Poly(cub, n).nroots()]}; "
           f"values at n=8,9: {cub.subs(n, 8)}, {cub.subs(n, 9)}")
out.append(f"other factors of the resultant vanish only at n in {{-5,-6,-7}}")

# 5. near-counterexample: at the real root n* the quadrature step has a solution
nstar = [r for r in sp.Poly(cub, n).nroots(n=30) if r.is_real][0]
Pn = sp.Poly(P.subs(n, nstar), x)
roots = Pn.nroots(n=30)
pairs = [(r1, r2) for r1 in roots for r2 in roots if abs(r1 - 2 * r2) < 1e-20]
out.append(f"n* = {sp.N(nstar, 12)}: roots of P_n* = {[sp.N(r, 10) for r in roots]}; pairs (x, x/2): {[(sp.N(p[0], 10), sp.N(p[1], 10)) for p in pairs]}")
if pairs:
    xs, x2 = pairs[0]
    c6s = [r for r in roots if abs(r - xs) > 1e-12 and abs(r - x2) > 1e-12][0]
    hs = t * (t - xs) * (t - xs / 2)
    res = [sp.N(L(Jp((t - c6s) * hs, j)).subs(n, nstar), 12) for j in range(3)]
    out.append(f"  with c6 = third root {sp.N(c6s, 10)}: L(J^j((t-c6)h)), j=0,1,2 = {res} (step 6 is satisfied: "
               f"the contradiction at this step uses n != n*)")
print("\n".join(out))
