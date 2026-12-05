"""Generate the certificate parts of lean/RKBound/P2/ThmA/Sparse.lean (prefix peS_).

Normalization: every moment catMom(n+j, k) (j = 0, 1, k <= 7) is written as
W * k!/8! * prod_{l=j+k+2}^{9} (m + l), with W = catMom n 8 and m = (n : K).
For each lemma we compute multipliers lam_j and a harmless M with
W * M * goal = sum_j lam_j * H_j (+ mu * side hypothesis), and verify it exactly.
Usage: python3 peS_gen.py > out.lean (prints Lean snippets).
"""
import json, sys, os
import sympy as sp
from math import factorial

m, W, T = sp.symbols('m W T')
a0, a1, a2, a3, x, y, c, s, r = sp.symbols('a0 a1 a2 a3 x y c s r')
HERE = os.path.dirname(os.path.abspath(__file__))
CERTS = json.load(open(os.path.join(HERE, 'p2e_sparse_certs.json')))

def wgt(j, k):
    p = sp.Integer(1)
    for l in range(j + k + 2, 10):
        p *= (m + l)
    return sp.Rational(factorial(k), factorial(8)) * p

def moment(P, j):
    """W * sum_k e_k * wgt(j,k) for polynomial P in T."""
    P = sp.Poly(sp.expand(P), T)
    return sp.expand(W * sum(cf * wgt(j, mon[0]) for mon, cf in zip(P.monoms(), P.coeffs())))

def lean_poly(e, names):
    """Print a polynomial with rational coefficients in Lean syntax."""
    e = sp.expand(e)
    if e == 0:
        return "0"
    gens = [v for v in names]
    P = sp.Poly(e, *gens)
    out = []
    for mon, cf in P.terms():
        cf = sp.Rational(cf)
        fac = []
        for v, ex in zip(gens, mon):
            if ex == 1: fac.append(names[v])
            elif ex > 1: fac.append(f"{names[v]} ^ {ex}")
        num, den = abs(cf.p), cf.q
        cs = str(num) if den == 1 else f"({num} / {den})"
        if fac:
            body = " * ".join(fac) if (num == 1 and den == 1) else cs + " * " + " * ".join(fac)
        else:
            body = cs
        out.append(("- " if cf < 0 else "+ ") + body)
    s_ = " ".join(out)
    if s_.startswith("+ "): s_ = s_[2:]
    else: s_ = "-" + s_[2:]
    return "(" + s_ + ")"

NM = {m: 'm', W: 'W', a0: 'a0', a1: 'a1', a2: 'a2', a3: 'a3', x: 'x', y: 'y', c: 'c', s: 's', r: 'r'}

def expansion(P, names):
    """Lean RHS sum C e_k * X ^ k for polynomial P in T."""
    Pp = sp.Poly(sp.expand(P), T)
    terms = []
    for (k,), cf in sorted(zip(Pp.monoms(), Pp.coeffs())):
        terms.append(f"C {lean_poly(cf, names)} * X ^ {k}")
    return " + ".join(terms)

def harmless_nat(Mexpr):
    """Return Lean (K-side, ℕ-side) strings for a harmless integer polynomial in m."""
    f = sp.factor_list(sp.expand(Mexpr), m)
    const, facs = f
    assert const > 0 and sp.Integer(const) == const, (const, facs)
    ks, ns = [str(const)], [str(const)]
    for g, ex in facs:
        g = sp.Poly(g, m)
        assert g.degree() == 1 and g.LC() == 1 and g.TC() > 0, g
        l = int(g.TC())
        ks.append(f"((n : K) + {l})" + (f" ^ {ex}" if ex > 1 else ""))
        ns.append(f"(n + {l})" + (f" ^ {ex}" if ex > 1 else ""))
    return " * ".join(ks), " * ".join(ns)

def normalize(lams, M, goal, hyps, extra=0):
    """Scale so M is a positive integer polynomial; check W*M*goal == sum lam*H + extra."""
    den = sp.lcm([sp.fraction(sp.together(l))[1] for l in lams] + [sp.fraction(sp.together(M))[1]])
    lams = [sp.expand(sp.cancel(l * den)) for l in lams]
    M = sp.expand(sp.cancel(M * den)); extra = sp.expand(extra * den)
    cont = sp.Poly(M, m).LC()
    # make content of M integer positive
    sgn = 1 if cont > 0 else -1
    lams = [sp.expand(sgn * l) for l in lams]; M = sp.expand(sgn * M); extra = sp.expand(sgn * extra)
    chk = sp.expand(W * M * goal - sum(l * h for l, h in zip(lams, hyps)) - extra)
    assert chk == 0, chk
    return lams, M, extra

out = []
def emit(s_): out.append(s_)

# ---------- peS_c, peS_d lemmas ----------
def prod_str(j, k):
    ls = list(range(j + k + 2, 10))
    if not ls: return "1"
    return " * ".join(f"((n : K) + {l})" for l in ls)

for k in range(8):
    emit(f"theorem peS_c{k} (n : ℕ) : (catMom n {k} : K) = catMom n 8 * ({factorial(k)} / 40320 * ({prod_str(0,k)})) := by\n"
         f"  rw [peS_cm0 n {k} 8 (by norm_num)]\n  congr 1\n"
         f"  simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,\n"
         f"    Nat.factorial, Nat.reduceAdd, Nat.reduceSub, Nat.reduceMul]\n  push_cast\n  ring\n")
for k in range(7):
    emit(f"theorem peS_d{k} (n : ℕ) : (catMom (n + 1) {k} : K) = catMom n 8 * ({factorial(k)} / 40320 * ({prod_str(1,k)})) := by\n"
         f"  rw [peS_cm n 1 {k} 8 (by norm_num)]\n  congr 1\n"
         f"  simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,\n"
         f"    Nat.factorial, Nat.reduceAdd, Nat.reduceSub, Nat.reduceMul]\n  push_cast\n  ring\n")

CD = "peS_c0, peS_c1, peS_c2, peS_c3, peS_c4, peS_c5, peS_c6, peS_c7"
DD = "peS_d0, peS_d1, peS_d2, peS_d3, peS_d4, peS_d5, peS_d6"
PUSH = "simp only [psiA, qdivA, hFam, map_add, map_sub, map_mul, map_neg, map_pow, map_one, map_ofNat]"

psi = a0 + a1*T + a2*T**2 + a3*T**3
cub = {1: 24 - 36*(m+5)*T + 12*(m+5)*(m+6)*T**2 - (m+5)*(m+6)*(m+7)*T**3,
       2: 60 - 60*(m+6)*T + 15*(m+6)*(m+7)*T**2 - (m+6)*(m+7)*(m+8)*T**3}
fam = {1: 'm4', 2: 'm1'}

def lc_str(d):
    return " * ".join(f"((n : K) + {l})" for l in (d+4, d+5, d+6))

# ---------- S2 relations ----------
for d in (1, 2):
    js = [1, 2, 3] if d == 1 else [2, 3, 4]
    H = [moment(T**j * psi, 0) for j in js]
    Pd = sp.Poly(cub[d], T).all_coeffs()[::-1]  # P_0..P_3
    lc = -(m+d+4)*(m+d+5)*(m+d+6)
    assert sp.expand(Pd[3] - lc) == 0
    rels = []
    lam = sp.symbols('l0:3')
    for i in range(3):
        goal = sp.expand(lc * [a0, a1, a2][i] - a3 * Pd[i])
        # sum lam_j H_j / W == goal (M absorbed in lam denominators)
        expr = sp.expand(sum(l * h / W for l, h in zip(lam, H)) - goal)
        eqs = [sp.Poly(expr, a0, a1, a2, a3).coeff_monomial(mm) for mm in (a0, a1, a2, a3)]
        sol = sp.solve(eqs, lam, dict=True)
        assert len(sol) == 1
        ls = [sp.cancel(sol[0][l]) for l in lam]
        ls, M, _ = normalize(ls, sp.Integer(1), goal, H)
        rels.append((goal, ls, M))
    # Lean
    stmt = " ∧ ".join(
        f"-({lc_str(d)}) * {['a0','a1','a2'][i]} - a3 * {lean_poly(Pd[i], {m: '(n : K)'})} = 0" for i in range(3))
    emit(f"theorem peS_rel_{fam[d]} (n : ℕ) (x a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .{fam[d]}) :\n    {stmt} := by")
    if d == 1:
        emit("  obtain ⟨h1, h2, h3, -⟩ := hM")
        hn = ["h1", "h2", "h3"]; lhs = ["X", "X ^ 2", "X ^ 3"]
    else:
        emit("  obtain ⟨-, h1, h2, h3⟩ := hM")
        hn = ["h1", "h2", "h3"]; lhs = ["X ^ 2", "X ^ 3", "X ^ 4"]
    for hh, L, j in zip(hn, lhs, js):
        emit(f"  rw [show ({L} * psiA a0 a1 a2 a3 : K[X]) = {expansion(T**j*psi, NM)} by\n    {PUSH}; ring] at {hh}")
    emit(f"  simp only [peS_Ladd, LmomA_C_mul_X_pow, {CD}] at h1 h2 h3")
    emit("  have hW := peS_W (K := K) n")
    emit("  refine ⟨?_, ?_, ?_⟩")
    for i, (goal, ls, M) in enumerate(rels):
        Mk, Mn = harmless_nat(M)
        emit(f"  · have key : catMom n 8 * (({Mk}) * (-({lc_str(d)}) * {['a0','a1','a2'][i]} - a3 * {lean_poly(Pd[i], {m: '(n : K)'})})) = 0 := by")
        emit("      generalize (catMom n 8 : K) = W at h1 h2 h3 ⊢")
        emit("      generalize (n : K) = m at h1 h2 h3 ⊢")
        emit("      linear_combination " + " + ".join(f"{lean_poly(l, NM)} * {h}" for l, h in zip(ls, hn)))
        emit(f"    exact (mul_eq_zero.1 ((mul_eq_zero.1 key).resolve_left hW)).resolve_left\n      (by exact_mod_cast (show ({Mn} : ℕ) ≠ 0 by positivity))")
    emit("")

# ---------- S9 orth_root ----------
for d in (1, 2):
    hF = T**d * (T - r)
    H = [moment(T**i * (T - c) * ((T - s) * hF), 0) for i in range(3)]
    goal = cub[d].subs(T, r)
    lam = sp.symbols('l0:3')
    expr = sp.expand(sum(l * h / W for l, h in zip(lam, H)) - goal)
    eqs = sp.Poly(expr, c, s).coeffs()
    sol = sp.solve(eqs, lam, dict=True)
    assert len(sol) == 1
    ls = [sp.cancel(sol[0][l]) for l in lam]
    ls, M, _ = normalize(ls, sp.Integer(1), goal, H)
    Mk, Mn = harmless_nat(M)
    name = 'orth_root_' + fam[d]
    emit(f"-- {name}")
    emit("  have h0 := h 0 (by norm_num)\n  have h1 := h 1 (by norm_num)\n  have h2 := h 2 (by norm_num)")
    for i in range(3):
        emit(f"  rw [show (X ^ {i} * (X - C c) * ((X - C s) * hFam r .{fam[d]}) : K[X]) = {expansion(T**i*(T-c)*((T-s)*hF), NM)} by\n    {PUSH}; ring] at h{i}")
    emit(f"  simp only [peS_Ladd, LmomA_C_mul_X_pow, {CD}] at h0 h1 h2")
    emit(f"  have key : catMom n 8 * (({Mk}) * cub{d} (n : K) r) = 0 := by")
    emit(f"    unfold cub{d}")
    emit("    generalize (catMom n 8 : K) = W at h0 h1 h2 ⊢")
    emit("    generalize (n : K) = m at h0 h1 h2 ⊢")
    emit("    linear_combination " + " + ".join(f"{lean_poly(l, NM)} * h{i}" for i, l in enumerate(ls)))
    emit(f"  exact (mul_eq_zero.1 ((mul_eq_zero.1 key).resolve_left (peS_W n))).resolve_left\n    (by exact_mod_cast (show ({Mn} : ℕ) ≠ 0 by positivity))")
    emit("")

# ---------- S10 two roots ----------
nu, t = sp.symbols('nu t')
for d, scale, kk, fexpr in ((1, 8, 2, None), (2, 27, sp.Rational(5, 3), None)):
    cr = CERTS[f'res_d{d}']
    A = sp.sympify(cr['A']); B = sp.sympify(cr['B']); U = sp.sympify(cr['U']); V = sp.sympify(cr['V']); R = sp.sympify(cr['r'])
    sub = {nu: m, t: x}
    A, B, U, V, R = [sp.expand(e.subs(sub)) for e in (A, B, U, V, R)]
    assert sp.expand(A - cub[d].subs(T, x)) == 0
    assert sp.expand(B - scale * cub[d].subs(T, kk * x)) == 0
    assert sp.expand(U * A + V * B - R) == 0
    emit(f"-- cub{d}_two_roots: R = {R}")
    emit(f"    linear_combination {lean_poly(U, NM)} * h1 + {scale} * {lean_poly(V, NM)} * h2")
    emit("")

# ---------- S8 R23 ----------
for d in (1, 2):
    cr = CERTS[f'R23_d{d}']
    a_ = sp.Symbol('a')
    E = [sp.sympify(e).subs(a_, m) for e in cr['E']]
    U = sp.sympify(cr['U']).subs(a_, m); V = sp.sympify(cr['V']).subs(a_, m); R = sp.sympify(cr['r']).subs(a_, m)
    assert sp.expand(U*E[0] + V*E[1] - R) == 0
    g = (T - y) * T**d * (T - x)
    H = [moment(g, 0), moment(g, 1)]
    kx = 2*x if d == 1 else sp.Rational(5, 3)*x
    side = (y - 2*x) if d == 1 else (3*y - 5*x)
    mm = []
    for j in range(2):
        q = sp.cancel(H[j].subs(y, kx) / W / E[j])
        assert q.free_symbols <= {m}, q
        mm.append(q)
    lams = [U * mm[1], V * mm[0]]
    M = R * mm[0] * mm[1]
    den = sp.lcm([sp.fraction(sp.together(e))[1] for e in lams + [M]])
    lams = [sp.expand(sp.cancel(l * den)) for l in lams]; M = sp.expand(sp.cancel(M * den))
    sgn = 1 if sp.Poly(M, m).LC() > 0 else -1
    lams = [sp.expand(sgn * l) for l in lams]; M = sp.expand(sgn * M)
    resid = sp.expand(W * M - lams[0]*H[0] - lams[1]*H[1])
    S, rem = sp.div(sp.Poly(resid, y, x, m, W), sp.Poly(side, y, x, m, W))
    assert rem.is_zero
    mu = sp.expand(S.as_expr())
    assert sp.expand(W*M - lams[0]*H[0] - lams[1]*H[1] - mu*side) == 0
    Mk, Mn = harmless_nat(M)
    emit(f"-- R23_{fam[d]}")
    emit(f"  rw [show ((X - C y) * hFam x .{fam[d]} : K[X]) = {expansion(g, NM)} by\n    {PUSH}; ring] at h0 h1")
    emit(f"  simp only [peS_Ladd, LmomA_C_mul_X_pow, {CD}] at h0")
    emit(f"  simp only [peS_Ladd, LmomA_C_mul_X_pow, {DD}] at h1")
    emit(f"  have key : catMom a 8 * ({Mk.replace('(n : K)', '(a : K)')}) = 0 := by")
    emit("    generalize (catMom a 8 : K) = W at h0 h1 hyx ⊢")
    emit("    generalize (a : K) = m at h0 h1 hyx ⊢")
    emit("    linear_combination " + " + ".join(f"{lean_poly(l, NM)} * h{i}" for i, l in enumerate(lams)) + f" + {lean_poly(mu, NM)} * hyx")
    emit(f"  exact mul_ne_zero (peS_W a)\n    (by exact_mod_cast (show ({Mn.replace('(n +', '(a +')} : ℕ) ≠ 0 by positivity)) key")
    emit("")

print("\n".join(out))
