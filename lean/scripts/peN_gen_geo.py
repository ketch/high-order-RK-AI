"""peN: generate RKBound/P2/ThmA/GeoInput.lean and RKBound/P2/ThmA/Geo.lean (new Step 5 of thm:A).

  python3 lean/scripts/peN_gen_geo.py      (writes both files; log on stdout)

GeoInput.lean: the arrays of `peN_common.py` (checked against `peN_data.json`, which holds the
arrays used by the certificates). Geo.lean: the template `peN_Geo.lean.in` with the generated
`linear_combination` proofs filled in. Every `linear_combination` is checked here exactly (sympy):
goal.lhs - goal.rhs - sum coef * (hyp.lhs - hyp.rhs) expands to 0, with the hypotheses modeled as in
Lean: hc_k : F * c_k = M_k (F = n! (n+1)...(n+8), after `Br.catMom_clear n k 7`),
hj_j : sum_i a_i c_(j+i) = x^(j-1) (MomNorm), hR_i (peG_LR1), hov (peG_Lov), hy, r1 (R2_rel/R3_rel).
"""
import os, re, sys, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from p2e_common import nu as n, x  # noqa
import peN_common as PC  # noqa

f, y, c8, U0, U1 = sp.symbols("f y zz U0 U1")
a = sp.symbols("a0:4")
c = PC.c
M = PC.M
F = f*sp.prod([n + l for l in range(1, 9)])
F_TXT = "((n.factorial:K)*" + "*".join(f"({l} + (n:K))" for l in range(1, 9)) + ")"
UNAME = {}


def lean(e):
    """sympy expression -> Lean term (in K)."""
    s = sp.sstr(e, order="none").replace("**", "^")
    s = re.sub(r"\bc(\d)\b", r"catMom n \1", s)
    s = re.sub(r"\bnu\b", "(n:K)", s)
    s = re.sub(r"\bf\b", "(n.factorial:K)", s)
    s = re.sub(r"\bzz\b", "c8", s)
    for k, v in UNAME.items():
        s = re.sub(rf"\b{k}\b", v, s)
    return s


def lean_nat(e):
    """factored positive polynomial in nu -> Lean term in ℕ."""
    s = sp.sstr(sp.factor(e)).replace("**", "^")
    return re.sub(r"\bnu\b", "n", s)


def check(name, goal, combo):
    """goal: expression (lhs - rhs); combo: list of (coef, hyp expression)."""
    r = sp.expand(goal - sum(co*hy for co, hy in combo))
    assert r == 0, f"{name}: linear_combination fails: {r}"
    print(f"  check {name}: ok", flush=True)


def lc(combo, hypname):
    """Lean `linear_combination` argument."""
    return " + ".join(f"({lean(co)}) * {hypname[i]}" for i, (co, _) in enumerate(combo))


def Mtxt(k):
    if k == 7:
        return "5040"
    return "(" + " * ".join([str(sp.factorial(k))] + [f"((n:K) + {l})" for l in range(k + 2, 9)]) + ")"


def Mexpr(k):
    return M[k]


HC = {k: F*c[k] - M[k] for k in range(1, 8)}
HJ = {j: sum(a[i]*c[j+i] for i in range(4)) - x**(j - 1) for j in range(1, 5)}
SR = sp.expand((PC.t - y)*(PC.t - c8)*(2*PC.t - x))
S = [sp.Poly(SR, PC.t).coeff_monomial(PC.t**m) for m in range(4)]
assert S[3] == 2


def hR(i):
    return (2*c[i+5] + (-2*c8 - 3*x - 2*y)*c[i+4] + (3*c8*x + 2*c8*y + x**2 + 3*x*y)*c[i+3]
            - (c8*x**2 + 3*c8*x*y + x**2*y)*c[i+2] + c8*x**2*y*c[i+1])


for i in range(3):  # peG_LR1 is L_n(t^i (t-c8)(t-y) h)
    assert sp.expand(hR(i) - PC.Lsym(PC.t**i*(PC.t - c8)*(PC.t - y)*PC.h)) == 0
HOV = ((a[3]/10)*c[7] + (a[2]/10 - a[3]*x/4 + a[3]*y/10)*c[6]
       + (a[1]/10 - a[2]*x/4 + a[2]*y/10 + a[3]*x**2/6 - a[3]*x*y/4 + a[3]*y**2/10)*c[5]
       + (-(a[1]*x/4) + a[2]*x**2/6 - a[2]*x*y/4 + a[3]*x**2*y/6 - a[3]*x*y**2/4)*c[4]
       + (a[1]*x**2/6 + a[2]*x**2*y/6 + a[3]*x**2*y**2/6)*c[3])
qdiv = a[3]*PC.t**2 + (a[2] + a[3]*y)*PC.t + (a[1] + a[2]*y + a[3]*y**2)
assert sp.expand(HOV - PC.Lsym(qdiv*PC.J2h)) == 0
HY = a[0] + a[1]*y + a[2]*y**2 + a[3]*y**3
R1REL = (1 - y)*U0 - U1
P = {}


def hc_block(ks, indent="  "):
    s = "".join(f"{indent}have hc{k} := Br.catMom_clear (K := K) (n) {k} 7 (by norm_num)\n" for k in ks)
    hs = " ".join(f"hc{k}" for k in ks)
    s += (f"{indent}simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, "
          f"Finset.prod_range_zero,\n{indent}  Nat.factorial, Nat.succ_eq_add_one] at {hs}\n"
          f"{indent}norm_num at {hs}")
    return s


def clear_combo(expr):
    """For expr linear in the c_k: F*expr - sum_k kappa_k (F c_k - M_k) = expr|_{c->M}.
    Returns the hc part of the combination: [(-kappa_k, HC_k)]."""
    out = []
    for k in range(1, 8):
        kap = sp.expand(expr).coeff(c[k])
        if kap != 0:
            out.append((-kap, HC[k], f"hc{k}"))
    assert sp.expand(expr).coeff(c[0]) == 0
    return out


def lc_str(items):
    """items: list of (coef, hyp expression, hyp name) -> linear_combination text."""
    return " + ".join(f"({lean(co)}) * {nm}" for co, _, nm in items)


def check_items(name, goal, items):
    check(name, goal, [(co, hy) for co, hy, _ in items])


P["HC17"] = hc_block(range(1, 8))
P["HJ"] = ("  simp only [MomNorm] at hM\n"
           + "".join(f"  have hj{j} := hM {j} (by norm_num) (by norm_num)\n" for j in range(1, 5))
           + "  rw [Br.LmomA_X_pow_mul_psiA] at hj1 hj2 hj3 hj4\n"
           + "  simp only [Nat.reduceAdd, Nat.reduceSub, pow_zero, pow_one] at hj1 hj2 hj3 hj4")

# ---------------- peN_det3 ----------------
E = sp.Matrix(3, 3, lambda i, k: sp.Symbol(f"e{i}{k}"))
q = sp.symbols("q0:3")
detE = E[0, 0]*(E[1, 1]*E[2, 2] - E[1, 2]*E[2, 1]) - E[0, 1]*(E[1, 0]*E[2, 2] - E[1, 2]*E[2, 0]) \
    + E[0, 2]*(E[1, 0]*E[2, 1] - E[1, 1]*E[2, 0])
adj = E.adjugate()
rows = [sum(E[i, k]*q[k] for k in range(3)) for i in range(3)]
s = ""
for k in range(3):
    items = [(adj[k, i], rows[i], f"h{i}") for i in range(3)]
    check_items(f"peN_det3 {k}", detE*q[k], items)
    s += "  · linear_combination " + " + ".join(f"({sp.sstr(co).replace('**', '^')}) * {nm}"
                                                for co, _, nm in items) + "\n"
P["DET3"] = s.rstrip("\n")

# ---------------- peN_hankel ----------------
b = sp.symbols("b0:4")
HH = {j: sum(b[k]*c[j+k] for k in range(4)) for j in range(1, 5)}
H = sp.Matrix(4, 4, lambda j, k: M[j + 1 + k])
adjH = H.adjugate()
detH = sp.factor(H.det())
s = ""
for i in range(4):
    row = [sp.factor(adjH[i, j]) for j in range(4)]
    g = sp.gcd_list(row + [detH])
    lam = [sp.factor(sp.cancel(r/g)) for r in row]
    Pi = sp.factor(sp.cancel(detH/g))
    if sp.Poly(Pi, n).LC() < 0:
        lam, Pi = [-l for l in lam], -Pi
    items = []
    for j in range(4):
        items.append((lam[j]*F, HH[j+1], f"h{j+1}"))
        for k in range(4):
            items.append((-lam[j]*b[k], HC[j+1+k], f"hc{j+1+k}"))
    check_items(f"peN_hankel b{i}", Pi*b[i], items)
    print(f"    P_{i} = {Pi}")
    s += (f"  · have key : ({lean(Pi)}) * b{i} = 0 := by\n"
          f"      linear_combination {lc_str(items)}\n"
          f"    exact peG_cancel (peG_ne_of_cast _ ({lean_nat(Pi)}) (by positivity) (by push_cast; ring)) key\n")
P["HANKEL"] = s.rstrip("\n")

# ---------------- (R1) rows ----------------
Bt = [2*M[i+3] - 3*x*M[i+2] + x**2*M[i+1] for i in range(5)]
Btxt = [f"(2 * {Mtxt(i+3)} - 3 * x * {Mtxt(i+2)} + x ^ 2 * {Mtxt(i+1)})" for i in range(5)]
rows_stmt = []
s = ""
for i in range(3):
    rows_stmt.append(f"{Btxt[i+2]} - (y + c8) * {Btxt[i+1]} + y * c8 * {Btxt[i]} = 0")
    goal = Bt[i+2] - (y + c8)*Bt[i+1] + y*c8*Bt[i]
    items = [(F, hR(i), f"hR{i}")] + clear_combo(hR(i))
    check_items(f"peN_R1_rows {i}", goal, items)
    s += f"  · linear_combination {lc_str(items)}\n"
P["ROWS_STMT"] = "    " + " ∧\n    ".join(rows_stmt)
P["ROWS_PROOF"] = s.rstrip("\n")

# ---------------- (R1) L1 = c8 L0 ----------------
Lt = [12*M[i+6] - 36*x*M[i+5] + 35*x**2*M[i+4] - 10*x**3*M[i+3] for i in range(2)]
Ltxt = [f"(12 * {Mtxt(i+6)} - 36 * x * {Mtxt(i+5)} + 35 * x ^ 2 * {Mtxt(i+4)} - 10 * x ^ 3 * {Mtxt(i+3)})"
        for i in range(2)]
L_inline = f"{Ltxt[1]} - c8 * {Ltxt[0]} = 0"
P["L_STMT"] = "    " + L_inline
P["L_STMT_INLINE"] = L_inline
sigma = sum(S[m]*c[m+1] for m in range(4))
bb = [sigma*a[i] - S[i] for i in range(4)]
# hankel hypotheses
hk_items = {
    1: [(sigma, HJ[1], "hj1")],
    2: [(sigma, HJ[2], "hj2"), (-1, hR(0), "hR0")],
    3: [(sigma, HJ[3], "hj3"), (-1, hR(1), "hR1"), (-x, hR(0), "hR0")],
    4: [(sigma, HJ[4], "hj4"), (-1, hR(2), "hR2"), (-x, hR(1), "hR1"), (-x**2, hR(0), "hR0")],
}
for j in range(1, 5):
    check_items(f"peN_R1_L hankel h{j}", sum(bb[k]*c[j+k] for k in range(4)), hk_items[j])
Lc = [sp.expand(PC.Lsym(PC.t**i*(2*PC.t - x)*PC.J2h)) for i in range(2)]
hLu = Lc[1] - c8*Lc[0]
items = [(sigma, HOV, "hov")] + [(-sp.diff(HOV, a[i]), bb[i], f"e{i}") for i in (1, 2, 3)]
check_items("peN_R1_L uncleared", hLu, items)
hl_items = items
items2 = [(60*F, hLu, "hL")] + clear_combo(60*hLu)
check_items("peN_R1_L cleared", Lt[1] - c8*Lt[0], items2)
sig_t = f"({lean(sigma)})"
s = (f"  obtain ⟨-, e1, e2, e3⟩ := peN_hankel n ({sig_t} * a0 - ({lean(S[0])})) "
     f"({sig_t} * a1 - ({lean(S[1])})) ({sig_t} * a2 - ({lean(S[2])})) ({sig_t} * a3 - 2)\n")
for j in range(1, 5):
    s += f"    (by linear_combination {lc_str(hk_items[j])})\n"
s += (f"  have hL : {lean(Lc[1])} - c8 * ({lean(Lc[0])}) = 0 := by\n"
      f"    linear_combination {lc_str(hl_items)}\n")
s += hc_block(range(3, 8)) + "\n"
s += f"  linear_combination {lc_str(items2)}"
P["L_PROOF"] = s

# ---------------- (R1) keys ----------------
R = PC.compute()
Theta = sp.Matrix(3, 3, lambda i, j: Bt[i+j]).det()
detB = Bt[0]*(Bt[2]*Bt[4] - Bt[3]**2) - Bt[1]*(Bt[1]*Bt[4] - Bt[2]*Bt[3]) + Bt[2]*(Bt[1]*Bt[3] - Bt[2]**2)
check("Q1_zero key", R["kQ"]*R["Q1a"], [(1, sp.expand(detB))])


def key_block(kname, kappa, arr, hyp, extra_simp=""):
    return (f"  have key : ({lean(kappa)}) * eval2 (n : K) x {arr} = 0 := by\n"
            f"    simp only [{arr}, {extra_simp}eval2_cons, eval2_nil, eval1_cons, eval1_nil]{hyp[0]}\n"
            f"    push_cast{hyp[0]}\n"
            f"    linear_combination {hyp[1]}\n"
            f"  exact peG_cancel (peG_ne_of_cast _ ({lean_nat(kappa)}) (by positivity) (by push_cast; ring)) key")


P["Q1_KEY"] = key_block("kQ", R["kQ"], "Q1a", ("", "hd"))
Ct = [Lt[0]*Bt[i+1] - Lt[1]*Bt[i] for i in range(3)]
check("Gam_zero key", R["kG"]*R["GamA"], [(1, sp.expand(Ct[0]*Ct[2] - Ct[1]**2))])
P["GAM_KEY"] = key_block("kG", R["kG"], "GamA", ("", "hd"))

# ---------------- (R2), (R3): det E = 0 ----------------
qv = [a[1] + a[2]*y + a[3]*y**2, a[2] + a[3]*y, a[3]]
qtxt = ["(a1 + a2 * y + a3 * y ^ 2)", "(a2 + a3 * y)", "a3"]
for k in range(3):
    assert sp.expand(sp.Poly(qdiv, PC.t).coeff_monomial(PC.t**k) - qv[k]) == 0
s_dl = ""
for row, ks in (("R2", "(n+2)…(n+7)"), ("R3", "(n+3)…(n+8)")):
    UNAME.clear()
    UNAME.update({"U0": f"eval2 (n : K) x {row}U0", "U1": f"eval2 (n : K) x {row}U1"})
    Ut = [f"eval2 (n : K) x {row}U0", f"eval2 (n : K) x {row}U1"]

    def Ntxt(m):
        return f"({Mtxt(m+1)} - x * {Mtxt(m)})"
    Etxt = [[f"({Ut[0]} * {Ntxt(i+k+2)} + ({Ut[1]} - {Ut[0]}) * {Ntxt(i+k+1)})" for k in range(3)]
            for i in range(3)]
    Eexp = [[U0*(M[i+k+3] - x*M[i+k+2]) + (U1 - U0)*(M[i+k+2] - x*M[i+k+1]) for k in range(3)]
            for i in range(3)]
    Ec = [[U0*(c[i+k+3] - x*c[i+k+2]) + (U1 - U0)*(c[i+k+2] - x*c[i+k+1]) for k in range(3)]
          for i in range(3)]
    s_dl += (f"\n/-- ({row}): det E = 0 with E_ik = (n+8)!·L_n(t^(i+k+1)(t − x)(U0 t − U0 + U1)), U0, U1 the\n"
             f"cleared U_j, U_(j+1) ({ks}·U); cleared: {row}Dl(n, x) = 0. Needs no U0 ≠ 0. -/\n"
             f"theorem {row}_Dl (n : ℕ) (x y a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .geo)\n"
             f"    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0)\n"
             f"    (h1 : (1 - y) * eval2 (n : K) x {row}U0 = eval2 (n : K) x {row}U1) :\n"
             f"    eval2 (n : K) x {row}Dl = 0 := by\n"
             f"{P['HJ']}\n{P['HC17']}\n")
    for i in range(3):
        goal = sum(Eexp[i][k]*qv[k] for k in range(3))
        Nn = lambda m: c[m+1] - x*c[m]
        items = [(F*U0, HJ[i+2], f"hj{i+2}"), (-F*U0*x, HJ[i+1], f"hj{i+1}"),
                 (-F*U0*Nn(i+1), HY, "hy"), (-F*sum(qv[k]*Nn(i+1+k) for k in range(3)), R1REL, "h1")]
        items += clear_combo(sum(Ec[i][k]*qv[k] for k in range(3)))
        check_items(f"{row}_Dl row {i}", goal, items)
        s_dl += (f"  have hE{i} : " + " + ".join(f"{Etxt[i][k]} * {qtxt[k]}" for k in range(3)) + " = 0 := by\n"
                 f"    linear_combination {lc_str(items)}\n")
    det = sp.Matrix(Eexp).det()
    U0v, U1v = R[f"{row}U0"], R[f"{row}U1"]
    check(f"{row}_Dl key", R[f"k{row}"]*R[f"{row}Dl"], [(1, sp.expand(det.subs({U0: U0v, U1: U1v})))])
    s_dl += ("  obtain ⟨d0, d1, d2⟩ := peN_det3 _ _ _ _ _ _ _ _ _ _ _ _ hE0 hE1 hE2\n"
             "  have hd := peN_det_zero _ _ _ _ _ y _ _ _ _ hy hj1 d0 d1 d2\n")
    s_dl += key_block(f"k{row}", R[f"k{row}"], f"{row}Dl", (" at hd ⊢", "hd"),
                      extra_simp=f"{row}U0, {row}U1, ") + "\n"
P["DL"] = s_dl.rstrip("\n")

# ---------------- write Geo.lean ----------------
tpl = open(os.path.join(HERE, "peN_Geo.lean.in")).read()
for k, v in P.items():
    assert f"@@{k}@@" in tpl, k
    tpl = tpl.replace(f"@@{k}@@", v)
assert "@@" not in tpl
open(os.path.join(LEAN, "RKBound/P2/ThmA/Geo.lean"), "w").write(tpl)
print(f"  Geo.lean: {len(tpl.encode())} bytes")

# ---------------- write GeoInput.lean ----------------
D = json.load(open(os.path.join(HERE, "peN_data.json")))
for k in ("GamA", "R2Dl", "R3Dl"):
    dd = {(int(i), int(j)): int(v) for i, j, v in D[k]}
    assert sp.expand(sp.Add(*[v*n**i*x**j for (i, j), v in dd.items()]) - R[k]) == 0, k


def arr2(e):
    Pp = sp.Poly(sp.expand(e), n, x)
    dx = Pp.degree(x)
    cols = []
    for j in range(dx + 1):
        col = {i: int(v) for (i, jj), v in Pp.terms() if jj == j}
        dn = max(col.keys(), default=-1)
        cols.append("[" + ", ".join(str(col.get(i, 0)) for i in range(dn + 1)) + "]")
    return "[" + ", ".join(cols) + "]"


DOC = {
    "Q1a": "N_x(Θ), Θ = det[⟨t^(i+j) h⟩]_{i,j<3}. Degree 6 in x.",
    "GamA": "N_x(Γ), Γ = C_0 C_2 - C_1², C_i = L_0 B_(i+1) - L_1 B_i. Degree 10 in x.",
    "R2U0": "(R2) cleared U_{j+0}.", "R2U1": "(R2) cleared U_{j+1}.", "R2U2": "(R2) cleared U_{j+2}.",
    "R2Th": "(R2) N_x(U0·U2 - U1²).", "R2Dl": "(R2) N_x(det E), E as in the module docstring. Degree 9 in x.",
    "R3U0": "(R3) cleared U_{j+0}.", "R3U1": "(R3) cleared U_{j+1}.", "R3U2": "(R3) cleared U_{j+2}.",
    "R3Th": "(R3) N_x(U0·U2 - U1²).", "R3Dl": "(R3) N_x(det E), E as in the module docstring. Degree 9 in x.",
}
kf = lambda k: sp.sstr(sp.factor(R[k]).subs(n, sp.Symbol("n"))).replace("**", "^")
gi = f"""import RKBound.P2.Cert.Arr

/-!
# Thm A Step 5: input polynomials of the geometric family (generated)

Generated by `lean/scripts/peN_gen_geo.py` (definitions in `lean/scripts/peN_common.py`); do not edit.
Arrays: `P2` = polynomial in (n, x) (outer list over powers of x, inner over powers of n). Meaning,
with ⟨F⟩ = ∫₀¹ (1-t)^n F(t) dt = n! · `LmomA n F`, h = t(t-x)(2t-x), M_k = (n+8)!·L_n(t^k), and
N_x(·) = the cleared numerator with the stated harmless factor removed:

* (R1) B_i = (n+8)!·L_n(t^i h), L_i = 60(n+8)!·L_n(t^i (2t-x) J²h).
  `Q1a` = det[B_(i+j)]_(i,j<3) / ({kf("kQ")}).
  `GamA` = (C_0 C_2 - C_1²) / ({kf("kG")}), C_i = L_0 B_(i+1) - L_1 B_i.
* (R2), (R3) (j = 1, 2): U_i = ⟨(1-t)^i h⟩. `R2U k` = (n+2)…(n+7)·U_(1+k), `R3U k` = (n+3)…(n+8)·U_(2+k)
  (k = 0, 1, 2). `R2Th` = (U0·U2 - U1²)/(2(n+2)(n+7)), `R3Th` = (…)/(2(n+3)(n+8)) (U = R2U resp. R3U).
  `RjDl` = det E / κ_j with E_ik = (n+8)!·L_n(t^(i+k+1)(t-x)(U0 t - U0 + U1)) (U = RjU),
  κ_1 = {kf("kR2")},
  κ_2 = {kf("kR3")}.
-/

namespace RK.ThmA.GeoIn

open RK.Cert

"""
for k in ("Q1a", "GamA", "R2U0", "R2U1", "R2U2", "R2Th", "R2Dl", "R3U0", "R3U1", "R3U2", "R3Th", "R3Dl"):
    gi += f"/-- {DOC[k]} -/\ndef {k} : P2 := {arr2(R[k])}\n\n"
gi += "end RK.ThmA.GeoIn\n"
open(os.path.join(LEAN, "RKBound/P2/ThmA/GeoInput.lean"), "w").write(gi)
print(f"  GeoInput.lean: {len(gi.encode())} bytes")
