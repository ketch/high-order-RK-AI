"""peG: generate linear_combination coefficients for RKBound/P2/ThmA/Geo.lean (part e, G1-G7).
Everything is derived from the definitions (System.lean) and the arrays of GeoInput.lean;
each identity is checked exactly here before printing. Output: Lean snippets on stdout."""
import re, ast, sys, os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "..", "RKBound/P2/ThmA/GeoInput.lean")).read()
nn, x, y, c8, f, t = sp.symbols("nn x y c8 f t")
A = sp.symbols("a0:4")
arr = {}
for name, body in re.findall(r"def (\w+) : P[23] := (\[.*\])", src):
    arr[name] = ast.literal_eval(body)
def ev1(p): return sum(c * nn**i for i, c in enumerate(p))
def ev2(p): return sum(ev1(q) * x**j for j, q in enumerate(p))
def ev3(p): return sum(ev2(q) * y**j for j, q in enumerate(p))
E = {k: sp.expand(ev3(v) if k in ("Gya", "Pya") else ev2(v)) for k, v in arr.items()}

def lean(e):
    s = sp.sstr(e, order="none").replace("**", "^")
    s = re.sub(r"\bnn\b", "(n:K)", s)
    s = re.sub(r"\bf\b", "(n.factorial:K)", s)
    return s
def ok(name, cond):
    print(f"-- CHECK {name}: {'ok' if cond else 'FAIL'}")
    if not cond: sys.exit(1)

def pprod(lo, hi, N):  # prod_{l=lo}^{hi} (N+l)
    return sp.prod([N + l for l in range(lo, hi + 1)])
def p_clear(N, k, D):  # (N+D+1)! catMom N k = k! prod_{l=k+2}^{D+1} (N+l)
    return sp.factorial(k) * pprod(k + 2, D + 1, N)
def Ffac(N, D, shift):  # (N+D+1)!/n! with N = n + shift
    return pprod(1, shift + D + 1, nn)

V = {}
h = t * (t - x) * (2 * t - x)
def coeffs(P):
    P = sp.Poly(sp.expand(P), t); return {m[0]: c for m, c in P.terms()}

# ---- G1: psi ----
D = 7; F = Ffac(nn, D, 0) * f
p = {k: p_clear(nn, k, D) for k in range(8)}
H = sp.Matrix(4, 4, lambda j, l: p[j + 1 + l])   # row j <-> equation j+1, column l <-> a_l
Hinv = H.inv()
psiN = [E[f"psiN{i}"] for i in range(4)]
for i in range(4):
    lam = [sp.factor(144 * Hinv[i, j]) for j in range(4)]
    c = sp.lcm([sp.denom(sp.together(l)) for l in lam])
    c = sp.factor(c)
    lamc = [sp.factor(sp.cancel(l * c)) for l in lam]
    # E_j = sum_l a_l p_{j+1+l} - F x^j ;  sum_j lamc_j E_j == c (144 a_i - f psiN_i)
    Ej = [sum(A[l] * p[j + 1 + l] for l in range(4)) - F * x**j for j in range(4)]
    ok(f"psi{i}", sp.expand(sum(lamc[j] * Ej[j] for j in range(4)) - c * (144 * A[i] - f * psiN[i])) == 0)
    terms = []
    for j in range(4):
        terms.append(f"({lean(lamc[j])}) * (({lean(F)}) * hj{j+1})")
        for l in range(4):
            terms.append(f"({lean(lamc[j])}) * a{l} * hc{j+1+l}")
    print(f"-- psi{i}: c = {c}")
    V[f"PSI{i}_C"] = c
    V[f"PSI{i}_LC"] = " + ".join(t_ if 'hj' in t_ else '-' + t_ for t_ in terms)

# ---- R1 expansions ----
R1poly = coeffs((t - c8) * (t - y) * h)   # shift i
print("LR1 coefficients:", {k: sp.factor(v) for k, v in R1poly.items()})
# b_k = cleared <t^k h>; E_i = sum_k R1poly[k] p[i+k]
hco = coeffs(h)
b = {k: sp.expand(sum(c * p[k + m] for m, c in hco.items())) for k in range(5)}
Ei = [sp.expand(sum(c * p[i + k] for k, c in R1poly.items())) for i in range(3)]
for i in range(3):
    ok(f"E{i} = b_(i+2) - (y+c8) b_(i+1) + y c8 b_i", sp.expand(Ei[i] - (b[i+2] - (y+c8)*b[i+1] + y*c8*b[i])) == 0)
M = sp.Matrix(3, 3, lambda i, j: b[i + j])
cof = [sp.expand(M.cofactor(i, 2)) for i in range(3)]
det = sp.expand(M.det())
ok("det = sum E_i cof_i", sp.expand(sum(Ei[i] * cof[i] for i in range(3)) - det) == 0)
rQ = sp.factor(sp.cancel(det / E["Q1a"]))
print("-- det/Q1 =", rQ)
ok("det/Q1 polynomial in n", sp.denom(sp.together(rQ)) == 1 and rQ.free_symbols <= {nn})
def r1_terms(coefs):
    terms = []
    for i in range(3):
        terms.append(f"({lean(coefs[i])}) * (({lean(F)}) * hR{i})")
        for k, cc in R1poly.items():
            terms.append(f"-({lean(sp.expand(coefs[i] * cc))}) * hc{i+k}")
    return " + ".join(terms)
V["Q1_C"] = rQ
IN = [sp.expand(b[i+1] - y*b[i]) for i in range(3)]
gam = sp.expand(IN[0]*Ei[1] - IN[1]*Ei[0])
rG = sp.factor(sp.cancel(gam / E["Gya"]))
print("-- Gamma/Gy =", rG)
ok("Gamma/Gy polynomial in n", sp.denom(sp.together(rG)) == 1 and rG.free_symbols <= {nn})
V["GY_C"] = rG

# ---- G7 overlap ----
qd = A[3]*t**2 + (A[2] + A[3]*y)*t + (A[1] + A[2]*y + A[3]*y**2)
J2 = t**5/10 - x/4*t**4 + x**2/6*t**3
ov = coeffs(qd * J2)
print("Lov coefficients:", ov)
Eov = sp.expand(sum(c * p[k] for k, c in ov.items()))
Li = [sp.expand(sp.diff(Eov, A[i])) for i in range(4)]
ok("Lov has no a0", Li[0] == 0)
rP = sp.factor(sp.cancel(sum(Li[i]*psiN[i] for i in range(4)) / E["Pya"]))
print("-- sum L_i psiN_i / Py =", rP)
ok("ratio polynomial in n", sp.denom(sp.together(rP)) == 1 and rP.free_symbols <= {nn})
terms = [f"144 * (({lean(F)}) * hov)"] + [f"-(144 * ({lean(c)})) * hc{k}" for k, c in ov.items()] \
    + [f"-({lean(Li[i])}) * hpsi{i}" for i in range(1, 4)]
V["PY_C"] = rP
V["PY_LC"] = " + ".join(terms)
# hpsi_i : 144 a_i = f psiN_i ; check
goal = f * rP * E["Pya"]
comb = 144 * (Eov) - sum(Li[i] * (144*A[i] - f*psiN[i]) for i in range(1, 4))
ok("PY combination", sp.expand(goal - comb) == 0)

# ---- G2 rows ----
gco = coeffs((t - y) * h)
print("Lg coefficients:", gco)
for row, shifts, U in (("R2", (1, 2), "R2U"), ("R3", (2, 3), "R3U")):
    for idx, s in enumerate(shifts):
        N = nn + s; D2 = 4
        Fs = Ffac(N, D2, s) * f
        ps = {k: p_clear(N, k, D2) for k in range(5)}
        Eg = sp.expand(sum(c * ps[k] for k, c in gco.items()))
        tgt = sp.expand((1 - y) * E[f"{U}{idx}"] - E[f"{U}{idx+1}"])
        r = sp.factor(sp.cancel(tgt / Eg))
        print(f"-- {row} eq{idx}: target/Eg = {r}")
        num_, den_ = sp.fraction(sp.together(r))
        ok("ratio in n", r.free_symbols <= {nn})
        # den * tgt = num * Eg
        terms = [f"({lean(num_)}) * (({lean(Fs)}) * h{s})"] + [f"-({lean(sp.expand(num_*c))}) * hc{k}" for k, c in gco.items()]
        ok("den 1", den_ == 1)
        V[f"{row}_{idx}_LC"] = " + ".join(terms)
    U0, U1, U2 = (E[f"{U}{k}"] for k in range(3))
    rT = sp.factor(sp.cancel((U0*U2 - U1**2) / E[f"{row}Th"]))
    print(f"-- {row} Th ratio = {rT}")
    W = U0 - U1
    rV = sp.factor(sp.cancel(sum(psiN[i]*W**i*U0**(3-i) for i in range(4)) / E[f"{row}Vpsi"]))
    print(f"-- {row} Vpsi ratio = {rV}")


# ======================= Lean emission =======================
def lnat(e):
    s = sp.sstr(sp.factor(e), order="none").replace("**", "^")
    s = re.sub(r"\bnn\b", "n", s)
    return re.sub(r"\bf\b", "n.factorial", s)
def plean(k):  # p_k = k! prod_{l=k+2}^{8} (n+l)
    return " * ".join([str(sp.factorial(k))] + [f"((n:K) + {l})" for l in range(k + 2, 9)])
def blean(k):
    return f"(2 * ({plean(k+3)}) - 3 * x * ({plean(k+2)}) + x ^ 2 * ({plean(k+1)}))"
for k in range(5):
    ok(f"b{k} text", sp.expand(2*p[k+3] - 3*x*p[k+2] + x**2*p[k+1] - b[k]) == 0)
Fl = lean(F)
UNF = "eval3_cons, eval3_nil, eval2_cons, eval2_nil, eval1_cons, eval1_nil"
def clear(ks, N="n", D=7, name="hc", ind=2):
    sp_ = " " * ind
    hs = " ".join(f"{name}{k}" for k in ks)
    L_ = [f"{sp_}have {name}{k} := Br.catMom_clear (K := K) ({N}) {k} {D} (by norm_num)" for k in ks]
    L_.append(f"{sp_}simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,")
    L_.append(f"{sp_}  Nat.factorial, Nat.succ_eq_add_one] at {hs}")
    L_.append(f"{sp_}norm_num at {hs}")
    return "\n".join(L_)
def nz(c):  # proof of c ≠ 0 for c a K-expression = cast of a positive natural
    return f"(peG_ne_of_cast _ ({lnat(c)}) (by positivity) (by push_cast; ring))"
P = {}
L_ = ["  simp only [MomNorm] at hM"]
L_ += [f"  have hj{j} := hM {j} (by norm_num) (by norm_num)" for j in range(1, 5)]
L_ += ["  rw [Br.LmomA_X_pow_mul_psiA] at hj1 hj2 hj3 hj4",
       "  simp only [Nat.reduceAdd, Nat.reduceSub, pow_zero, pow_one] at hj1 hj2 hj3 hj4",
       clear(range(1, 8)), "  refine ⟨?_, ?_, ?_, ?_⟩"]
for i in range(4):
    c = V[f"PSI{i}_C"]
    L_ += [f"  · have key : ({lean(c)}) * (144 * a{i} - (n.factorial : K) * eval2 (n : K) x psiN{i}) = 0 := by",
           f"      simp only [psiN{i}, {UNF}]",
           f"      push_cast",
           f"      linear_combination {V[f'PSI{i}_LC']}",
           f"    exact sub_eq_zero.mp (peG_cancel {nz(c)} key)"]
P["psi_eq"] = "\n".join(L_)
# G7
c = f * V["PY_C"]
L_ = ["  obtain ⟨_, hpsi1, hpsi2, hpsi3⟩ := hpsi", "  rw [peG_Lov] at hov", clear(range(3, 8)),
      f"  have key : ({lean(c)}) * eval3 (n : K) x y Pya = 0 := by",
      f"    simp only [Pya, psiN1, psiN2, psiN3, {UNF}] at hpsi1 hpsi2 hpsi3 ⊢",
      f"    push_cast at hpsi1 hpsi2 hpsi3 ⊢",
      f"    linear_combination {V['PY_LC']}",
      f"  exact peG_cancel {nz(c)} key"]
P["Py_zero"] = "\n".join(L_)
# G5, G6
def hE(i):
    lhs = f"{blean(i+2)} - (y + c8) * {blean(i+1)} + y * c8 * {blean(i)} = 0"
    lc = f"({Fl}) * hR{i}" + "".join(f" - ({lean(cc)}) * hc{i+k}" for k, cc in R1poly.items())
    return f"  have hE{i} : {lhs} := by\n    linear_combination {lc}"
def r1_head(nr):
    hs = " ".join(f"hR{i}" for i in range(nr))
    L_ = [f"  have hR{i} := hR {i} (by norm_num)" for i in range(nr)]
    L_ += [f"  rw [peG_LR1] at {hs}", f"  simp only [Nat.reduceAdd, zero_add] at {hs}",
           clear(range(1, 5 + nr))]
    L_ += [hE(i) for i in range(nr)]
    return L_
c = V["Q1_C"]
L_ = r1_head(3) + ["  have hd := peG_cramer _ _ _ _ _ y c8 hE0 hE1 hE2",
      f"  have key : ({lean(c)}) * eval2 (n : K) x Q1a = 0 := by",
      f"    simp only [Q1a, {UNF}]", "    push_cast", "    linear_combination hd",
      f"  exact peG_cancel {nz(c)} key"]
P["Q1_zero"] = "\n".join(L_)
c = V["GY_C"]
L_ = r1_head(2) + ["  have hd := peG_gamma _ _ _ _ y c8 hE0 hE1",
      f"  have key : ({lean(c)}) * eval3 (n : K) x y Gya = 0 := by",
      f"    simp only [Gya, {UNF}]", "    push_cast", "    linear_combination hd",
      f"  exact peG_cancel {nz(c)} key"]
P["Gy_zero"] = "\n".join(L_)
# G2
for row, shifts, U in (("R2", (1, 2), "R2U"), ("R3", (2, 3), "R3U")):
    L_ = [f"  rw [peG_Lg] at h{shifts[0]} h{shifts[1]}", "  constructor"]
    for idx, s in enumerate(shifts):
        L_ += [clear(range(1, 5), N=f"n + {s}", D=4, ind=4).replace("    have hc1", "  · have hc1", 1),
               f"    simp only [{U}{idx}, {U}{idx+1}, {UNF}]", "    push_cast",
               f"    linear_combination {V[f'{row}_{idx}_LC']}"]
    P[f"{row}_rel"] = "\n".join(L_)
    Ul = [f"eval2 (n : K) x {U}{k}" for k in range(3)]
    for k in range(3):
        pass
    cT = sp.factor(sp.cancel((E[f"{U}0"]*E[f"{U}2"] - E[f"{U}1"]**2) / E[f"{row}Th"]))
    ok(f"{row}Th exact", sp.expand(cT*E[f"{row}Th"] - (E[f"{U}0"]*E[f"{U}2"] - E[f"{U}1"]**2)) == 0)
    L_ = [f"  have key : ({lean(cT)}) * eval2 (n : K) x {row}Th = 0 := by",
          f"    linear_combination (norm := skip) ({Ul[1]}) * h1 - ({Ul[0]}) * h2",
          f"    simp only [{row}Th, {U}0, {U}1, {U}2, {UNF}]", "    push_cast", "    ring1",
          f"  exact peG_cancel {nz(cT)} key"]
    P[f"{row}_Th"] = "\n".join(L_)
    U0, U1 = E[f"{U}0"], E[f"{U}1"]; W = U0 - U1
    cV = sp.factor(sp.cancel(sum(psiN[i]*W**i*U0**(3-i) for i in range(4)) / E[f"{row}Vpsi"]))
    ok(f"{row}Vpsi exact", sp.expand(cV*E[f"{row}Vpsi"] - sum(psiN[i]*W**i*U0**(3-i) for i in range(4))) == 0)
    # identity check of the combination
    a_ = A; yU = y*U0
    S = [0, 1, W + yU, W**2 + W*yU + yU**2]
    comb = 144*U0**3*sum(a_[i]*y**i for i in range(4)) + 144*sum(a_[i]*U0**(3-i)*S[i] for i in range(1, 4))*((1-y)*U0 - U1) \
        - sum(W**i*U0**(3-i)*(144*a_[i] - f*psiN[i]) for i in range(4))
    ok(f"{row}Vpsi combination", sp.expand(f*cV*E[f"{row}Vpsi"] - comb) == 0)
    u0, u1 = Ul[0], Ul[1]; w = f"({u0} - {u1})"; yu = f"(y * {u0})"
    hcoef = f"144 * (a1 * ({u0}) ^ 2 + a2 * ({u0}) * ({w} + {yu}) + a3 * ({w} ^ 2 + {w} * {yu} + {yu} ^ 2))"
    pc = " - ".join(f"({w} ^ {i} * ({u0}) ^ {3-i}) * p{i}" for i in range(4))
    cc = f * cV
    L_ = [ "  obtain ⟨p0, p1, p2, p3⟩ := hpsi",
          f"  have key : ({lean(cc)}) * eval2 (n : K) x {row}Vpsi = 0 := by",
          f"    linear_combination (norm := skip) 144 * ({u0}) ^ 3 * hy + ({hcoef}) * h1 - {pc}",
          f"    simp only [{row}Vpsi, {U}0, {U}1, psiN0, psiN1, psiN2, psiN3, {UNF}]", "    push_cast", "    ring1",
          f"  exact peG_cancel {nz(cc)} key"]
    P[f"{row}_Vpsi"] = "\n".join(L_)

import json
json.dump(P, open(os.path.join(HERE, "peG_proofs.json"), "w"), indent=1)
print("emitted", list(P))
