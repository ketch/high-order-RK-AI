"""Assemble Sparse.lean proofs from peS_gen.py output (prefix peS_)."""
import sys, re
src, gen, dst = sys.argv[1:4]
S = open(src).read()
G = open(gen).read()
blocks = {}
cur = None
helpers = []
for line in G.split("\n"):
    if line.startswith("-- "):
        cur = line[3:].split(":")[0].strip(); blocks[cur] = []; continue
    if cur is None: helpers.append(line)
    else: blocks[cur].append(line)
def blk(k): return "\n".join(blocks[k]).rstrip() + "\n"

PRE = r'''
/-! ## Helpers (prefix `peS_`): moments as multiples of `catMom n 8` -/

theorem peS_cm (n j k N : ℕ) (h : j + k ≤ N) :
    (catMom (n + j) k : K) = catMom n N * ((k.factorial : K) / (N.factorial : K) *
      ∏ l ∈ Finset.Ico (j + k + 2) (N + 2), ((n : K) + l)) := by
  have hN : (n + N + 1).factorial =
      (n + j + k + 1).factorial * ∏ l ∈ Finset.Ico (j + k + 2) (N + 2), (n + l) := by
    induction N, h using Nat.le_induction with
    | base => simp [Nat.add_assoc]
    | succ N hN ih =>
      rw [Finset.prod_Ico_succ_top (by omega), show n + (N + 1) + 1 = (n + N + 1) + 1 by ring,
        Nat.factorial_succ, ih]
      ring
  have hP : (∏ l ∈ Finset.Ico (j + k + 2) (N + 2), ((n : K) + l)) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr fun l hl => by
      have : 0 < l := by simp at hl; omega
      exact_mod_cast (by omega : n + l ≠ 0)
  have hc : ((n + N + 1).factorial : K) =
      ((n + j + k + 1).factorial : K) * ∏ l ∈ Finset.Ico (j + k + 2) (N + 2), ((n : K) + l) := by
    rw [hN]; push_cast; rfl
  have hf1 : ((n + j + k + 1).factorial : K) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero _
  have hf2 : ((N).factorial : K) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero _
  unfold catMom
  rw [hc]
  field_simp

theorem peS_cm0 (n k N : ℕ) (h : k ≤ N) :
    (catMom n k : K) = catMom n N * ((k.factorial : K) / (N.factorial : K) *
      ∏ l ∈ Finset.Ico (k + 2) (N + 2), ((n : K) + l)) := by
  simpa using peS_cm (K := K) n 0 k N (by omega)

theorem peS_Ladd (N : ℕ) (p q : K[X]) : LmomA N (p + q) = LmomA N p + LmomA N q :=
  map_add _ _ _

theorem peS_W (n : ℕ) : (catMom n 8 : K) ≠ 0 := by
  unfold catMom
  exact div_ne_zero (by exact_mod_cast Nat.factorial_ne_zero _)
    (by exact_mod_cast Nat.factorial_ne_zero _)

'''
anchor = "variable [CharZero K]\n"
i = S.index(anchor) + len(anchor)
S = S[:i] + PRE + "\n".join(helpers).rstrip() + "\n" + S[i:]

def rep(name, body):
    global S
    k = S.index("theorem " + name + " ")
    j = S.index("  sorry\n", k)
    S = S[:j] + body.rstrip("\n") + "\n" + S[j + len("  sorry\n"):]

P = {}
P['psi_line_m4'] = '''  obtain ⟨e0, e1, e2⟩ := peS_rel_m4 n x a0 a1 a2 a3 hM
  unfold cub1
  linear_combination e0 + t * e1 + t ^ 2 * e2'''
P['psi_line_m1'] = P['psi_line_m4'].replace('m4', 'm1').replace('cub1', 'cub2')
def a3ne(f, L, Ln, hm):
    return f"""  intro h3
  have hl : {L} ≠ 0 := by
    exact_mod_cast (show ({Ln} : ℕ) ≠ 0 by positivity)
  obtain ⟨e0, e1, e2⟩ := peS_rel_{f} n x a0 a1 a2 a3 hM
  have h4 := {hm}
  subst h3
  have z0 : a0 = 0 := (mul_eq_zero.1 (show {L} * a0 = 0 by linear_combination -e0)).resolve_left hl
  have z1 : a1 = 0 := (mul_eq_zero.1 (show {L} * a1 = 0 by linear_combination -e1)).resolve_left hl
  have z2 : a2 = 0 := (mul_eq_zero.1 (show {L} * a2 = 0 by linear_combination -e2)).resolve_left hl
  subst z0 z1 z2
  simp [psiA] at h4"""
P['a3_ne_m4'] = a3ne('m4', "(((n : K) + 5) * ((n : K) + 6) * ((n : K) + 7))", "(n + 5) * (n + 6) * (n + 7)", "hM.2.2.2")
P['a3_ne_m1'] = a3ne('m1', "(((n : K) + 6) * ((n : K) + 7) * ((n : K) + 8))", "(n + 6) * (n + 7) * (n + 8)", "hM.1")
P['y_root_m4'] = '''  have ha3 := a3_ne_m4 n x a0 a1 a2 a3 hM
  have hl := psi_line_m4 n x a0 a1 a2 a3 hM y
  rw [hy, mul_zero] at hl
  have hc : cub1 (n : K) y = 0 := (mul_eq_zero.1 hl.symm).resolve_left ha3
  refine ⟨hc, fun h0 => ?_⟩
  rw [h0, cub1_zero] at hc
  norm_num at hc'''
P['y_root_m1'] = P['y_root_m4'].replace('m4', 'm1').replace('cub1', 'cub2')
P['divdiff'] = '''  have ha0 : a0 = -(a1 * y + a2 * y ^ 2 + a3 * y ^ 3) := by linear_combination hy
  subst ha0
  have key : (X ^ d * qdivA a1 a2 a3 y * (C F0 + C F1 * X + C F2 * X ^ 2 + C F3 * X ^ 3) : K[X]) =
      C (F0 + F1 * y + F2 * y ^ 2 + F3 * y ^ 3) * (X ^ d * qdivA a1 a2 a3 y) +
      C (F1 + F2 * y + F3 * y ^ 2) *
        (X ^ (d + 0) * psiA (-(a1 * y + a2 * y ^ 2 + a3 * y ^ 3)) a1 a2 a3) +
      C (F2 + F3 * y) * (X ^ (d + 1) * psiA (-(a1 * y + a2 * y ^ 2 + a3 * y ^ 3)) a1 a2 a3) +
      C F3 * (X ^ (d + 2) * psiA (-(a1 * y + a2 * y ^ 2 + a3 * y ^ 3)) a1 a2 a3) := by
    simp only [qdivA, psiA, map_add, map_mul, map_neg, map_pow]; ring
  rw [key, map_add, map_add, map_add, LmomA_C_mul, LmomA_C_mul, LmomA_C_mul, LmomA_C_mul,
    horth 0 (by norm_num), horth 1 (by norm_num), horth 2 (by norm_num)]
  ring'''
P['qmass_ne'] = '''  intro hQ
  have h0 := divdiff n d a0 a1 a2 a3 y 1 0 0 0 horth hy
  have h1 := divdiff n d a0 a1 a2 a3 y 0 1 0 0 horth hy
  have h2 := divdiff n d a0 a1 a2 a3 y 0 0 1 0 horth hy
  rw [hQ, mul_zero] at h0 h1 h2
  rw [show (X ^ d * qdivA a1 a2 a3 y * (C 1 + C 0 * X + C 0 * X ^ 2 + C 0 * X ^ 3) : K[X]) =
      C (a1 + a2 * y + a3 * y ^ 2) * X ^ (0 + 0 + d) + C (a2 + a3 * y) * X ^ (1 + 0 + d) +
        C a3 * X ^ (2 + 0 + d) by simp only [qdivA, map_zero, map_one]; ring] at h0
  rw [show (X ^ d * qdivA a1 a2 a3 y * (C 0 + C 1 * X + C 0 * X ^ 2 + C 0 * X ^ 3) : K[X]) =
      C (a1 + a2 * y + a3 * y ^ 2) * X ^ (0 + 1 + d) + C (a2 + a3 * y) * X ^ (1 + 1 + d) +
        C a3 * X ^ (2 + 1 + d) by simp only [qdivA, map_zero, map_one]; ring] at h1
  rw [show (X ^ d * qdivA a1 a2 a3 y * (C 0 + C 0 * X + C 1 * X ^ 2 + C 0 * X ^ 3) : K[X]) =
      C (a1 + a2 * y + a3 * y ^ 2) * X ^ (0 + 2 + d) + C (a2 + a3 * y) * X ^ (1 + 2 + d) +
        C a3 * X ^ (2 + 2 + d) by simp only [qdivA, map_zero, map_one]; ring] at h2
  simp only [peS_Ladd, LmomA_C_mul_X_pow] at h0 h1 h2
  have hα := RK.hank_vecMul_injective (K := K) d n 3 ![a1 + a2 * y + a3 * y ^ 2, a2 + a3 * y, a3]
    (fun j => by
      fin_cases j
      · simpa [Fin.sum_univ_three] using h0
      · simpa [Fin.sum_univ_three] using h1
      · simpa [Fin.sum_univ_three] using h2)
  exact ha3 (by simpa using congrFun hα 2)'''
P['ratio_m4'] = '''  have ha3 := a3_ne_m4 n x a0 a1 a2 a3 hM
  have horth : ∀ j < 3, LmomA n (X ^ (1 + j) * psiA a0 a1 a2 a3) = 0 := by
    obtain ⟨h1, h2, h3, -⟩ := hM
    intro j hj
    interval_cases j
    · simpa using h1
    · simpa using h2
    · simpa using h3
  have hQ := qmass_ne n 1 a0 a1 a2 a3 y horth hy ha3
  rw [show (qdivA a1 a2 a3 y * hJ2Fam x .m4 : K[X]) = X ^ 1 * qdivA a1 a2 a3 y *
      (C 0 + C 0 * X + C (-(x / 6)) * X ^ 2 + C (1 / 12) * X ^ 3) by
    simp only [hJ2Fam, map_zero, map_neg]; ring,
    divdiff n 1 a0 a1 a2 a3 y _ _ _ _ horth hy] at hov
  have hF := (mul_eq_zero.1 hov).resolve_right hQ
  have hy0 := (y_root_m4 n x y a0 a1 a2 a3 hM hy).2
  have h2 : y ^ 2 * (y - 2 * x) = 0 := by linear_combination 12 * hF
  have h3 := (mul_eq_zero.1 h2).resolve_left (pow_ne_zero 2 hy0)
  linear_combination h3'''
P['ratio_m1'] = '''  have ha3 := a3_ne_m1 n x a0 a1 a2 a3 hM
  have horth : ∀ j < 3, LmomA n (X ^ (2 + j) * psiA a0 a1 a2 a3) = 0 := by
    obtain ⟨-, h2, h3, h4⟩ := hM
    intro j hj
    interval_cases j
    · simpa using h2
    · simpa using h3
    · simpa using h4
  have hQ := qmass_ne n 2 a0 a1 a2 a3 y horth hy ha3
  rw [show (qdivA a1 a2 a3 y * hJ2Fam x .m1 : K[X]) = X ^ 2 * qdivA a1 a2 a3 y *
      (C 0 + C 0 * X + C (-(x / 12)) * X ^ 2 + C (1 / 20) * X ^ 3) by
    simp only [hJ2Fam, map_zero, map_neg]; ring,
    divdiff n 2 a0 a1 a2 a3 y _ _ _ _ horth hy] at hov
  have hF := (mul_eq_zero.1 hov).resolve_right hQ
  have hy0 := (y_root_m1 n x y a0 a1 a2 a3 hM hy).2
  have h2 : y ^ 2 * (3 * y - 5 * x) = 0 := by linear_combination 60 * hF
  have h3 := (mul_eq_zero.1 h2).resolve_left (pow_ne_zero 2 hy0)
  linear_combination h3'''
P['orth_root_m4'] = blk('orth_root_m4')
P['orth_root_m1'] = blk('orth_root_m1')
P['cub1_two_roots'] = '''  unfold cub1 at h1 h2
  have key : (192 : K) * (17 * (n : K) ^ 3 - 56 * (n : K) ^ 2 - 619 * (n : K) - 942) = 0 := by
    generalize (n : K) = m at h1 h2 ⊢
''' + blk('cub1_two_roots') + '''  exact RK.Cert.fK_ne n ((mul_eq_zero.1 key).resolve_left (by norm_num))'''
P['cub2_two_roots'] = '''  unfold cub2 at h1 h2
  have key : (960 : K) * (1019 * (n : K) ^ 3 + 1387 * (n : K) ^ 2 - 13031 * (n : K) - 25663) = 0 := by
    generalize (n : K) = m at h1 h2 ⊢
''' + blk('cub2_two_roots') + '''  exact RK.Cert.eK_ne n ((mul_eq_zero.1 key).resolve_left (by norm_num))'''
P['R23_m4'] = blk('R23_m4')
P['R23_m1'] = blk('R23_m1')
for k, v in P.items():
    rep(k, v)
assert "sorry" not in S
open(dst, "w").write(S)
