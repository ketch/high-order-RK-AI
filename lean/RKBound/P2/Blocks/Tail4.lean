import RKBound.P2.Blocks.TailSetup

/-!
# Phase II, part b: `lem:T4` (proof.tex §5.6, `eq:rec4`)

Blueprint: `notes/p2b_blocks_tails_blueprint.md` §4.3 (T4a–T4e), with interface fixes
* 19 (E5): T4(e) is dropped; T4(d′) is `H3 = 0 → H2 = 0` with no condition on `a_{s,s-1}`
  (proof: if `a_{s,s-1} ≠ 0`, the old T4(d); if `a_{s,s-1} = 0` and `H2 ≠ 0`, the old T4(e) gives
  `c_e = c_{e+1} = 1`, so `ACv = Av` on the tail and eq:pairC gives `(n+2) H2 = 0`);
* 14: T4(b) returns the orthogonality `∀ i < 3, Lmom n (X^i (X - c_e) h) = 0` (`orth_of_rec4`);
* 13: the wrapper `T4_poly` in the callers' form (`Cat`, `IsRight`, `H j = Lmom (n+j) h`).

0-based: the tail is `e, e+1, e+2, e+3`, `s = e+4`; proof.tex's `c_{s-3}, c_{s-2}` are
`nodes a e, nodes a (e+1)`. Helper lemmas added by proof agents must carry the prefix `t4_`.
-/

open Finset BigOperators Polynomial

noncomputable section

namespace RK

variable {K : Type*} [Field K]

section TailLevel

variable [CharZero K] {a : Tab K} {b d v : Vec K} {n e J : ℕ} {H : ℕ → K}

/-- **T4(a)**: `H3 ≠ 0` gives nonzero subdiagonal path, `Cv = c_e v + θ Av` on the tail, and
`eq:rec4`. -/
theorem tail4_a (hT : TailData a b d v n (e + 4) J H) (hJ : 3 ≤ J) (hv : ∀ i < e, v i = 0)
    (hds : d (e + 3) ≠ 0) (hbs : b (e + 3) ≠ 0) (hcs : nodes a (e + 3) ≠ 1) (h3 : H 3 ≠ 0) :
    a (e + 3) (e + 2) * a (e + 2) (e + 1) * a (e + 1) e * v e ≠ 0 ∧
    ∃ θ : K, (∀ i < e + 4, mulC a v i = nodes a e * v i + θ * mulA a v i) ∧
      ∀ j ≤ 2, (1 - nodes a e) * H j = (θ + (n : K) + (j : K) + 1) * H (j + 1) := by
  sorry

/-- **T4(b)**: `H2 H3 ≠ 0` gives `c_e = c_{e+1}`, `Cv = c_e v` on the tail and
`(1 - c_e) H_j = (n+j+1) H_{j+1}`, `j ≤ 2`. -/
theorem tail4_b (hT : TailData a b d v n (e + 4) J H) (hJ : 3 ≤ J) (hv : ∀ i < e, v i = 0)
    (hds : d (e + 3) ≠ 0) (hbs : b (e + 3) ≠ 0) (hcs : nodes a (e + 3) ≠ 1)
    (h2 : H 2 ≠ 0) (h3 : H 3 ≠ 0) :
    nodes a e = nodes a (e + 1) ∧ (∀ i < e + 4, mulC a v i = nodes a e * v i) ∧
      ∀ j ≤ 2, (1 - nodes a e) * H j = ((n : K) + (j : K) + 1) * H (j + 1) := by
  sorry

/-- **T4(c)**: `H3 ≠ 0`, `H2 = 0` ⇒ `H1 = 0`. -/
theorem tail4_c (hT : TailData a b d v n (e + 4) J H) (hJ : 3 ≤ J) (hv : ∀ i < e, v i = 0)
    (hds : d (e + 3) ≠ 0) (hbs : b (e + 3) ≠ 0) (hcs : nodes a (e + 3) ≠ 1)
    (h3 : H 3 ≠ 0) (h2 : H 2 = 0) : H 1 = 0 := by
  sorry

/-- **T4(d′)** (E5): `H3 = 0` ⇒ `H2 = 0`. -/
theorem tail4_d (hT : TailData a b d v n (e + 4) J H) (hJ : 3 ≤ J) (hv : ∀ i < e, v i = 0)
    (hds : d (e + 3) ≠ 0) (hbs : b (e + 3) ≠ 0) (hcs : nodes a (e + 3) ≠ 1)
    (h3 : H 3 = 0) : H 2 = 0 := by
  sorry

end TailLevel

/-- **Fix 14.** The recurrence `(1-c) L_{n+j} h = (n+j+1) L_{n+j+1} h`, `j ≤ 2`, is the
orthogonality of `(t - c) h` to `1, t, t²` against `(1-t)^n`. -/
theorem orth_of_rec4 [CharZero K] (n : ℕ) (c : K) (h : K[X])
    (hrec : ∀ j ≤ 2, (1 - c) * Lmom (n + j) h = ((n : K) + (j : K) + 1) * Lmom (n + (j + 1)) h) :
    ∀ i < 3, Lmom n (X ^ i * (X - C c) * h) = 0 := by
  sorry

/-- **`lem:T4`** in the callers' form (fixes 13, 14, 19): (b), (c), (d′) with `H j = Lmom (n+j) h`. -/
theorem T4_poly [CharZero K] {n p s k e : ℕ} {a : Tab K} {b v : Vec K} {h : K[X]}
    (hG : Cat n p s a b) (hb : b (s - 1) ≠ 0) (hc : nodes a (s - 1) ≠ 1) (hR : IsRight a k v h)
    (hv : ∀ i < e, v i = 0) (hs : e + 4 = s) (hk : k + 5 ≤ p) :
    (Lmom (n + 2) h ≠ 0 → Lmom (n + 3) h ≠ 0 →
      nodes a e = nodes a (e + 1) ∧ ∀ i < 3, Lmom n (X ^ i * (X - C (nodes a e)) * h) = 0) ∧
    (Lmom (n + 3) h ≠ 0 → Lmom (n + 2) h = 0 → Lmom (n + 1) h = 0) ∧
    (Lmom (n + 3) h = 0 → Lmom (n + 2) h = 0) := by
  subst hs
  have hT := tailData_of_cat hG hR (by omega)
  have hJ : 3 ≤ p - 2 - k := by omega
  have hb' : b (e + 3) ≠ 0 := hb
  have hc' : nodes a (e + 3) ≠ 1 := hc
  have hd' : defect a (e + 4) n b (e + 3) ≠ 0 := defect_last_ne n hb hc
  refine ⟨fun h2 h3 => ?_, fun h3 h2 => tail4_c hT hJ hv hd' hb' hc' h3 h2,
    fun h3 => tail4_d hT hJ hv hd' hb' hc' h3⟩
  obtain ⟨hce, -, hrec⟩ := tail4_b hT hJ hv hd' hb' hc' h2 h3
  exact ⟨hce, orth_of_rec4 n (nodes a e) h hrec⟩

end RK
