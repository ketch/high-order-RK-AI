> **Attribution (2026-12-17):** the order-5 tableau (`erk5`, `rk5`) is the member gamma = 1/4, sigma = 1/32 of the 6-stage order-5 family of J. D. Lawson (SIAM J. Numer. Anal. 3 (1966) 593–597), as given by Ruuth and Spiteri (SIAM J. Numer. Anal. 42 (2004), eq. (2.4)); `erk5` in `figures/structure/rkstruct.py`. Found and checked entry by entry in exact arithmetic by the realization supervisor; relabeling approved by the user. Lawson's paper itself is not in `literature/`.

> **Note (2026-12-17, supervisor):** after this check the order-5 names were changed: `butcher5A/b`, `butcher5*` and `CertButcher5.lean` below are now `erk5A/b`, `erk5*` and `CertErk5.lean` (same entries; the tableau is `erk5` of `figures/structure/rkstruct.py`, attribution not checked against a primary source). `attain/check_spec_entries.py` was updated to the new names and reruns with "compared 320 Spec entries; ALL OK".

# Check: attainment round 1 (statements, tableau entries, checker interface, bridges)

Date: 2026-12-17. Independent statement check following `brief_attcheck1.md`. I wrote no proofs for the project.
Labels: [P] proved by hand here (an argument, not Lean), [L] Lean, compiled (scratch copy on the workstation),
[X] exact computation (Python, Fractions), [Q] quoted (location given), [H] judgment.

Files read: `ATTAIN_PLAN.md`, `CHECK-attain-def.md`, `att_blueprint.md`, `RKShort/Attain/{Spec,Cert,Arith,Main}.lean`,
`RKShort/Attain/Cert*.lean`, `attain/gen_cert.py`, `attain/mk_rkstruct_inputs.py`, `figures/structure/rkstruct.py`
(`_classical`), `data/rk79_F4_order7.txt`, `RKShort/Count.lean` (`classical_stages_567`), `RKShort/Eight.lean`
(`classical_eight`), `RKBound/Matrix.lean` (`MHasOrder`, `StrictLower`, `MHasOrder.mCaterpillarOrder`).

Script: `lean/notes/short/attain/check_spec_entries.py` (mine; run from the project root with
`python3 -I lean/notes/short/attain/check_spec_entries.py [UPSTREAM_TABLEAUX_JSON]`, about 1 s; exit 0 = all agree).

**Overall verdict.** No problem found in the statements, the entries, the checker interface or the bridges. The only
`sorry` left in the dependency cone of `least5` … `least8` is the body of `check_sound` [L]; `checkLower_sound` has
been proved since the blueprint was written (the blueprint's table still lists both as [S]). Two remarks, neither an
error: (i) the attribution of `butcher5` (item 1); (ii) the blueprint table is stale on `checkLower_sound`.

## Item 1. Tableau entries

**Verdict: all 320 entries (A including zeros and the upper triangle, and b) agree exactly with the sources; sizes
agree.** [X]

My own parser reads the Lean literals of `Spec.lean` (`!![…; …]`, `![…]`, natural literals, `+ - * /`, unary `-`,
`Real.sqrt 21`, Lean precedences) into exact elements u + v√21 (Fractions), and checks the shape against the declared
types `Matrix (Fin n) (Fin n) ℝ` / `Fin n → ℝ`. Comparisons, entry by entry:

| Lean | source compared with | result |
|---|---|---|
| `butcher5A/b` (6×6) | `rkstruct._classical("erk5")`, called directly (Fractions), rows padded with zeros | equal [X] |
| `butcher6A/b` (7×7) | `_classical("erk6")`; and a hand transcription of Butcher (1964), J. Austral. Math. Soc. 4, 179–194, p. 192, first array | equal to both [X], [Q] |
| `rk79F4A/b` (9×9) | `data/rk79_F4_order7.txt` (own parser; missing entries 0; no duplicate keys); and the upstream `examples/tableaux.json`, entry `F4_example`, from a git clone of Shonanu/rk79-structure at commit ef605e6a (in another session's scratch space; read only), whose `c` equals the row sums | equal to both [X] |
| `cooperVerner8A/b` (11×11) | (a) the source text of `_classical` executed with `w` replaced by an exact symbolic √21 (my class, not sympy); (b) every value from (a), evaluated at the module's own rational stand-in w0 = isqrt(21·4^1000)/2^1000, equals the module's Fraction exactly; (c) a hand transcription of the tableau printed in Butcher (2016), *Numerical Methods for ODEs*, 3rd ed., p. 210, whose printed nodes c equal the row sums | equal to all three [X], [Q] |

Positive control of the comparison: changing `5/49` to `5/48` in a copy of `Spec.lean` (entry a₄₃ of Cooper–Verner)
is reported as the single mismatch (4, 3) [X].

The certificate tableaux of `Cert{Butcher5,Butcher6,Rk79F4,CooperVerner8}.lean` (parsed from the `qp`/`qm` literals)
also equal the `Spec.lean` entries, with s and p as stated [X] (the Lean bridges prove this too, see item 4).

**Order sanity (stronger than asked):** with my own enumeration of rooted trees (counts 1, 1, 2, 4, 9, 20, 48, 115,
286 = OEIS A000081) and exact arithmetic, each Spec tableau satisfies **every** rooted-tree condition through its
order p, and fails at p + 1 (butcher5: 14 of 20 trees of order 6 fail; butcher6: 48 of 48; rk79F4: 115 of 115;
cooperVerner8: 282 of 286) [X]. All four are strictly lower triangular, Σb = 1, and c = A𝟙 are the usual nodes
(Butcher 5: 0, 1/4, 1/4, 1/2, 3/4, 1; Butcher 6: 0, 1/3, 2/3, 1/3, 1/2, 1/2, 1; Cooper–Verner: 0, 1/2, 1/2,
(7±√21)/14 …, 1 as printed) [X].

**Remark on attribution (not an error).** The `butcher5` tableau (rows 4–6: `0, -1/2, 1`; `3/16, 0, 0, 9/16`;
`-3/7, 2/7, 12/7, -12/7, 8/7`) is *not* the order-5 example printed in Butcher (2016), (236a) and Sec. 325, p. 205
(rows `0, 0, 1/2`; `3/16, -3/8, 3/8, 9/16`; `-3/7, 8/7, 6/7, -12/7, 8/7`; same c and b) [Q]. Both have order 5; the
one in `Spec.lean` is the one commonly called "Butcher's fifth-order method" in textbooks [H], but I found no primary
source for it in `literature/` (Butcher 1964, `on-runge-kutta-processes-of-high-order.pdf`, prints order-6 arrays on
p. 192; a text search finds no order-5 array). The docstring cites `rkstruct.py`, which is accurate. If a primary
citation is wanted, either find one or switch to the (236a) tableau. The theorem `least5` is unaffected.

## Item 2. Targets

**Verdict: correct.** [L] (`#print` in the scratch copy) and by reading:

- `RealStages p = {s | ∃ (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ), RK.StrictLower M ∧ RK.MHasOrder M b p}`,
  exactly the set in `ATTAIN_PLAN.md`. `StrictLower M := ∀ i j, i ≤ j → M i j = 0`; `MHasOrder` quantifies over all
  rooted trees with `order ≤ p` (reviewed in `CHECK-attain-def.md`).
- `OrderStatement p M b = StrictLower M ∧ MHasOrder M b p`, over ℝ.
- `Least5Statement` … `Least8Statement` = `IsLeast (RealStages p) n` with (p, n) = (5, 6), (6, 7), (7, 9), (8, 11)
  (`#print Least7Statement` gives `IsLeast (RealStages 7) 9`).
- `…Statement` (per tableau) use the right p: butcher5 ↦ 5, butcher6 ↦ 6, rk79F4 ↦ 7, cooperVerner8 ↦ 8.

## Item 3. Checker interface (`Cert.lean`)

**Verdict: `check_sound` is true as stated [P]; `checkLower_sound` is true and now proved [L]. `check` tests
every condition the span-closure argument needs; I found no hypothesis of the proof that `check` does not test.**

Model: V = (Fin s → K) × (coefficients of x⁰ … x^{p−1}); E(v, f) = (Mv, ∫₀ f truncated), M((v, f), (w, h)) =
(v∘w, fh mod x^p), l(v, f) = b·v − ∫₀¹ f; tree vector J(t) = (Φ(t), (|t|/γ(t)) x^{|t|−1}), grade |t| − 1.

Checked against the code, line by line:

- **Formulas.** `integ` = `[0, f₀/1, …, f_{p−2}/(p−1)]` (length kept); `linAux 0` = Σ f_k/(k+1) = ∫₀¹;
  `pmul` (Horner, length of the second factor) = truncated product, commutative after evaluation; `vmul` entrywise;
  `matVec` reads `A` as a list of rows, the same orientation as `Cert.mat` (`(A.getD i []).getD j`, row i =
  stage i), so the tested tableau and the concluded tableau are the same matrix. J(leaf) = (𝟙, 1) = `leafB`.
  J([t]) = E J(t) (|t| ≤ p − 1); J(node(t :: ts)) = M(J([t]), J(node ts)) with total order ≤ p, which matches
  `mEwL M (t :: ts) = (M *ᵥ mEw M t) * mEwL M ts` and γ, |t| (e([t]) = 1/γ(t), e(node ts) = 1/∏γ(tⱼ), product
  = |T|/γ(T)); l(J t) = b·Φ(t) − 1/γ(t) [P]. Truncation at x^p is harmless: all tree vectors used have degree
  ≤ p − 1, and E, M are linear/bilinear on the truncated space [P].
- **Leaf:** prepended by `basis`; `lval` tested on it (order 1); E(leaf) tested when 2 ≤ p. Products with the leaf
  are not tested and need not be: (𝟙, 1) is the identity for M on the truncated space [P].
- **Extensions:** every basis vector e with gr e + 2 ≤ p, target span of grade ≤ gr e + 1: covers all trees [t]
  with |[t]| ≤ p (gr t ≤ p − 2) [P].
- **Products:** `prodOK` tests all pairs of `B` (leaf excluded) with e before or equal to f, **including e = f**
  (`(e :: es).all`), when gr e + gr f + 1 ≤ p, target grade ≤ gr e + gr f. In the closure step for node(t :: ts)
  (grades g₁, g₂ ≥ 1, g₁ + g₂ ≤ p − 1) every pair of basis vectors met in the expansions has gr e + gr f ≤ g₁ + g₂,
  so it is tested; pairs in the other order follow from commutativity of M [P].
- **Grades:** stored grades ≥ 1 (`shapeOK`); the closure uses S_g = span{basis vectors of grade ≤ g}, a fixed set,
  so the filter `grade ≤ g` (which may include later vectors and the vector itself) causes no circularity [P].
- **Span test:** `reduce` subtracts `c • e` with c = the current entry at `e.piv`, skipping when c tests zero; for
  any choice of pivots, ψ(w) = Σ c_e ψ(e) + ψ(reduce w), so "reduces to zero" ⇒ ψ(w) ∈ span (needs only
  `map_isZero`, `map_sub`, `map_mul`) [P]. Pivots and echelon form are irrelevant to soundness, as the blueprint says.
- **Lengths:** `shapeOK` forces `A` s × s, `b` of length s, every stored vector of lengths (s, p), and 1 ≤ p (so the
  leaf has lengths (s, p)). All operations then keep lengths s and p (`vaxpy`, `vadd`, `pmul`, `integ`, `matVec`),
  so `getD` defaults never hide entries in the zero tests [P]. This matters: without the length tests a short list
  would make `allZero` vacuous on the missing part.
- **Functional:** `lval` tested on every basis vector (leaf included) [P].
- **Eval:** the conclusion concerns `c.mat ev`, `c.wts ev` for whatever ψ is given; `Arith.Eval` constrains ψ only on
  the operations used, which is all the proof needs. A "wrong" ψ (e.g. θ = −√21) would give a different but equally
  valid tableau; the link to the intended real tableau is the bridge theorems (item 4), which are proved. `CharZero K`
  is in the statement (needed for 1/(k+1) and 1/γ) [P].

The proof plan of the blueprint (steps 0–6) matches this argument; I see no missing hypothesis.

Mirror checks and kernel checks (item 5) agree with this.

## Item 4. Bridges and the final theorems

**Verdict: correct.** [L] unless stated.

- `arith_cooperVerner8 = quad ratArith (qp 21 1) (qp 0 1)` is R[v]/(v² − 21 − 0·v): `quad.mul` computes
  (x₁ + y₁v)(x₂ + y₂v) = (x₁x₂ + d y₁y₂) + (x₁y₂ + y₁x₂ + e y₁y₂)v with d = 21, e = 0 [P]; in the kernel,
  `arith_cooperVerner8.mul (0, 1) (0, 1) = (21, 0)` and `qp 21 1 = 21`, `qp 0 1 = 0`, `qm 3 98 = -3/98` hold by
  `decide +kernel` [L]. `att_evalCV8 = quadEval (ratEval ℝ) (qp 21 1) (qp 0 1) (Real.sqrt 21) att_sqrt21_sq` with
  `att_sqrt21_sq : √21² = 21 + 0·√21`, so ψ(x, y) = x + y√21 with the positive root, the same `Real.sqrt 21` as in
  `Spec.lean`. The generator's `QuadA(QA, 21, 0)` from `var w w^2 - 21` is the same arithmetic.
- `att_mat_*`, `att_wts_*` (all four methods) compile and use only the standard axioms (`propext`,
  `Classical.choice`, `Quot.sound`) [L]. With item 1 this fixes the meaning of each certificate's tableau.
- `least5`, `least6`, `least7` use `(classical_stages_567 hM).1/.2.1/.2.2 h.mCaterpillarOrder`, `least8` uses
  `classical_eight hM h.mCaterpillarOrder`; their statements are 6 ≤ s, 7 ≤ s, 9 ≤ s, 11 ≤ s for real strictly lower
  triangular M with the caterpillar conditions through 5, 6, 7, 8 (`[CharZero K]`, K = ℝ). `classical_stages_567`
  and `classical_eight` use only the standard axioms [L]. `#print axioms least5 … least8` gives the standard axioms
  plus `sorryAx`, and `sorryAx` comes only from `check_sound` (`checkLower_sound`, the bridges, the kernel checks
  `cert_*_check` are sorry-free) [L].
- Build: `lake build RKShort.Attain.Main` of the current `RKShort/Attain/` files in a scratch copy succeeds; the only
  warning is the `sorry` of `check_sound` (Cert.lean line 210) [L].

## Item 5. Non-vacuity and negative controls

**Verdict: the certificates are not vacuous; perturbations are rejected.**

- Python, with the mirror checker `gen_cert.check` (imported, not modified) on the certificates parsed from the Lean
  files: each unchanged certificate passes (E/M checks 6/8, 9/15, 12/27, 15/42) [X]. For every single entry of the
  strictly lower part of A and every entry of b, perturbed by +1/1000 one at a time (21, 28, 45, 66 cases), the
  check fails in **all** cases; the script would also have verified, for any case that passed, that all order
  conditions still hold (none passed) [X]. An upper-triangle perturbation makes `check_lower` fail; the same basis
  with p + 1 (polynomial parts padded) fails `check` [X].
- Lean kernel (`decide +kernel`, scratch file, not kept) [L]: `check … = false` for Butcher 5 with a₆₂ = 2/7 + 1/1000;
  for Cooper–Verner with a₈₂ = 1/1000 (a zero entry made nonzero); for Cooper–Verner with b₈ = 49/180 + √21/1000;
  `checkLower … = false` for Butcher 6 with a₁₇ = 1/1000. (The blueprint reports further Lean negative controls on
  the order-5 certificate.)

## Paper access

No paywalled paper was needed. For a primary citation of the `butcher5` tableau (item 1 remark) I could not find
one in `literature/`.
