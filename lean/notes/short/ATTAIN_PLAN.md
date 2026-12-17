# Attainment of the lower bounds of short_proofs.tex in Lean: plan

Started 2026-12-17, on the user's decision ("Prove attainment"), relayed by the realization supervisor.

## Goal

For p = 5, 6, 7, 8, 9, 10 the bounds of `RKShort` (6, 7, 9, 11, 13, 15 stages) equal the fewest known stages. For each such p,
prove in Lean that an explicit tableau with exactly the entries of a source in the repository satisfies **every rooted-tree
order condition** through order p (`RK.MHasOrder`, all rooted trees, not only caterpillars), and combine it with the matching
lower bound:

```
IsLeast {s | ∃ (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ), RK.StrictLower M ∧ RK.MHasOrder M b p} n
```

for (p, n) = (5, 6), (6, 7), (7, 9), (8, 11), (9, 13), (10, 15). The lower-bound half uses `RK.MHasOrder.mCaterpillarOrder`
(`RKBound/Matrix.lean`) and the classical theorems of `RKShort` (`classical_stages_567`, `classical_eight`,
`classical_nine`, `classical_ten`). Out of scope: p ≥ 11 (the bounds are below the best known stage counts).

## The full-order definition

`RK.MHasOrder M b p` (`RKBound/Matrix.lean`): for every rooted tree `t` (`RK.RTree`, children as a list) with at most `p`
vertices, `b ⬝ᵥ Φ(t) = 1/γ(t)`, where `Φ(leaf) = 𝟙` and `Φ(node [t₁, …, t_k])ᵢ = ∏ⱼ (M Φ(tⱼ))ᵢ`. These are the conditions of
the autonomous form (c = M𝟙 is never read). An independent review against Butcher's definition runs before any proof
(`CHECK-attain-def.md`).

## Sources (checked exactly with `realization/checks/tools/spancheck/spancheck.py FILE P`, no prime)

| p | s | source | field | spancheck (order p / order p+1) |
|---|---|---|---|---|
| 5 | 6 | the member gamma = 1/4, sigma = 1/32 of the 6-stage order-5 family of J. D. Lawson (SIAM J. Numer. Anal. 3 (1966) 593–597), as given by Ruuth and Spiteri (SIAM J. Numer. Anal. 42 (2004), eq. (2.4)); `erk5` in `figures/structure/rkstruct.py` | ℚ | all hold / fails at 6 [X] |
| 6 | 7 | Butcher, `rkstruct.py` `_classical("erk6")` | ℚ | all hold / fails at 7 [X] |
| 7 | 9 | F4 of Shonanu/rk79-structure (commit ef605e6a, Apache-2.0), `data/rk79_F4_order7.txt` (user approved the copy, 2026-12-17) | ℚ | all hold (40 candidates, 14 retained) / fails at 8 [X] |
| 8 | 11 | Cooper–Verner, `rkstruct.py` `_classical` (default branch, lines 121–125) | ℚ(√21) | all hold / fails at 9 [X] |
| 9 | 13 | Moenius, `data/moenius13_order9_tower.json` | tower: degree 8, then degree 2 (numbers of 100–800 digits) | all hold (82 candidates, 20 retained, 14.5 s) [X] |
| 10 | 15 | Stepanov, `data/stepanov15_order10.txt` | tower ℚ(√3)(√7)(α), degree 8, small integers | all hold / fails at 11 (109 candidates, 23 retained, 0.08 s) [X] |

Inputs and converters: `lean/notes/short/attain/` (`mk_rkstruct_inputs.py` transcribes `_classical` by evaluating its
source text with a symbol for √21; `conv_stepanov.py` writes Stepanov's basis (1, √3, √7, √21, α, β, √7α, √7β; Stepanov
2025, Sec. 5, and `rkstruct.py` `read_file`) in the tower r3² = 3, r7² = 7, al² = (7 + 2 r7)/21, with
β = r3 r7 al (7 − 2 r7)/21 (= √21/(21α); checked numerically to 50 digits) and checks c = A𝟙 to 50 digits). The Moenius
input is `spancheck/inputs/moenius_s13_p9_tower.txt`, regenerated from the JSON by `convert/moenius_tower.py` (same md5).

**Order 7.** No exact 9-stage order-7 tableau was found in the repository or in `literature/`: Butcher 1964 has order 6
only; Hairer–Nørsett–Wanner I (II.5) and Butcher 2016 (Sec. 327) describe the construction but print no tableau; Khashin's
preprint prints decimal tableaux. Exact rational (7,9) methods exist in the external repository Shonanu/rk79-structure
(Apache-2.0; reviewed in `realization/external_reviews/rk79_structure/`, spancheck pass at 7 there), not copied into this
repository. The user approved copying F4 (option (a)); stored as `data/rk79_F4_order7.txt` with the license text in
`data/rk79_F4_LICENSE.txt` (converter `attain/conv_rk79.py`; the source has no NOTICE file).

## Method of proof: a checked span-closure certificate

Enumerating trees is too slow (1205 trees at order 10; planar trees many more). Instead, a Lean version of the span-closure
lemma of `spancheck/NOTES.md` Section 1 (Zhang's idea): with the joint vector J(t) = (Φ(t), e(t) x^{|t|−1}),
e(t) = |t|/γ(t), the operations E (extension) and M (product) satisfy J([t]) = E J(t) and J(t·t') = M(J t, J t'), and the
order condition of t is l(J t) = 0 for a linear functional l. A **certificate** is a list of vectors B with grades, and for
each needed E(r), M(r, q) an explicit linear combination of the vectors of B of lower or equal grade; `l` vanishes on B.
One soundness theorem (proved once in Lean, any commutative computable arithmetic with an evaluation homomorphism into a
field of characteristic 0) turns `check cert = true` into `RK.MHasOrder`. The check is run by the Lean kernel
(`decide +kernel`; no `native_decide`, standard axioms only). Field elements are computable data (ℚ, towers of quadratic
extensions, ℚ[t]/(F)) evaluated at the real root meant.

## Rounds

1. Definition review; checker and soundness statement (skeleton), Python certificate generator, orders 5 and 6 (and 7 if a
   source is approved), order 8 (quadratic field) if cheap; kernel timings for the feasibility estimate of orders 9, 10.
2. After the supervisor's go-ahead on the feasibility estimate: order 10 (Stepanov; three quadratic extensions), order 9
   (Moenius; needs arithmetic in ℚ[t]/(F) with large numbers).

## Status

**Round 1 done (2026-12-17):** orders 5–8 proved (`RKShort/Attain/`, about 1,650 lines; `least5`–`least8`, the order
statements of the four tableaux, `check_sound`, `checkLower_sound`; standard axioms). Details in `STATE.md`,
`att_blueprint.md`, `CHECK-attain-def.md`, `CHECK-attain-round1.md`.

**Round 2 done (2026-12-17):** order 10 (`Spec10`, `CertStepanov10`, `Main10`: `stepanov10_order`, `least10`) and
order 9 (`Spec9`, `Main9`: `order9` at every real point of Moenius's tower, `point9`, `least9`); standard axioms.
Order 9 reuses the earlier `RKBound/Witness` proof (commit 5a74e44) of the order conditions in Moenius's tower; the new
work links the readable tableau to it, so the estimate below for order 9 was not needed. The order-9 modules are not
imported by the library root (they need `RKBound.Witness`, about 55 CPU-minutes to build from scratch); build them with
`lake build RKShort.Attain.Main9`. Checks: `CHECK-attain-round2.md`.

## Feasibility estimate for orders 9 and 10 (after round 1)

Kernel times [N] of the certificate checks (`decide +kernel`, one core): 0.5 s, 0.7 s, 1.5 s, 3.6 s at orders 5–8;
Stepanov (order 10) 67 s and 17.7 GB peak (scratch run, passes). The kernel costs about 0.3 ms per rational operation,
almost independent of the size of the numbers (×1.3 from 10 to 800 digits).

* **Order 10 (Stepanov), likely.** The check already passes. Remaining work: the three nested quadratic evaluation
  maps at √3, √7, α (the `quad` construction exists), the real tableau stated in Stepanov's basis
  (1, √3, √7, √21, α, β, √7α, √7β with α, β = √((7 ± 2√7)/21)), and a lemma β = √21 α (7 − 2√7)/21 (and √21 = √3 √7)
  for the bridge; `IsLeast (RealStages 10) 15` from `classical_ten` (over ℝ). Risk: the entry-by-entry bridge for
  a 15 × 15 tableau by `simp`/`ring` may be slow (orders 5–8 took 77 s); fallback: compare coefficient lists by
  `decide +kernel`. One agent, about half a day.
* **Order 9 (Moenius), feasible with more risk.** Certificate 20 vectors, numbers up to 1625 digits, about 0.96 M
  rational operations: estimated 5–10 min of kernel time and 50–100 GB in one declaration, so the check is split into
  3–5 declarations (a lemma about `prodOK`, no change of `check`), run under `MemoryMax=96G`. New pieces: arithmetic
  in ℚ[t]/(F) (degree 8) with its evaluation map (reduction modulo F preserves evaluation at a root; moderate proof),
  then the quadratic step y² = P1(t) y + P0(t); the statement "for every real root θ of F and every real root y of
  the quadratic, the tableau has order 9", plus the existence of the real point meant (intermediate value theorem for
  F on Moenius's isolating interval, and a positive discriminant there, by interval bounds). One or two agents, about
  a day.
