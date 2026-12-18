# Check of the Part G10 blueprint and skeleton (growth bounds)

Date: 2026-12-18. One AI agent that did not write the blueprint or the skeleton. Not peer reviewed. Nothing was
compiled; nothing outside this file was edited.

Checked: `lean/notes/growth/blueprint.md` (Sections 0-5, 8, 9, 11), `count_check.py`, and the statements in
`lean/RKShort/Growth/{Defs,Basic,Poly,Thm,Count}.lean` as of 01:20 (+03) on 2026-12-18. (`Basic.lean` and `Poly.lean`
were split off from `Thm.lean` while I worked; the statements are unchanged.) Sources compared:
`realization/growth10/NOTES.md` ([G10]), `realization/checks/growth10/CHECK.md` ([C10]),
`realization/checks/growth11a/CHECK.md` ([C11]), `realization/superlinear/step_two/NOTES.md` ([S2]), FINDINGS 153, 160, 163,
and `RKShort/{Situation,Sep,Two,TwoAlg,Higher,SitTr}.lean`, `Superlinear/Pivot.lean`.

Labels: [P] proved here by hand; [X] exact computation; [N] numerical; [Q] quoted, not rechecked.
Severity: **blocking** (a statement is false or cannot be proved, so it must change before freezing), **required
change**, **remark**.

## Verdict

The main statements are correct as written: `GrowthFiveStatement`, `GSit.growth_five`, `GSit.gr_U_end`, the
instances `exists_gsit`, `exists_gsit_hat`, and the count (`gr_iter`, `growth_even/odd`, `HasOrder.*`,
`classical_*`). The `sep` field is the right extra hypothesis, and both ends supply it.
**Three intermediate statements are false as written:** `gr_L4` and `gr_L5` (B1), and `gr_first_X` at k = 0 (B2).
The fixes are one extra hypothesis each. After those fixes, the 22 statements can be frozen. Items R1-R3 concern
lemmas that have not been stated yet.

## Blocking

**B1. `gr_L4` and `gr_L5` lack the end condition and are false as written** [N, with a proof sketch below].
[G10] Lemma 4 (ii) runs "until W = 0". So does its [C10] 2.1 repair. Lemma 5 uses "the f_i span W1*". Both proofs
therefore need U_k(n) = 0 (Lemma 4) or U_(k+1)(n) = 0 (Lemma 5); in the theorem these come from `sep`. The Lean
statements are made for any `Sit`, with no such hypothesis. At s = n, the hypotheses of `gr_L5` reduce to
b(n) = 2, k >= 5 and k+3 <= p, because `grExh` at n always holds. The hypotheses of `gr_L4` reduce to b(n) = 2 and
k >= 5. Situation (i) of a real minimal method violates both conclusions:

| method (stored file) | Sit | k | x(n) = dim U_k(n) | b(n) | violates |
|---|---|---|---|---|---|
| `search/solutions/s17_p11_zhang_rkresearch.txt` (17 stages, order 11; minimal) | p = 11 | 7 | 3 | 2 | `gr_L5` (needs x <= 2; k+3 = 10 <= 11) |
| same | p = 11 | 8 | 5 | 2 | `gr_L5` (k+3 = 11) and `gr_L4` (needs x <= 4) |
| `s13_p9_reduced_seed2_57_mp150.txt`, `s13_p9_typeA_fixed_mp1500.txt` (13 stages, order 9) | p = 9 | 6 / 7 / 8 | 3 / 5 / 7 | 2 | `gr_L5` at k = 6; `gr_L4` at k = 7, 8 |

How these numbers were computed: F_(k+1) = F_k + A F_k + C F_k + <mu_(k+1) eta> (the Lean `T.F`, eta = 1). R_k(n) is
the annihilator of F_k on stages 2..n. x_k(n) = k - rank[r . c^a] (r in R_k(n), 1 <= a <= k). I used mpmath, and
decided ranks at a gap of at least 1e-22 / 1e-34 against singular values of at least 1e-3 (13-stage data) or 1e-2
(17-stage data). For the 13-stage method I also checked the `Sit` fields numerically with p = 9 (`pow_notMem`,
`col_eig` on F_8, `row_eig`; smallest singular values 0.08, 0.019, 0.038). For the 17-stage method, `exists_sit`
applies, because 17 stages are minimal at order 11 (FINDINGS 277).
Mechanism [P]: for k between p/2 and p-1, the rows b C^a (a <= p-1-k) lie in R_k(n). U_k(n) = V_k ∩ N_k is not zero,
and b jumps to 2 as rows drop out.

*Required fix.* Add `hend : S.grU (k + 1) n = ⊥` to `gr_L5`, and `hend : S.grU k n = ⊥` (or the same `(k + 1)`
form, for uniformity) to `gr_L4`. Alternatively, state both for `GSit` with `2 * (k + 1) + 1 ≤ S.p` and use
`gr_U_end`. In `growth_five` the hypothesis 2(k+1)+1 <= p gives both conditions, so nothing changes downstream. The
same correction applies to the blueprint, Sections 5.3 and 5.5 (the lines that use Lemmas 4 and 5).

**B2. `gr_first_X` is false for k = 0** [P, counterexample]. Take n = 1, s0 = 0, A = 0, d = 0, z = (1), p = 0,
F 0 = F 1 = ⊥, and F j = ⊤ for j >= 2. All `Sit` fields hold: `resid` and `delta` are 0 - 0, and `row_eig` holds
because F 2 = ⊤. The other fields are vacuous at p = 0. Then grX 0 0 = ⊥ and grX 0 1 = ⊤ ≠ ⊥ (V_0 = 0). Stage 0 jumps
at 1, so it is not an alpha. grDown fails: U_1(0) = U_1(1) = V_1, because f(D)z = 0 for every f in V_1.
For k >= 1 the statement is true [P]. If U_(k+1) did not drop, there would be a row r' in R_(k+1)(s+1) that ends at s
and acts as 0 on V_(k+1). Then restrFrom(r'A) and restrFrom(r'D) - d_s r' lie in X(s) = 0. Since F_2 ≤ F_(k+1),
`row_eig` gives r' = 0. *Fix:* add `(hk : 1 ≤ k)`. Every use has k >= 9.

## Statement-by-statement (the other 19 statements)

All of these are true as written [P unless noted]. I give the essential argument where the blueprint gives none.

- `gr_rows_succ`, `gr_node`: true; elementary.
- `gr_act_A`, `gr_act_D`: true. The hidden step is that D^a z vanishes at the irrelevant stage for a >= 1. This
  follows from `delta`, `resid`, `F_irrel` and `strictLower`, and needs f(0) = 0, which is why `grV` has constant
  term 0. `gr_act_D` does not use `hu`.
- `gr_exh_of_beta`: true. Pivot sets are nested, and the betas are exactly the pivots of F_(k+2) that are not pivots
  of F_(k+1). The last pivot of F_(k+2) is not a pivot of F_(k+1): otherwise y in F_(k+1) starting there has Ay = 0
  and (D - d_e)y = 0, and `col_eig` (k+2 <= p) gives y = 0. This is [C11] 2.2.
- `gr_monomial`: true. Take the lift y = t^a(D)z - w, with w in F_j and y vanishing before s (finite duality). Then
  Dy = (a+1)Ay and y' := Dy satisfies Dy' = (a+2)Ay'. Both identities come from `resid` and exhaustion; the second uses
  F_(j+2). Hence y' = 0 stage by stage, and D^(a+1) z ∈ F_(j+1) contradicts `pow_notMem` (a+1 <= j+1 <= p-1).
- `gr_inj_A`: true; 1 <= k would suffice. The rows u kill J(V_k), so uD acts as 0 on V_k, and `row_eig` applies.
- `gr_Q6`: true for every k, since g acts on V_k as f((tJ - Jt - J^2)h) = 0.
- `gr_one_beta`: true for k >= 1. I rederived the proof of [S2] Lemma 3 with the sharpened bound. `hkp` is not used.
- `gr_one_alpha`: a faithful translation of [S2] Lemma 4 ("at most two betas" is the same as h <= 2).
- `gr_block_decomp`: true. On the block, "no alpha and no down" means every stage is a pivot of F_k, regular new, or
  without effect. D acts on the image of V_k(s2)/V_k(s1) under restriction to the stages in [s1, s2) as a diagonal
  matrix restricted to an invariant subspace, so it is diagonalizable. The quotient Q is a quotient of that space.
  The Lean statement is weaker than [S2] (any stage with node λ, not only new ones), which is fine for a statement.
- `gr_L1_two`, `gr_L1_zero`, `gr_monomial_block`, `gr_L2`: faithful. Defining Phi and Sigma with functionals on all
  of K[X], rather than on W1, gives the same sets: Q1(W') ⊆ W1 ∩ ker f, and functionals extend.
  `hreg : finrank (grQ1 W) = finrank W + 2` is equivalent to W1 = Q1(W). `gr_L1_zero` needs neither regularity nor
  `hW`.
- `gr_L6`, `gr_L6'`: faithful to [G10] Lemma 6 and [C10] Lemma 6'. The index shift is correct: the notes' X(s-1) and
  R_k(s) are Lean's `grX k s` and `grRows k (s+1)`. `h1` and `h2` encode "exactly two alpha, two beta". Neither
  lemma needs the end condition.
- `GSit.gr_U_end`: true. It uses `sep`, finite duality, and the vanishing of f(D)z at irrelevant stages.
- `GrowthFiveStatement`: faithful, and weaker than [G10] (2(k+1)+1 <= p instead of 2(k+1) <= p). It is not vacuous:
  `exists_gsit` gives instances. I found no step of [G10]/[C10] that uses a property of minimal tableaux that is not a
  `Sit` field or `sep`: (F1) is `col_eig`, (F2) is `row_eig`, (F3) is `pow_notMem`, lem:two is `S.two`, and N >= min
  is `sep`. The Z-relation of Lemma 5 follows from `resid`/`delta` (see R2).

**`sep` at both ends** [P; I read the proofs in the current `Count.lean`, not compiled]. Columns: `colPoly_unique`
needs 2j <= p (implied by 2j+1 <= p) and η_1 ≠ 0 (`eta_first_ne`). Rows, in situations (ii) and (iii): with
g = f∘(1-X), the identity f(D)z = reflVec(b g(C)) holds because d = 1 - c∘rev, and then `rowPoly_unique` needs
2j+1 <= p. Situation (ii) uses the moved tableau T' (`hT'.1`) and `hfin` for the dimensions. The hypothesis
`f.coeff 0 = 0` is never needed by the instances (harmless). Every use of `sep` in the count meets 2j+1 <= p:
`growth_five` at k-2 needs 2k-1 <= p, and the count uses k = q (columns) and k = q-1 or q (rows).

## Required changes (not yet stated; fix before stating)

**R1.** In the blueprint, Section 4, `gr_lift` claims a lift x ∈ `grE j`. In an abstract `Sit`, F_j is not known to
lie in E_j (no field says so), so this existence claim cannot be proved. It is not needed either: Lemma 5 needs only
x = f(D)z - w with w ∈ F_j and x = 0 before s. Then (A² - DA + AD)x ∈ F_(j+2) follows from `A_mem`, `D_mem` and the
polynomial identity J² - tJ + Jt = 0 applied to f(D)z (`gr_alg` with `resid`/`delta`). Drop "x ∈ grE j". `gr_Z_mem`
for x ∈ grE l is true [P] but is then unnecessary.

**R2.** `gr_L6'` cannot be proved from the statement of `gr_L6` alone. Its proof uses the internals of Lemma 6:
(4.1), (4.3), u = -1, and in the case e0 = 1 the forms rho A = g, rho C = xi rho, g C = xi g - g A, with rho acting as
f(xi). State a normal-form version of Lemma 6 (cases e0 = 0, q = 3 and e0 = 1, q = 2), or plan a single proof that
gives both bounds. The same holds for the second part of (Q3) (rho acts as a multiple of f ↦ f(xi), xi ≠ 0). That part
is needed in Section 5.5, line "one alpha, beta, rho", and is missing from `gr_one_alpha`.

**R3.** The case table of Section 5.5 also needs: (Q4), second part ("with b = 1 and no alpha, at most one new
stage"; [S2] Lemma 2, block part, which uses (Q5) and the nilpotency of J), which is not in `gr_monomial_block`; and
`gr_block` (c), the multiplicities. Both are listed as "still to be stated". (c) is correct [P]: t on the dual of Q is
triangular in the filtration by stages, and its diagonal entries are the nodes of the new stages.

## Remarks

- The (Q3) plan "reuse `two_step5_alg`": only the pure algebra (`two_step5_alg`, `two_three_alg`) can be reused.
  `Sit.two_step5` assumes rows ending at the consecutive stages s0+m, ..., s0+m+3 (`TwoSupp`), whereas the rows of
  [S2] Lemma 4 end at arbitrary last stages.
- Unneeded hypotheses (harmless): `hkp` in `gr_one_beta`; `2 ≤ k` in `gr_inj_A` (1 ≤ k suffices); `hu` in
  `gr_act_D`; `hW` in `gr_L1_zero`.
- [C10] Lemma 6', case e0 = 1, rests on the hand proof alone: `eighth_row.cpp` never reached seven rows there. I reread
  the e0 = 0 case (s_2 = v l, so the coefficient of l' is 1) and found it correct. I did not rederive e0 = 1 line by
  line.
- Blueprint Section 0, the superlinear comparison: (2/3)(q-3)^(3/2) - q/2 exceeds 6q-21 from q = 98 on (q = 97:
  559.1 < 561; q = 98: 568.3 > 567) [P, arithmetic].

## Gaps of blueprint Section 9

1. Minimality is used through `Sit` fields: correct.
2. [G10] Lemma 4 (ii): the sentence is false. I rechecked the counterexample of [C10] 2.1 (W = <t^a, t^b>,
   v = t^a - m t^b, then any node c ≠ 0) [P]. The repair (all later nodes 0 at states with x >= 2, and x <= 4
   otherwise) is correct as far as I read it. **But see B1: the repaired lemma still needs U_k(n) = 0.**
3. Lemma 6' replaces Section 6: correct for e0 = 0 [P]; e0 = 1 [Q] (see the remark above).
4. Exhaustion after the last beta: correct [P], as above.
5. Multiplicities in (Q5): correct [P] (R3).
6. Bookkeeping: the identity k = dim R_k(s_X) + x(s_X) holds because X(s_X) = 0. I followed the lines of the table
   (the first line via `gr_L6'`, giving at most 6 rows before s_X) and found them consistent.
   **Missing from the list: the end hypothesis (B1).**
7. 2j+1 <= p instead of 2j <= p: harmless, confirmed above.
8.-10. Not part of Part G10. Not checked.

## The count [X]

- `python3 count_check.py`: all assertions pass. The output agrees with the blueprint's table: g10 gives 34, 37, 39,
  42, 45, 49, 51 at p = 18..24, 99 at p = 40, and 279 at p = 100.
- Own script (separate code; a pointwise-minimal greedy sequence, since all constraints are monotone lower bounds).
  Constraints: d_5 >= 5 (rows: 5 with an end column, 6 without), lem:two for 5 <= k <= p-5, and
  d_(k+2) >= d_k+5 for k >= 9, 2(k+1)+1 <= p. Cut: p = 2q gives q+1+d_q+dhat_(q-1); p = 2q+1 gives
  q+1+d_q+min(1+dhat_q, dhat_q[start 6]). Result for 18 <= p <= 200: exactly max(6q-21, 5q-11) for even p, and
  max(6q-18+(q mod 2), 5q-8) for odd p. With d_9 >= 14 at both ends and row starts 6 and 7, it is exactly FINDINGS
  160 (6q-19; 6q-16+(q mod 2)) for 22 <= p <= 200.
- By hand [P]: `gr_iter` gives 2d_k >= 5k + (k mod 2) - 20, with equality at k = 9, 10 from lem:two. Then
  even p: q+1 + (5q+q%2-20)/2 + (5q-5+(q-1)%2-20)/2 = 6q-21. Odd p: q+1+1+(5q+q%2-20) = 6q-18+q%2 with an end
  column, and the same value without one (dhat_5 >= 6 adds 1). These are exactly `6q ≤ n + 21` and
  `6q + q % 2 ≤ n + 18`.
- **Relation to FINDINGS 160 [X].** The Lean route is weaker by exactly 2 stages at every order 19 <= p <= 200 (by 1
  at p = 18, where 6q-21 is not claimed), on purpose. For even p, both stages come from d_9 >= 14 at both ends
  (FINDINGS 153), which is not used. For odd p, one stage comes from d_9 >= 14, and the other from the higher row
  start dimensions (6 with an end column, [O12]; 7 without, [CE] Sec. 6). Either of these two facts alone gives the
  same +1. FINDINGS 160's own values above order 40 (e.g. 334 at order 100) include further facts (item 51); its
  formula 6q-19 is what the comparison concerns.

## Reproduce

The scripts are in this session's scratchpad. They are not part of the repository and can be rewritten from the
descriptions above.
- `endcheck.py FILE KMAX` (mpmath, 140 digits, under 1 s). For 35-digit data, loosen the rank tolerances to 1e-24 /
  1e-22.
- `sitcheck_add.py FILE` (the `Sit` fields with p = 9).
- `mycount.py` (the count).
