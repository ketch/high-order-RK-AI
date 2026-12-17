# Independent check, RKGen round 1: statements, finished parts, skeletons, interfaces, blueprints

Date: 2026-12-17. Checker for `brief_check1.md`. Read: `COMMON.md`, `GENERAL_PLAN.md`, `STATE.md`, the four blueprints,
PROOF = `realization/nonlinear/PROOF.md`, LOWER, CONSTRUCT, ORDINARY, and every file in `lean/RKGen/`. Scripts of this
check: `lean/notes/gen/check1/` (all laptop Python, each under 30 s). Labels: [P] checked by hand here; [X] exact
computation; [Q] quoted; [H] judgment.

**Summary.** No false, vacuous or mis-scoped statement found. No gap of PROOF.md found. No required change blocks freezing.
Fixing one fixed functional ν (bpL) is compatible with every place where PROOF uses ν (Section 3a).
R1–R3 below are small and can be handled while the proofs are written. Remarks follow them.

## 1. Frozen statements (`Spec.lean`, `NgenTable.lean`): **pass**

- `Stages K p` and `RatStages p` [P]: there is an `s × s` strictly lower triangular `M` and a `b` with `RK.MHasOrder M b p`,
  that is, `b·Φ(t) = 1/γ(t)` for every (planar) rooted tree with at most `p` vertices, with `Φ` computed from `c = A𝟙`
  (`RKBound/Matrix.lean` 90–108). This is classical order `≥ p` of an explicit method. Planar trees repeat conditions
  but add no new ones.
- Counting functions against PROOF [P]:
  - `tri` = T.
  - `rnum` = r_i: the recursion is correct because `T(r_i + 1) ≥ i + 1`. Leastness is proved in `Count.lean`.
  - `Fsum` = F.
  - `Ucnt m = T(r_m - 1)`, with `U(0) = 0` through `r_0 = 0` and truncation.
  - `tauCnt q k` counts the triangular `f` with `q < f < k`. Every such `f ≥ 1` has its `m` below `f + 1`.
  - `Delta q k = F(k) - F(q) + U(k)`, which equals PROOF's `Σ_{i=q+1}^{K'} r_i + T(r_{K'}-1)` for `q ≤ k`.
  - `nj n j = ⌊(n+1)/2^j⌋ - 1`.
  - `Jidx` is the first `j ≤ n` with `n_j ≤ 2`, and `n_n ≤ 2` holds.
  - `Ngen` is step 7 term by term.
- Truncated subtractions, at the arguments where `Ngen` uses them (`p ≥ 3`) [P]:
  - `e = p - n - 2 ≥ 0`.
  - For `j < J`, `n_j ≥ 3`, so `n_j - 1` and `F(n_j - 1) - F(n_{j+1})` are not truncated (`n_{j+1} ≤ n_j - 1`).
  - `n_J ≥ 1`, because `n_{J-1} ≥ 3` gives `⌊(n+1)/2^J⌋ ≥ 2`.
  - `p = 3`: `n = 1`, `e = 0`, `J = 0`, and `Ngen 3 = 1 + 2 = 3`. This is PROOF's "For p = 3 the count is 3" (also
    `decide`, below).
- The six statements [P]:
  - `GeneralExactStatement` is the construction of steps 3', 4, 5, 7.
  - `NgenLeStatement` is steps 4 and 6.
  - `GeneralBoundStatement` and `GeneralBoundFloorStatement` are the theorem of PROOF. The floor form is literally PROOF's
    `a(p) ≤ ⌊(2/3)p^{3/2} + 3p⌋`.
  - The two field versions are the same over every field of characteristic 0.
- `gen_ngen_table.py` imports `figures/stage_bounds.py` and calls its `construction(p)`; it has no copy of the function
  [X: asserted by `check1/rerun_ngen_table.py`]. A rerun to a scratch path gives a file identical to `NgenTable.lean`
  [X]. The rerun did not touch `figures/stage_bounds.svg` (git status unchanged).
- I wrote my own implementation of the step-7 formula from the text of PROOF. It agrees with `construction(p)` for
  p = 3..400 and gives 39, 85, 155, 241, 429, 896 at p = 12, 20, 30, 40, 60, 100 [X].
- In Lean on the workstation copy (scratch file, deleted afterwards), `decide` gives [X]:
  - `Ngen 3 = 3`, `Ngen 12 = 39`, `Ngen 20 = 85`;
  - `r_1..r_12 = 1,2,2,3,3,3,4,4,4,4,5,5`;
  - `tauCnt 0 10 = 3`, `Delta 0 3 = 6`.

## 2. Finished parts (`Count.lean`, `Field.lean`, `NgenTable.lean`, `Small/*.lean`): **pass**

- Typing [X, scratch compile]. These terms elaborate against the frozen statements:
  - `example : NgenLeStatement := Ngen_le`;
  - `general_bound_of_exact : GeneralExact… → GeneralBound…`;
  - `generalBoundFloor_of_bound`, `generalExactField_of_exact`, `generalBoundField_of_exact`;
  - `small_p_ratStages : Ngen p ∈ RatStages p`.

  `GeneralExactStatement` and `RatStages` unfold by `rfl` to the plan's text.
- `#print axioms` (own run) gives only `propext, Classical.choice, Quot.sound` for all of these:
  - `Ngen_le`, `general_bound_of_exact`, `generalBoundFloor_of_bound`;
  - `generalExactField_of_exact`, `generalBoundField_of_exact`;
  - `ngen_table`, `Ngen_eq_table`;
  - `small_3`, `small_12`, `small_p_ratStages` for p = 3..12;
  - `hasOrder_iff_yone`.

  In all of `RKGen`, grep finds no `axiom`, `native_decide`, `implemented_by`, `unsafe`, `ofReduceBool` or
  `skipKernelTC`. The only raised option is `maxRecDepth 100000` in `CertP11` and `CertP12`.

  The `.olean` files of the copy are newer than their sources. The md5 sums of all `RKGen`, `RKShort/Attain`, root and
  lakefile files on the workstation copy equal the local ones.
- Certificates [X, `check1/compare_certs.py`, own parser, independent of `gen_small.py` and `gen_cert.py`]. For
  p = 3..12, checked against the stored file each certificate names:
  - the file exists and its md5 equals the one in the docstring;
  - the Lean `A` (`s × s`) and `b` agree entry by entry with the file;
  - `A` is strictly lower triangular, and the `p` field is the order;
  - `s` = 3, 5, 7, 11, 16, 19, 22, 28, 35, 39 = `Ngen p`;
  - my own evaluator over ℚ (unordered trees; positive control: the tree counts 1, 1, 2, 4, …, 12486 for orders 1..13)
    finds that every condition of order ≤ p holds and some condition of order p + 1 fails.

  The order-3 certificate comes from check B (`s3_p3_refined_eval_q.txt`) and the others from check A (`*_tri_rational`).
  The order is proved by `check_sound` and `checkLower_sound` of `RKShort/Attain`, not by the file names. The comparison
  only confirms that the docstrings say where the data came from.

## 3. Skeleton statements of the open parts: **pass, with R1–R3**

Checked by hand [P] against the sources. For the index functions also [X]: `check1/test_pipeindex.py` translates
every statement of `PipeIndex.lean` literally and tests it for K' < 60 and all q < K'. That covers:
- `f_q = q`, `f_{h'} = K'`, and `f_{n-1} ≤ f_n ≤ f_{n-1}+1`;
- `f_n ≤ n` and `f_n ≤ K'`;
- the move `⇒ f_n ≤ T(n - f_n + 1)`, `gL_front_first`, and `gL_front_zero`;
- `Σ(n - f_{n-1}) = Δ(q,K')`, matched against an independent count of PROOF line 59 (label i ≤ K' in r_i layers);
- `gL_free_count_tri`, and `gL_tri_rnum_of_not_tri` for f < 300.

There were no failures.

- **`Rows.lean`.**
  - `RowNotion` is satisfiable in both senses, and not trivially: `pair_one` excludes `IsRow := True`.
    - Linear instance: all field statements are true [P]. The proof of `gL_lin_add_stage` (LOWER Lemma 1 rescaled by
      `D = diag(1/z)`: new row `(g + mA)/z`, row `zδ_N - m`) needs `x ≠ c_i` only on `supp m'`, because
      `m(C - x) = m'` is used only there. So the weaker hypothesis `hx` is still correct.
    - Nonlinear instance (`NonlinRows.lean`): every field is true [P].
      - `delta`: `c_0 = 0`, `e_0 = 0`.
      - `add`: the support of a sum lies in the union of the supports.
      - `mono`: (R2)/(R3) at order j imply them at j' ≤ j.
  - `add_stage` is PROOF step 2. The difference from PROOF is that PROOF's "2v_s ≥ j + 1 on supp m'" is replaced by
    `Acc i L` (v ≥ L + 1) together with `Fits j L` (j ≤ 2L + 1). That is stronger than PROOF's hypothesis, and it is
    exactly what the pipeline provides (all stages v ≥ q + 1, K' ≤ 2q + 1). The conclusion `Acc N L` follows from
    PROOF's `v_N ≥ min(j + 1, v on supp m')` because `L ≤ j`. The node `c_N = x` is the separate lemma
    `gL_nodes_stepTab`; it uses only `pair_one`, so it holds in every instance.
- **`Lemma3.lean`.** Every statement is true [P]. My own exact test [X, `check1/test_lemma3_nu.py`]:
  - `gL_nu_eval` holds in 30 random cases.
  - The family `{f(0)} ∪ {ν(J^{m+l}(t^b ·)) : l + b ≤ H}` restricted to P_i has rank i + 1 for every i ≤ T(H+1),
    for m, H ≤ 4.
  - Negative control: the rank is ≤ T(H+1) + 1 at i = T(H+1) + 1.
  - `ψ_1(t) = 2^{h'^2} ≠ 0`.

  Hand check of the dual argument: with s = l + b and `L = m + l`, `(b + L)² = (m + s)²`, and the evaluation point is
  `4^{m+s}`. All `b ≤ s` vanishing gives `Q^{(k)}(4^{m+s}) = 0` for k ≤ s. This uses Leibniz for `D^b(t^b Q)`, whose
  diagonal coefficient is 1. That makes multiplicity > s at H + 1 distinct nonzero points (char 0), plus a root at 0.
  Then `T(H+1) + 1 > i ≥ deg Q`. For whether the fixed ν suffices for the pipeline, see Section 3a.
- **`PipeIndex.lean`, `Layer.lean`, `Pipeline.lean`.** The statements say step 3/3' with the count `Δ + τ`, and with
  the count `Δ + K' - q` for step 3 [P].
  - `FrontA/B/C` are (a)(b)(c) word for word, with "on S" as `support ⊆ S`.
  - `gL_layer`: the hypotheses can hold together. In the pipeline, f = f_{n-1} < K' for n ≤ h' and L ≤ q ≤ f.
    `h0` is the case q = 0, n = 1, and the start row must then be `ψ(t-x_1)δ_0` (blueprint §6 (ii); correct, since
    PROOF's line-55 value of z is that of this row).
  - θ-slope: I rederived `z'_u = -φ(x_u)/∏_{v<u}(x_u - x_v)` from `r'_u 𝟙 = 0` and `r'_u(C - x_u) = r'_{u-1}`
    (`gL_layer_slope`, relative labels).
  - `gL_mul_polyJ`: checked for p = t, t² (`t²J = Jt² + 2J²t + 2J³`).
  - `gL_g_from_layers`: needs label i - 1 in the layers n' = n-1-u. That holds because `f_{n'-1} ≤ f_{n-1} < i - 1`
    and n' ≥ i - 1 > q.
  - `gL_claim_front`: m = h' - n, H = n - i. Label i lies in each layer n' = i..n, because `f_{n'-1} ≤ i - 1` and
    n' ≥ i > q.
  - `gL_free_stage`: m' = 0, β = 1 is enough for (c). The generic m' is needed only for (b).
  - `gL_surplus`: f + 2 rows with distinct tops (δ_0 has top 0) in a space of dimension f + 1.
  - `gL_Inv.frontC`: requiring (c) only when `f_n < K' ∨ free f_n` matches PROOF 3' (c is used only at fronts < K').
- **`Join.lean`.** `gL_linear_single` is correct and suitable to freeze [P].
  - k = 0 gives 1 stage with b = 1.
  - k ≥ 1 uses step 3' from `S = {0}`, q = 0 (no (c) needed), and weights = the row of order k for `∫₀¹`.
  - Caterpillar trees of order ≤ k + 1 are exactly the words of length ≤ k.

  Brief check of the deferred `gL_join`, `gL_join_ordinary`, `gL_linear_joined`: they are consistent with CONSTRUCT
  Theorem 2 (order e + e' + 2 = words of length ≤ e + e' + 1; neither system needs distinct nodes) and with ORDINARY
  (FrontB on the second system ⇔ no unit column in `F_{e'}`). `gL_rescale` is correct (`M𝟙 = DAη = DCη = c`). The
  algebraic η ≠ 0 argument is still [H] (blueprint §6). It is off the critical path.
- **`Series.lean`.** This is the B-series calculus of y' = h f(y) in the form PROOF needs [P].
  - `kser = ew`, `user = A·k`, and `k_s(node ts) = ∏ U_s(t_i)` (`kser_eq_hf`, proved).
  - `ysol(t) = τ^{|t|}/γ(t)` satisfies `y' = hf(y)` by `γ(node ts) = |t|∏γ(t_i)`.
  - `hasOrder_iff_yone` (proved) ties it to the frozen order condition.

  Planar trees are harmless because each definition is a recursion over the list of children. The unproved statements
  are true:
  - `hf_add_eq`: a product with two Z-factors needs ≥ 2v + 1 vertices.
  - `hfLin_vanBelow`.
  - `IsDense.natDegree_le`: = ysol for |t| ≤ n, and degree ≤ n otherwise.
  - `IsDense.defect_vanBelow`, by `ysol_ode`.
  - `IsDense.defect_natDegree`: for |t| ≤ n, F(t) = 0; otherwise `deg Y'(t) ≤ n - 1 < |t|`. At the leaf with n = 0,
    F(leaf) = 1, which has degree 0.
- **`NonlinRows.lean`.**
  - (R1)–(R3) are PROOF line 34 [P]. E1: `2v_s ≥ j + 1` ⇔ `e_s(t) = 0` for `2|t| ≤ j`, and `mod h^{j+1-l}` ⇔ `l + |t| ≤ j`.
  - (1) = `gN_kdot` with |t| ≤ j + 1. Take v = ⌊j/2⌋ + 1 (≥ (j+1)/2), so `hf_add_eq` applies. (R2) is used with
    `l = |t| - 1 - |t_c|`.
  - `gN_nl_add_stage_val` is step 2 including `v_N ≥ min(j + 1, v)`. I rederived `zU_N - mU = gk` (minus `y_0`
    terms) and `gk = ν(Jy') = ν(y)` for |t| ≤ j.
- **`Dense.lean`.** True as stated [P].
  - Base cases (E4): `D(1) = 1`, Euler. `D(2) = 2`: tree `[leaf]` gives `b_2 c_2 = τ²/2`.
  - `gN_predictor_stage`: the node is x because q ≥ 1.
  - `gN_predictor_frontC` holds even without distinct nodes, although its docstring mentions them (q + 2 evaluations
    on P_q; (R2) and (R3) from v ≥ q + 1).
  - `gN_dense_of_rows`: `deg y'(t) = |t| - 1 ≤ K'`.
  - `gN_dense_step`: q < K' ≤ 2q + 1.
  - `gN_hasDense_Dcount`: for n ≥ 3, `1 ≤ q = ⌊(n+1)/2⌋ - 1 < n - 1 ≤ 2q + 1`.
- **`Endpoint.lean`.** The method written out agrees with PROOF lines 70–76 entry by entry [P]:
  - `X2`, `A2` (transposed, reversed), `z2 = ρ_rev/π(X2)`, `ycol`;
  - `Fcoef` (stage 0 gives F(0), since `Y(0) = y_0`), `Fpi`, `Gcoef`, `Wcoef`, `secRow`, `weights`, `tab`;
  - stage count `s_0 + n + n_2`.

  `EndData.Valid` lists exactly what the order argument uses, and `hasOrder` follows from it [P]. I rederived:
  - `w = y(JF) + A2P - ξ` exactly for |t| ≤ 2n + 2;
  - the bookkeeping of `key`: `|t_c| + |u| + l + 2 ≤ |t| + |u| + 1`; the ξ term vanishes because Q(t) ≠ 0 forces
    `|u| + 1 + i ≤ e`;
  - the final line of `hasOrder`.

  (2) checks for u = C, A, AC, CA (`gN_refl_row`, `gN_adj_ang`).

  The bpN test script reproduces `EndData` faithfully (I read it against the Lean definitions). Rerun with new seeds,
  (n,e,seed) = (2,2,13), (2,1,17), (1,1,19), (2,0,23), (1,0,29): order exactly p each time [X].

  `general_exact_field` follows from `gN_hasDense_Dcount`, `gN_endpoint` with n = ⌊(p-1)/2⌋, e = p - n - 2 ≤ n, and
  `ga_Ngen_eq_Dcount` (stated in `Count.lean` and matching step 7).

### 3a. Separate verdict: one fixed functional ν instead of "generic ν" — **compatible; it proves what PROOF uses Lemma 3 for**

- **What PROOF uses Lemma 3 for** (line 50, "Claim for n"): when the front moves to i at layer n (so
  `T(n - i + 1) ≥ i`), the functionals `ψ_n J^l a` with `l + deg a ≤ n - i`, together with f(0), span `P_i^*`.

  Here `ψ_n J^l t^b = ν(J^{(h'-n)+l}(t^b ·))` (`gL_psi_X_pow`). This is `gL_lemma3` with `m = h' - n`, `H = n - i`,
  `i ≤ T(H+1)`. `gL_lemma3` holds for every m, H and every `i ≤ T(H+1)` with the same ν, so one ν serves every front
  claim of every pipeline at once [P; X for m, H ≤ 4].
- **`ψ_1(t) ≠ 0`** (q = 0, layer 1; PROOF line 55): `ψ_1(t) = ν(J^{h'-1}t) = ν(t^{h'})/h'! = 2^{h'²} ≠ 0`
  (`gL_psi_one_X`) [P, X].
- **The z ≠ 0 arguments** (PROOF lines 54–57; step 3' line 62):
  - For f ≥ 1, z_u is affine in θ with slope `-φ(x_u)/∏(x_u - x_v)`. That slope depends on the null row ε and the
    nodes only, not on ν. Nodes, ρ and θ are then chosen in that order.
  - For f = 0, the only case is `z = ψ_1(t)/x_1` (above).
  - LOWER Lemma 2a, the one place where z ≠ 0 came from genericity of ν, is not used by PROOF. CONSTRUCT and ORDINARY
    also use θ.

  No freedom in ν is needed.
- **Free stages** (PROOF line 52, ORDINARY): the functional ν' is built from β, m' and x, and does not involve the
  pipeline ν. z is made nonzero by β (bpL: z = 1).
- **Step 4's use of the pipeline**:
  - Each recursion level calls `gL_pipeline_tri` with its own h'. ν is fixed inside the pipeline, and Lemma 3 holds for
    all m, so the calls do not interact.
  - The predictor data ((a) by interpolation, (c) by the divided difference) do not involve ν.
  - Step 5's ψ(f) = ⟨π f(1-t)⟩ is a different functional. Its genericity is in the nodes x_i (E5). The second system
    (`gL_linear_system`) uses the same fixed ν, which is again fine.

## 4. Interfaces (bpN uses bpL): **pass, one missing piece (R1)**

- **`gN_nlNotion` field types.** They match `RowNotion` exactly; the file compiles. `Acc a s L := VanBelow (L+1) (serr a s)`
  and `Fits j L := j ≤ 2L+1`.
- **Step 4** (`gN_dense_step` → `gL_pipeline_tri`), each hypothesis and where it comes from:
  - `hS0`: stage 0.
  - `hSN`: S lies below N = s_0 + q + 1.
  - `hinj`: x_s are distinct and nonzero, and stage 0 has node 0.
  - `hacc`: stage 0 has `serr = 0`; predictor stages have `gN_Acc … q` (`gN_predictor_stage`, transferred by
    `acc_congr`).
  - `hLq`: L = q.
  - `hfit`: K' ≤ 2q + 1.
  - `hA` (`gN_predictor_frontA`, card S = q + 2) and `hC` (`gN_predictor_frontC`).
  - The output `FrontA … K'` gives `B_d` of order K' for `lcoeff d`, supported below `N + Δ + τ`. That is the input of
    `gN_dense_of_rows`.

  No mismatch.
- **Step 5.** `gL_linear_system e he {1}` gives the stage count `1 + Δ(0,e) + e` and FrontA/FrontB on
  `range n_2` at e. Its nodes are ∉ {1} for stages ≥ 1, and the node of stage 0 is 0 (one line). That is what
  `gN_second_system` and `gN_exists_xs_rho` take. For e = 0, bpN provides the one-stage system itself. No mismatch.
- **Missing interface piece:** the two "row times letter" lemmas for `gL_LinRow` requested by bpN (`rA` has order j - 1
  with `ν∘J`; `r(I - C)` has order j - 1 with `ν((1-t)·)`). They are true, by the words `A::w` and `C::w`. They exist
  in neither file yet. See R1.

## 5. Blueprint soundness: **pass**

- **`nonlinear_blueprint.md` E1–E8** are right [P]:
  - E1: equivalences as in Section 3.
  - E2: the three parts of (1).
  - E3: node x needs q ≥ 1.
  - E4: the base methods are correct.
  - E5: a dichotomy per stage. Either some null row is nonzero at s, or `r_s = ν(g_s)` with `g_s ≠ 0` by (b).
    Choosing x_{m+1} fails for at most one value per s, since `(X-x)P_{k-1} + (X-x')P_{k-1} = P_k`. Then ρ is adjusted
    by null rows, which do not move the B-coordinates.
  - E6, Route A: `V = J^{e+1}u` with `V^{(i)}(1)` a combination of `⟨t^k u⟩`, k ≤ e. Then
    `V = cX^{e+1}(X-1)^{e+1}` by degree, and `u(0) = 0` forces c = 0. A complete argument over any K of
    characteristic 0.
  - E7: the induction bounds are exactly what PROOF line 80 needs.
  - E8: both node conditions are in PROOF.

  None of E1–E8 is a gap of PROOF; each supplies detail PROOF leaves to the reader.
- **`linear_blueprint.md` §6 clarifications** (i)–(iii) are right, and (ii) and (iii) are needed. In (iii), the surplus
  needs the actual layer rows (PROOF line 62: "the row r_i of stage i is z_i δ_i minus a row on earlier stages"). No
  further gap: in step 3', (b) is in fact not needed, and in the nonlinear sense the null row of 3' is a row by
  `add`/`smul`.
- Not a gap but worth recording. PROOF's (b)/(c) bookkeeping in step 3' says "(c) at f = f_{n-1}, q ≤ f_{n-1} < K'".
  The Lean invariant states this as `frontC : 1 ≤ f_n → (f_n < K' ∨ free f_n) → …`, which matches.

## Required changes

- **R1** (bpL or bpN, before `gN_refl_row` is proved): add the two lemmas `gL_LinRow a r j ν → gL_LinRow a (gL_rowA a r)
  (j-1) (gL_jFn ν)` and the `(I - C)` version with `f ↦ ν((1-t)f)`. Their owner and prefix should be fixed in the
  interface list (linear_blueprint §5).
- **R2** (bpN, cosmetic): the docstring of `gN_predictor_frontC` says "with q + 2 distinct nodes", but the statement has
  no such hypothesis and is true without it. Change the docstring, not the statement.
- **R3** (bpL, cosmetic): `gL_front_first` has the unused variable `K'` and hypothesis `hfK : f ≤ K'`. Either drop them
  before freezing, or keep them knowingly (they only add a linter warning).

## Remarks (no action required)

- `GeneralExactFieldStatement` and `GeneralBoundFieldStatement` quantify over `K : Type` (universe 0), not `Type*`. They
  are fine for every concrete field. A universe-polymorphic version would need the transfer lemma at `Type*`, which
  `ga_stages_of_rat` already has.
- `IsDense.deg`/`zero` constrain `bp i` for all i, including i ≥ s. The constructions must set those weights to 0.
  `gN_denseFromRows` does this automatically, because the `B_d` are supported below N.
- `add_stage` asks a little more than PROOF step 2 (v ≥ L + 1 with j ≤ 2L + 1, instead of 2v ≥ j + 1) and returns a
  little less (v_N ≥ L + 1). Every use in PROOF is covered: steps 3, 3' and 4 need exactly this.
- The joining statements (deferred) depend on the η ≠ 0 reconstruction, which is still [H].

## Reproduce

    python3 lean/notes/gen/check1/rerun_ngen_table.py SCRATCH.lean   # table rerun, import check, own step-7 formula (p <= 400)
    python3 lean/notes/gen/check1/compare_certs.py                   # certificates vs stored files, own evaluator over Q
    python3 lean/notes/gen/check1/test_pipeindex.py 60               # PipeIndex statements
    python3 lean/notes/gen/check1/test_lemma3_nu.py 4                # gL_nu_eval, Lemma 3 rank, psi_1(t)
    (cd lean/notes/gen && python3 bpN_test_endpoint.py 2 2 13)       # bpN's endpoint test, new seeds

The Lean scratch file (typing, `rfl` unfoldings, `decide` values, `#print axioms`) was compiled in the workstation copy
and deleted.
