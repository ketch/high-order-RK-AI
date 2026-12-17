# Independent check of the superlinear blueprint and skeleton (before freezing)

Date: 2026-12-18. Checked: `lean/notes/superlinear/blueprint.md` and `lean/RKShort/Superlinear/*.lean` as of 00:55 (+03)
(local files identical to the builder's workstation copy, whose `lake build` of all eight modules had succeeded; I did
not compile myself). Against: `realization/superlinear/PROOF.md`, `realization/checks/superlinear/CHECK.md`,
FINDINGS 50, and the RKShort declarations the skeleton uses (`GTab`, `GTab.HasOrder`, `GTab.E/F/Ehat/Fhat`,
`HasOrder.exists_polyE`, `exists_polyEhat`, `finrank_E`, `finrank_Ehat`, `cut_E`, `exists_isMinimal`,
`IsMinimal.pos`, `IsMinimal.eta_first_ne`, `hasOrder_classicalTab_iff`, `RK.MHasOrder`, `RK.MCaterpillarOrder`,
`MHasOrder.mCaterpillarOrder`, `RK.polyJ`, `RK.wpoly`, `colPoly`, `rpoly`, `Jstar`, `reflVec`, `refl_tr`,
`refl_tr_mulVec`, `refl_Jstar_comp`).

Labels: [P] checked by hand here; [X] exact integer or rational computation here.

## Verdict

**No blocking finding. The public statements can be frozen as written.** Every public statement says what
PROOF.md / FINDINGS 50 claim (two of them under weaker hypotheses, i.e. stronger than the source), none is vacuous,
every skeleton lemma I read is true under its stated hypotheses [P], and the counting lemma `sl_count` and the
potential inequalities are confirmed by exhaustive exact computation [X]. The only required changes concern the
blueprint text, not Lean statements.

## 1. Public statements

| Statement | Verdict |
|---|---|
| `GTab.HasOrder.sl_thm1_cols` | Correct [P]. Hypotheses `0 < n`, `η₀ ≠ 0`, `2(j+2) ≤ p` replace PROOF.md's "minimal tableau"; minimality implies them (`IsMinimal.pos`, `IsMinimal.eta_first_ne`), so this is at least as strong as Theorem 1. `T.F` (span of `w μ_j η`, `j ≥ 2`) equals the kernel of the column polynomial on `E` by `exists_polyE`, so `d_k` is PROOF.md's `d_k`. Not vacuous (any classical method of order ≥ 4 with `η = 𝟙`). |
| `GTab.HasOrder.sl_thm1_rows` | Correct [P]. `2(j+2) + 1 ≤ p` is PROOF.md's `2(j+2) ≤ p - 1`; `Fhat` is the kernel of the row polynomial (`exists_polyEhat`), i.e. "rows with weight zero"; no `η`, `h = 0` or minimality hypothesis, as in PROOF.md. |
| `sl_cor_real` | Correct [P, X]. Abstract recursion form of Corollary 2, first part. Proof idea checked: `δ ≥ (√(4j+9) - 3)/2 ≥ √(j+2) - 3/2` and, for `x ≥ 2`, `(x√x - (x-2)√(x-2))/3 ≤ √x` (with `a = √x`, `b = √(x-2)`: `2b² ≤ a² + ab` since `b ≤ a`); base cases `k = 2, 3` have negative left side. Exact check for the smallest `d` allowed by the hypotheses (`d 0 = d 1 = 0`, least admissible `δ` at each step) for all `2 ≤ k ≤ 200001`: no violation [X]. |
| `GTab.HasOrder.sl_stages` | Correct [P]. Any generalized tableau (no minimality hypothesis), `q = p/2 ≥ 3`. Route: minimal `T'` with `m ≤ s` stages; `cut_E` with `(k, ℓ) = (q-1, q)` (even `p`) or `(q, q)` (odd `p`), both satisfy `k + ℓ + 1 ≤ p`; `finrank_E` (`2q ≤ p`); `sl_cor_real` for `dim F` with `K0 = q` (needs `2(k+2) ≤ p` for `k + 2 ≤ q`: holds) and for `dim F̂` with `K0 = q-1` resp. `q` (needs `2(k+2)+1 ≤ p`: holds). Sum: even `p` gives `(2/3)(q-3)^{3/2} - q/2 + 7/4`, odd `p` gives `≥ (2/3)(q-3)^{3/2} - q/2 + 1`, so the stated bound has slack. |
| `sl_classical_stages_cat`, `sl_classical_stages` | Correct [P]. Same pattern as `classical_higher_even/odd` (`hasOrder_classicalTab_iff`, proved in `Bridge.lean`); `RK.MHasOrder M b p` (all rooted trees, `c = M𝟙` implicit in `mEw`) implies `MCaterpillarOrder` by `MHasOrder.mCaterpillarOrder`. So it applies to every explicit RK method (strictly lower `M`) of classical order `p` over any field of characteristic 0, and to every method satisfying only the caterpillar conditions. |
| `sl_classical_superlinear` | Correct [P]; follows from `sl_classical_stages` since `(2/3)(q-3)^{3/2} - q/2` grows like `0.236 p^{3/2}`. Coercions: `C : ℝ`, so `p` and `s` are cast to `ℝ`. |

## 2. `SLData` and its two instances

Fields (only for `i ∈ {j, j+1, j+2}`): `A` strictly lower; `C = diagonal c`; `E` increasing; `F i ≤ E i`; for
`x ∈ E i`, `x ∈ F i ↔ φ x = 0`; `deg φ x ≤ i`; onto degree `≤ i`; `A`, `C` map `E i` to `E (i+1)` with
`φ(Ax) = J φx`, `φ(Cx) = Xφx` (`i < j+2`). These are exactly what Steps 1–6 use [P]; `dim E_i = i + 1 + dim F_i`
follows from `F_le`, `F_iff`, `deg_le`, `onto`. `SLData K 0 j` is empty (`onto` fails for the constant 1), which is
harmless.

**Columns** (`2(j+2) ≤ p`, `0 < n`, `η₀ ≠ 0`) [P]: `A = T.A`, `c = T.c`, `E = T.E`, `F = T.F`, `φ` = the map of
`exists_polyE` at level `j+2`, extended from `E_{j+2}` to all columns (any linear extension; over a field it exists).
On `E_i`, `i ≤ j+2`, it equals the level-`i` map (both are `colPoly` on `exprLE K i`), so `F_iff`, `deg_le`, `onto`
come from `exists_polyE` at levels `j, j+1, j+2` (`2i ≤ p`). `A_mem`, `C_mem`: on generators `w η`,
`colPoly(A::w) = polyJ (wpoly w 1)` and `colPoly(C::w) = X * wpoly w 1` by the definition of `RK.wpoly`; extend by
linearity; `A::w` has length `≤ i+1 ≤ j+2`, so the level-`j+2` map applies.

**Rows** (`2(j+2)+1 ≤ p`) [P]: with `R = reflVec`, `A' = refl_tr A` (strictly lower: `A'_{ik} = A_{rev k, rev i}`),
`c' = 1 - c ∘ rev`, `E'_i = R(Ê_i)`, `F'_i = R(F̂_i)`, `φ'(x) = (φ̂(R⁻¹x)).comp(1 - X)`:
- `A'(Rv) = R(vA)` (`refl_tr_mulVec`); `vA ∈ Ê_{i+1}` has polynomial `J*(φ̂ v)`, and
  `(J* P).comp(1-X) = J(P.comp(1-X))` (`refl_Jstar_comp` applied to `P.comp(1-X)`, with `comp(1-X)` an involution).
- `diag(c')(Rv) = R(v - vC)`; `v - vC ∈ Ê_{i+1}` has polynomial `(1-X)φ̂ v`, which becomes `X · φ'(Rv)`.
- `natDegree (P.comp (1-X)) = natDegree P`, and `comp(1-X)` is a bijection of the polynomials of degree `≤ i`, so
  `deg_le`, `onto`, `F_iff` transfer; `dim F'_i = dim F̂_i` for every `i` (as `sl_exists_rowData` states).
This matches PROOF.md, Setting, and CHECK.md, "Range for rows".

## 3. The replaced steps

**(a) Pivot sets → dimension functions** [P]. `slDim U s = dim(U ⊓ M_s)` is the number of pivots of `U` at stages
`≥ s` (echelon basis), so `|piv U ∩ [s, s')| = slDim U s - slDim U s'`. `sl_dim_step_mono` is `piv U ⊆ piv W`.
Kernel of `ρ = slRestr n s s'` on `U ⊓ M_s` is `U ⊓ M_{s'}` (`s ≤ s'`), which gives `sl_finrank_restr`. The block
condition (equal drops of `slDim E_j` and `slDim E_{j+2}`, and of `F_j`, `F_{j+2}`, on `[s, s')`) is "no new
pivot in the block", since the drops of `E_j` are bounded stage by stage by those of `E_{j+2}`. A stage of `N_E` has
`Δ slDim E_j = 0`, so `Δ a_j = -Δ slDim F_j ≤ 0` there: "D_j contains no stage of N_E".

**Steps 2–5 in the abstract setting** [P]. `R_eq`: nested subspaces `ρ(E_j ⊓ M_s) ≤ ρ(E_{j+1} ⊓ M_s) ≤ ρ(E_{j+2} ⊓ M_s)`
with equal end dimensions; same for `F` (`F_mono` from `F_iff`). Invariance: for `x ∈ M_s`, `ρ(Ax) = ρAρx`
(strictly lower), `ρ(Cx) = Cρx`. Relation: `(CA - AC - A²)x ∈ E_{j+2} ⊓ M_s` with polynomial
`(XJ - JX - J²)φx = 0` (`sl_X_polyJ`), so it lies in `F_{j+2} ⊓ M_s` and its restriction in `G`. `A_T` nilpotent
(`ρAρ` strictly lower), `C_T` annihilated by `∏_{μ ∈ c(Fin n)} (X - μ)`. `J2_incl`: `z = A²x - y` with
`ρ(A²x) = ρy`, `y ∈ F_j ⊓ M_s ⊆ F_{j+2}`; `ρz = 0` gives `z ∈ M_{s'}`. `decomp`: lift the eigen-decomposition in
`T`, then the `G`-corrections give `v ∈ φ(E_j ⊓ M_{s'})` and `(X - λ)u_λ ∈ φ(E_{j+1} ⊓ M_{s'})`; no
characteristic hypothesis is needed (none is stated). `strict`: `T ≅ U_i/V_i`, and the order-of-vanishing argument of
PROOF.md Step 4 (divisibility by `X^m`, `sl_X_pow_dvd_J`) works verbatim; it also holds for an empty block `s = s'`
(then `T = 0`, `u ∈ V_j ⊆ J²U_j`, contradiction), which `sl_count` uses. `block`: `a_j(s) - a_j(s') = a_{j+2}(s) - a_{j+2}(s')`
on a block, then `strict`; in ℕ no truncation occurs since `a_j(s') ≤ a_j(s)` and `a_{j+2}(s) ≥ a_{j+2}(s') ≥ a_j(s) + 1`.

**(b) Potential instead of the sum over blocks** [P, X]. Induction claim (downward in `s`):
`a_j(s) ≤ (f(s) - 1)⁺ + Ψ(u, d, z)`, with `u, d, z` = new pivots of F only, E only, both, at stages `≥ s`, and
`f(s) = d - u ≥ 0` (`haa`). From `s` to the next new pivot `k` (a block, possibly empty) the block bound gives
`a_j(s) ≤ a_j(k) + (f(s)-1)⁺`; at `k`, `Δa_j ≤ 1` (F only) or `≤ 0` (E only, both). The three step inequalities and
the start `1 + Ψ(a, a+2, c) = a + (a+1)(δ+1) ≤ δ² + 3δ + 1` are what is needed, with exactly the side conditions stated
in `sl_psi_up` (`1 ≤ u ≤ d`), `sl_psi_down` (`u + 1 ≤ d`, from `f(k+1) ≥ 0`), `sl_psi_both` (`1 ≤ z`; true for all
`u, d`). By hand: `Ψ(u,d,z) - Ψ(u-1,d,z) = d - u + 1` (equality in `sl_psi_up`); `Ψ(u,d,z) - Ψ(u,d-1,z) = u + z + (d-2)⁺`;
`Ψ(u,d,z) - Ψ(u,d,z-1) = (d-1)⁺`.
Computations [X], with Lean's truncated subtraction and floor division:
- All four inequalities for the blueprint's `slPsi` and for the current code's `slPsi2 = 2Ψ` (the builder has since
  switched to the doubled form; I checked `slPsi2 = 2·slPsi` too): `u, d < 150`, `z < 75`, `a, c < 150`; no violation;
  `1 + Ψ(a, a+2, c) = a + (a+1)(a+c+1)` exactly.
- **`sl_count` as stated**: exhaustive search over all sequences satisfying its hypotheses, `n ≤ 30`, by a right-to-left
  scan with state `(a_j, #new E, #new F, #both, min a_j up to the next new pivot)` (exact: the hypotheses depend only
  on these). No counterexample. The largest `eJ 0 - fJ 0` for each `(a, c)` with `a + c ≤ 3` equals
  `a + (a+1)(δ+1)` exactly (1, 2, 3, 4, 5, 7, 9, 11, 14, 19), i.e. the abstract bound is attained and the potential
  loses nothing relative to PROOF.md Step 6. Positive control: with the `+1` dropped from `hblock`, the same search
  finds violations at `n = 14` (e.g. `eJ 0 - fJ 0 = 2` with `δ = 0`).

**(c) Diagonalizable `C` and the Lemma** [P]. `∏_{μ∈S}(C - μ) = 0` with `S` a `Finset` is "annihilated by a
squarefree split polynomial", which is diagonalizability; it passes to invariant subspaces and quotients, and
`diag(c)` satisfies it with `S = image c`. `sl_eigen_decomp`: Lagrange basis `L_μ(C)v`, `(C-μ)L_μ(C) ∝ ∏(C-ν) = 0`
(also fine for `S = ∅`, where `V = 0`). `sl_ker_sq` holds for every `λ` without characteristic hypothesis: if
`λ ∉ S`, `C - λ` is invertible; if `λ ∈ S`, `w = (C-λ)y` satisfies `q(C)w = q(λ)w` and `q(C)w = 0` for
`q = ∏_{μ≠λ}(X-μ)`, `q(λ) ≠ 0`. `sl_comm_pow`: `CA^{m+1} - A^{m+1}C = (CA^m - A^mC)A + A^m(CA - AC)`. `sl_sq_eq_zero`:
`N ≥ 2` maximal with `A^N ≠ 0`, eigenvector `x` (from the decomposition of some `v` with `A^N v ≠ 0`) with
`A^N x ≠ 0`; `y = A^{N-1}x` has `(C-λ)y = (N-1)A^N x ≠ 0` (characteristic 0) and
`(C-λ)²y = (N-1)(A^N(C-λ)x + N A^{N+1}x) = 0`, contradicting `sl_ker_sq`. No finite-dimensionality is needed (`V`
is an arbitrary module; nilpotency is a hypothesis), so the statement is fine as written.

## 4. False statements or insufficient hypotheses

None found. I read every statement in `Pivot`, `Data`, `Nilp`, `Block`, `Combin`, `Thm1`, `Instances`, `Cor` and
checked each under exactly its stated hypotheses [P] (and `Combin` also [X]). Notes on edge cases, all fine:
`sl_mem_M_of_restr` holds even for `s > s'`; `sl_restr_C` needs no hypothesis; `sl_dim_step_mono` in ℕ is
`0/1 ≤ 0/1`; `sl_thm1_*` with `j = 0` are trivial; `sl_exists_rowData` claims `dim D.F i = dim F̂_i` for all `i`,
which holds with `D.F i = R(F̂_i)`.

## Findings

- **Blocking:** none.
- **Required change (blueprint text only, no Lean statement):**
  1. Section 4 still describes `slPsi`; the code now uses `slPsi2 = 2Ψ` and doubled inequalities. Update the text
     (and its "checked for u ≤ d < 20, z < 10" note; see the computations above).
  2. The "State" section points to a "Status" section that does not exist yet; add it at the end of the session as
     planned.
- **Remarks:**
  1. Corollary 2's first part (`d_k ≥ (k-2)^{3/2}/3 - 3k/4` for `2 ≤ k`, `2k ≤ p`, and the row analog) is formalized
     only abstractly (`sl_cor_real`) and used inside `sl_stages`; no public theorem states it for `T.F` / `T.Fhat`.
     Optional: add `GTab.HasOrder.sl_dimF_lower` (hypotheses as in `sl_thm1_cols`) and a row version. Adding them does
     not touch the statements to be frozen.
  2. Blueprint Section 1 writes `φ' = (·.comp (1 - X)) ∘ φ̂ ∘ reflVec`; strictly it is `reflVec.symm`
     (the same map, since reflection is an involution).
  3. Blueprint Section 3 says `sl_block` is "(in ℤ)"; the Lean statement is in ℕ, which is equivalent here (no
     truncation, see Section 3 above).
  4. Not checked here: the actual Lean proofs (in progress), `#print axioms`. A non-vacuity example for `SLData`
     is implicit in the column instance; no separate one is needed.

## Reproducing the computations

Short Python scripts (run in under 10 s each on one core; not kept in the repository):
1. Potential: evaluate `slPsi`/`slPsi2` with `ts(a,b) = max(a-b,0)` and `//`, loop over the ranges above, test the
   four inequalities under their stated side conditions.
2. `sl_count`: start from state `(0,0,0,0,0)` at stage `n`; for each stage choose drops
   `(ΔeJ, ΔeJ2, ΔfJ, ΔfJ2) ∈ {0,1}⁴` with `ΔeJ ≤ ΔeJ2`, `ΔfJ ≤ ΔfJ2`; update `a_j += ΔeJ - ΔfJ`,
   `NE += ΔeJ2 - ΔeJ`, `NF += ΔfJ2 - ΔfJ`; reject if `a_j < 0`, `a_{j+2} = a_j + NE - NF < a_j`; set
   `m = a_j` at a new pivot, else `m = min(m, a_j)`; reject if `a_j > 0` and `ts(a_j, m) + 1 > ts(a_{j+2}, a_j)`;
   at each depth, among states with `NE = NF + 2`, test `a_j ≤ δ² + 3δ + 1`, `δ = NF`.
3. `sl_cor_real`: `d(k+2) = d(k) + min{δ : k+1 ≤ δ²+3δ+1}`, `d(0) = d(1) = 0`; test `(k-2)³ ≤ (3d(k) + 9k/4)²`
   with exact rationals for `2 ≤ k ≤ 200001`.
