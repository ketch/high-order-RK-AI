# Lean formalization of the stage bound s >= p+4 (p >= 9)

Status: 2026-12-04, paused by the manager (see `PLANNING_NOTES.md` for the reuse search and the
discovery of D. K. Zhang's Lean proofs). Nothing here is committed by this agent.

## Build

Lean `v4.36.0`, Mathlib tag `v4.36.0` (commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, pinned in
`lake-manifest.json`). The `.lake/packages` directory was created as an APFS clone of
`~/Research/Projects/2026_lean_learning/.lake/packages` (same Mathlib commit, compiled). On another
machine: `lake exe cache get && lake build`.

    ./build.sh          # laptop: LEAN_NUM_THREADS=2, prints only errors/warnings

## Files

| file | content |
|---|---|
| `RKBound/Defs.lean` | tableaux (`a : ℕ → ℕ → ℝ`, only `a i j` with `j < i` used, so explicit by construction), words, `w c`, `lam w` (w·t = lam w · t^(|w|+1)), `IsG m p s a b` (G(ω;p,s) in moment form), `spMom n k = k!/(n+k+1)!`, `Sp`, `F`; variants `IsG1`, `Sp1`, `F1` with the order-1 condition `b^T 1 = m 0` |
| `RKBound/Peel.lean` | `dot_mulA` (b^T A v = (A^T b)^T v on s-1 stages), `peel` (Lemma 1: Sp_n(p,s) ⇒ Sp_{n+1}(p-1,s-1)), `peel1`, `peel1_iter`, padding `IsG.pad`, moment identities `spMom_succ_div`, `spMom_sub` |
| `RKBound/Order.lean` | rooted trees (`RTree.node : List RTree → RTree`), order, density γ, elementary weights Φ, `HasOrder a b s p` (b^T Φ(t) = 1/γ(t) for all trees with |t| ≤ p); bridge `HasOrder.sp1`: order p ⇒ Sp1 0 p s (spine trees) |
| `RKBound/Main.lean` | hypotheses `Butcher1985`, `StatementA`, `StatementB` (and weaker primed forms); `two_ends` (Butcher's Lemma 6 in spine form); `not_sp1_9_12`; **`stage_bound`**, `stage_bound1`, `no_order9_12stages` |

## Main theorem (proved, conditional on three explicit hypotheses)

```lean
theorem RK.stage_bound (hB85 : Butcher1985) (hA : StatementA) (hB : StatementB)
    (a : Tab) (b : Vec) (s p : ℕ) (hp : 9 ≤ p) (hord : HasOrder a b s p) : p + 4 ≤ s
```

* `Butcher1985 : Prop := ∀ n a b, ¬ Sp n 8 10 a b` (Butcher, BIT 25 (1985) 521–540, as read in
  `analysis/proof/NOTES.md` Sec. 0; not formalized).
* `StatementA : Prop := ∀ m, F m 8 11` ((A), NOTES Sec. 13; not formalized).
* `StatementB : Prop := ∀ n, F n 9 12` ((B), NOTES Sec. 11; not formalized).

These are hypotheses of the theorem, not `axiom`s. `#print axioms RK.stage_bound`:
`[propext, Classical.choice, Quot.sound]`. There are **no `sorry`s** in the project.
`stage_bound1` proves the same from the weaker hypotheses stated with the order-1 condition
(`Sp1`, `F1`).

## Not yet done (manager's checklist)

* Non-vacuity checks (RK4 ∈ Sp1 0 4 4; a point of Sp1 1 3 3 with c ≠ 1, showing `F1 1 3 3` is false;
  a rational order-6 tableau checked with `HasOrder`).
* Items 2-7 of the plan (positivity/Beta infrastructure, Lemmas Red/W/Rank, Sec. 8, tails, (B), (A)).
* Blueprint (`lean/blueprint/`) and the simplification list: not written (paused).
