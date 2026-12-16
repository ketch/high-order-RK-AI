# Brief: independent check of round 1 (statement fidelity and non-vacuity)

You did not write any of this code. The compiler has checked the proofs; your job is what it cannot
check: whether each Lean statement says what the TeX says.

Files: `lean/RKShort/Poly.lean`, `lean/RKShort/Defs.lean`, `lean/RKShort/{Normalize,Residual,Cut,Bridge}.lean`,
`lean/RKShort/Algebra/{Differentiation,Orth,Order8,Order9,AngReal}.lean`. TeX:
`writeup/proof/short_proofs.tex` (read 1–475, 756–930). Plan: `lean/notes/short/PLAN.md`; blueprints
`lean/notes/short/{alg,base}_blueprint.md` (read the code before the blueprints, so the blueprints do not
anchor you).

Check, in this order, and write `lean/notes/short/CHECK-round1.md`:

1. **Definitions** (`Poly.lean`, `Defs.lean`) against TeX 154–346 and 419–431: each definition, line
   by line. Any off-by-one in word lengths or index ranges (`|w| ≤ p-1` vs `w.length + 1 ≤ p`, `j ≥ 2`,
   `j + |w| ≤ k`), any definition that makes a later theorem vacuous or easier (e.g. a space that is
   accidentally too small, an order predicate that is trivially satisfiable), the orientation of
   words (does `T.word w *ᵥ η` equal the TeX's `w𝟙`, with the leftmost letter applied last?), `tau`
   against TeX 162–166 (density of `tau [C, A]` and `tau [A, C]` against the TeX examples 173–174).
2. **Each public theorem**: the TeX statement or display it formalizes (line numbers), and whether
   the Lean statement is equivalent, stronger, or weaker; every hypothesis that is not in the TeX;
   quantifier order; whether `[CharZero K]`, field generality and `ℝ` match the TeX.
3. **Non-vacuity**: in a scratch file in your copy, instantiate the definitions on a concrete small
   example and apply some theorems: e.g. the classical 4-stage order-4 method (`classicalTab`) over `ℚ`
   with `HasOrder 4` (prove it by `decide`/`norm_num` or via the bridge), apply `cut_E`/`cut_F` and
   `hasOrder_iff_rewrite`; check that `OrthTo wt01 2 pi3` holds and that the hypotheses of the
   algebra statements are not contradictory for a trivial reason (e.g. `OrthTo` is satisfiable by a
   nonzero cubic). Save the example as `lean/RKShort_Examples/Round1.lean` (not imported by the
   library root) if it compiles.
4. Notes only (do not fix): unused hypotheses, misleading docstrings, dead code.

Verdict per file: OK / OK with remarks / statement problem (with the fix you propose). Workstation
copy `~/rk_short_chk`, on the cores the supervisor assigns. Do not edit any file outside `lean/notes/short/CHECK-round1.md`
and `lean/RKShort_Examples/`. Final message under 250 words.
