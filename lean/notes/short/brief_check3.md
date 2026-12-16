# Brief: independent check of round 3 (statement fidelity and non-vacuity)

You did not write any of this code. The compiler checks the proofs; your job is what it cannot
check: whether each Lean statement says what the TeX says.

Files to check: `lean/RKShort/{Support,Triangular,Reflect,Prefix,Opening,OpeningCor}.lean`, and the
round-3 cleanups in `lean/RKShort/{Growth,Count}.lean` (helpers `cnt_F_mono`/`cnt_Fhat_mono` removed in
favor of `pair_F_mono`/`pair_Fhat_mono`; a docstring of `IsMinimal.order5`). They build on rounds 1–2
(`Poly`, `Defs`, `Normalize`, `Residual`, `Cut`, `Bridge`, `Pair`, `Sep`, `Delete`, `Minimal`, `Growth`,
`End`, `Count`), checked in `lean/notes/short/CHECK-round{1,2}.md`; read their definitions, but do not
re-check them.
TeX: `writeup/proof/short_proofs.tex`: reflection 580–625, the first five stages 627–754 (lem:prefix,
lem:opening, cor:g, cor:five-stage-orthogonality), and the remark on triangular C, 1343–1344 (read
154–578 for definitions as needed). Blueprints `lean/notes/short/{refl,pre,open}_blueprint.md` (read
the code first, so the blueprints do not anchor you).

Prefix is fully proved; Triangular, Reflect, Opening and OpeningCor have frozen statements and their
proofs are being written while you check (bodies may still be `sorry`).

Check, in this order, and write `lean/notes/short/CHECK-round3.md`:

1. **New definitions**: `Support.lean` (`SupportedOn` with TeX stage numbers from 1, `restrH`,
   `Annihilates`) against TeX 629–630; `Triangular.lean` (`triWord`, `triA`, `triC`, `triEta`, `triB`)
   against TeX 1343–1344 (does `triWord` multiply in the same order as `GTab.word`?); `Reflect.lean`
   (`revMat`, `reflVec`, `GTab.refl`, `reflAppend`, `reflWord`, `reflExpr`) against eq:reflection
   (586–590) and the proof (600–619). Off-by-ones in stage numbers and index ranges.
2. **Each public theorem**: the TeX statement it formalizes (line numbers), equivalent / stronger /
   weaker; every hypothesis not in the TeX and whether the TeX uses it tacitly; hypotheses the TeX has
   that were dropped (e.g. `1 ≤ r ≤ n` in Prefix; `v ∈ Ê_k` in `five_stage_orth`) and whether the
   statement is still true and still the TeX's claim; how `ξ` is tied to `lem:opening` in the
   corollaries; whether `OrthTo (X * (X - C ξ)) 2 ω` is the TeX's conclusion of
   cor:five-stage-orthogonality. Is every TeX target of 580–754 and 1343–1344 covered?
3. **Non-vacuity**: in a scratch file in your copy, (a) apply `GTab.refl` and some reflection
   theorems to a concrete tableau satisfying D(1) over `ℚ` (e.g. the classical 4-stage order-4
   method via `classicalTab`; check D(1) first), and (b) check that the hypotheses of
   `IsMinimal.opening` are not contradictory for a trivial reason (e.g. that `dim F_j = j − 1`,
   `j ≤ 4`, is consistent with `8 ≤ p` is not something you can exhibit cheaply, since no minimal
   order-8 tableau is known in closed form; say what you can check, e.g. that the opening's
   conclusions hold for the stage data of a known order-8 method, or that the hypotheses are
   satisfiable by a non-minimal example for the parts that do not need minimality). Save a
   compiling example as `lean/RKShort_Examples/Round3.lean` (not imported by the library root).
4. Notes only (do not fix): unused hypotheses, misleading docstrings, dead code.

Verdict per file: OK / OK with remarks / statement problem (with the fix you propose). Workstation
copy `~/rk_short_chk3`, on the cores the supervisor assigns; sync the current local round-3 files to
it first (re-sync before your final verdict, since proofs are still landing). Do not edit any file
outside `lean/notes/short/CHECK-round3.md` and `lean/RKShort_Examples/`. Final message under 250
words.
