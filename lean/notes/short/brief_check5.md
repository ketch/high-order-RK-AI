# Brief: independent check of round 5 (statement fidelity and non-vacuity)

You did not write any of this code. The compiler checks the proofs; your job is what it cannot
check: whether each Lean statement says what the TeX says.

Files to check: `lean/RKShort/{Situation,SitTr,SitMin,SitNoEig,SitEig,OneStep,Two,TypeZero,General,
Higher}.lean` (`Situation.lean` was written by the supervisor; check it like the others). They build
on rounds 1–4, checked in `lean/notes/short/CHECK-round{1,2,3,4}.md`; read their definitions and the
statements you need, but do not re-check them.
TeX: `writeup/proof/short_proofs.tex` 1076–1325 (thm:general, lem:typezero, thm:higher, the three
situations and facts (a)–(d), lem:onestep, lem:two, the count); read 580–946 as needed. Blueprints
`lean/notes/short/{sit,sit2,two,tz}_blueprint.md` (read the code first).

Some proofs are still being written while you check (bodies may be `sorry`).

Check, in this order, and write `lean/notes/short/CHECK-round5.md`:

1. **`Situation.lean`**: does `structure Sit` capture the TeX's situations (i)–(iii) and facts
   (a)–(d) faithfully (relevant stages via `s0`, `restrFrom`, `relAnn`; index ranges `k ≤ p - 1`,
   `5 ≤ k ≤ p - 5`; eq:resid for `j ≥ 1`)? Is any field stronger than what the TeX proves in some
   situation (which would make a constructor unprovable or a theorem easier)? Is any field so weak
   that `lem:two` could not follow?
2. **Constructors** (`exists_sit`, `exists_sit_noEig`, `exists_sit_eig`, `exists_moved`,
   `exists_sit_last`, `SitTr` definitions): do they build the TeX's situations (transpose and reverse:
   `trA = Π Aᵀ Π`, `trD = Π(I − C)Π`, `trZ = Π bᵀ`, `trF k = Π F̂_k`)?
3. **Each public theorem**: TeX statement and lines; equivalent / stronger / weaker; hypotheses added
   or dropped (e.g. `onestep` without `F_k ≠ 0` and with `k ≤ p − 1`; `Sit.typezero` with `δ₀ ≠ 0`);
   whether `general` (`(3p+1)/2 ≤ n` for `p ≥ 11`) and `higher_even`/`higher_odd` (`5q ≤ n + 11`,
   `5q ≤ n + 8`) state thm:general and thm:higher, and the `HasOrder`/`classical` versions. Is every
   TeX target of 1076–1325 covered (tab:higher is a table of values, not a target)?
4. **Non-vacuity**: show in a scratch file that a `Sit` exists for a concrete small example if cheap,
   and that the hypotheses of `typezero` (`b μ̂₁ ≠ 0`, `ker A ∩ ker(I − C) = 0`) and of
   `exists_sit_eig` can each hold for some minimal-looking tableau (you may use non-minimal examples
   for the parts that do not need minimality; say what you check). Save a compiling example as
   `lean/RKShort_Examples/Round5.lean` (not imported by the library root) if you write one.
5. Notes only (do not fix): unused hypotheses, misleading docstrings, dead code.

Verdict per file: OK / OK with remarks / statement problem (with the fix you propose). Workstation
copy `~/rk_short_chk5`, on the cores the supervisor assigns; sync the current local round-5 files to
it first (re-sync before your final verdict, since proofs are still landing). Do not edit any file
outside `lean/notes/short/CHECK-round5.md` and `lean/RKShort_Examples/`. Final message under 250
words.
