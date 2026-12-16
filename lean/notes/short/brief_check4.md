# Brief: independent check of round 4 (statement fidelity and non-vacuity)

You did not write any of this code. The compiler checks the proofs; your job is what it cannot
check: whether each Lean statement says what the TeX says.

Files to check: `lean/RKShort/{Six,EndOpening,Eight,NineSetup,NineCases,Nine}.lean`. They build on
rounds 1–3, checked in `lean/notes/short/CHECK-round{1,2,3}.md`; read their definitions and the
statements you need (`Support`, `Reflect`, `Prefix`, `Opening`, `OpeningCor`, `Count`,
`Algebra/{Orth,Order8,Order9,Differentiation}`), but do not re-check them.
TeX: `writeup/proof/short_proofs.tex` 756–946 (thm:eight, lem:differentiation, lem:six, thm:nine with
its Steps and cases, cor:surplus, eq:fourteen); read 580–754 for reflection and opening. Blueprints
`lean/notes/short/{eight,six,ninea,nineb}_blueprint.md` (read the code first, so the blueprints do not
anchor you).

Six is fully proved; the other files have frozen statements and their proofs are being written while
you check (bodies may still be `sorry`).

Check, in this order, and write `lean/notes/short/CHECK-round4.md`:

1. **Stage numbering**: every fixed stage in the statements (0-based indices against the TeX's
   1-based stages): `end_opening` (stages `n-3`, `n-4`), `eight_half` (`S.c 3`, `S.c 6`), the
   `NineSetup` fields (`c₄, c₅, c₈, c₉`, `x₆`, `v₇`, `a₇₆`, `c₆, c₇`, supports `6..12`, `1..7`),
   `nine_half_*`, `nine_orth_*`. Off-by-ones here would make a theorem vacuous or false.
2. **Each public theorem**: the TeX statement it formalizes (line numbers), equivalent / stronger /
   weaker; hypotheses not in the TeX and dropped TeX hypotheses (e.g. `v ∈ Ê₃` in `end_row_poly`);
   whether `eight`, `nine`, `HasOrder.*`, `classical_*` state the TeX's theorems (any field of
   characteristic 0; caterpillar conditions); whether `fourteen_count` is eq:fourteen; whether the
   "half" lemmas and `nine_orth_*` conclude exactly the hypotheses of `Order8ClosingStatement`,
   `Order9CaseA76Statement`, `Order9CaseC67Statement`. Is every TeX target of 756–946 covered (except
   lem:differentiation, done in round 1, and the remark on `F_{139²}`)?
3. **Non-vacuity**: the main theorems are lower bounds, attained or not; check them against known
   methods: in a scratch file, apply `classical_eight` / `classical_nine` (or `HasOrder.*`) to a
   concrete method if one with rational coefficients is available in the repository
   (`search/solutions/` has 11-stage order-8 and 13-stage order-9 methods in floating point only —
   then say so; do not try to make them exact). Check that the hypotheses of the intermediate
   lemmas (`NineSetup`, `end_opening`) are consistent, e.g. numerically on the 13-stage order-9 methods
   (dropping one stage is not possible, so say what you can check). Save a compiling example as
   `lean/RKShort_Examples/Round4.lean` (not imported by the library root) if you write one.
4. Notes only (do not fix): unused hypotheses, misleading docstrings, dead code.

Verdict per file: OK / OK with remarks / statement problem (with the fix you propose). Workstation
copy `~/rk_short_chk4`, on the cores the supervisor assigns; sync the current local round-4 files to
it first (re-sync before your final verdict, since proofs are still landing). Do not edit any file
outside `lean/notes/short/CHECK-round4.md` and `lean/RKShort_Examples/`. Final message under 250
words.
