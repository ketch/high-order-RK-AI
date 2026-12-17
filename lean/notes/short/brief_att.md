# Brief: part att (attainment, round 1): certificate checker, generator, orders 5, 6 (and 8), kernel timings

First read `lean/notes/short/ATTAIN_PLAN.md` (goal, sources, method) and `lean/notes/short/COMMON.md` (rules; the TeX
rules there do not apply to this part, the build and naming rules do). Read Sections 0–1 of
`realization/checks/tools/spancheck/NOTES.md` (the span-closure lemma you will formalize) and skim `spancheck.py` and
`rings.py` there (read-only; never edit that folder).

Files you own (create): `lean/RKShort/Attain/*.lean`, `lean/notes/short/attain/gen_cert.py` (and helpers in
`lean/notes/short/attain/`), blueprint `lean/notes/short/att_blueprint.md`. Helper prefix `att_`. Do not edit any other
Lean file, `lakefile.toml`, or the root `lean/RKShort.lean` (the supervisor adds imports). Existing inputs (exact,
checked by the supervisor with spancheck): `lean/notes/short/attain/{erk5,erk6,erk8,stepanov}.txt` and
`realization/checks/tools/spancheck/inputs/moenius_s13_p9_tower.txt`.

## What to build

1. **Checker** (`RKShort/Attain/Cert.lean`, computable): data of a certificate over a computable arithmetic `R`
   (tableau `A`, `b` with entries in `R`; order `p`; a list `B` of joint vectors `(stage part ∈ R^s, polynomial part
   ∈ R^p)` with grades; for each `E(r)` (grade of r ≤ p−2) and each `M(r, q)` (grade sum ≤ p−1) the coefficients of a
   combination of the vectors of `B` whose grades are at most the target grade; and the leaf vector `(𝟙, 1)` in the span
   of grade 0) and a Boolean `check` that recomputes every `E(r)`, `M(r, q)` from `A` and `B`, compares with the stated
   combinations, and tests `l(r) = 0` for every `r ∈ B`. Design it for kernel evaluation: lists or `Fin`-indexed
   functions with structural recursion, no well-founded recursion, no typeclass-heavy arithmetic in the inner loops
   (explicit operations of a structure are fine). Avoid division in the checker (scale the polynomial part, e.g. store
   k!·coefficient, or use rational constants of `R`).
2. **Soundness statement** (same file or `Sound.lean`), proof `sorry` in phase 1: if `check cert = true` and
   `ψ : R → K` is an evaluation map into a field `K` of characteristic 0 that respects the operations the checker uses
   (and `isZero x = true → ψ x = 0`), then `RK.MHasOrder (Matrix.of fun i j => ψ (A i j)) (fun i => ψ (b i)) p`.
   Choose the exact form; keep it simple, since the supervisor reviews and freezes it.
3. **Arithmetics** (`RKShort/Attain/Arith*.lean`): ℚ (`ψ = Rat.cast`); a quadratic extension `R[y]/(y² − d − e·y)`
   over an arithmetic `R`, with its evaluation map and the proof that it respects the operations (for ℚ(√21), and nested
   three times for Stepanov's tower). Leave ℚ[t]/(F) of degree 8 (Moenius) to round 2, but design so it fits.
4. **Generator** `gen_cert.py`: reads a spancheck input file (rational layout or a tower of quadratic `var` lines),
   computes the certificate exactly (you may import spancheck's `rings.py`/`tabio.py` read-only via `sys.path`, or use
   sympy/fractions), checks it in Python, and writes a Lean data file. The tableau entries in the generated file must come
   from the input file by program, never typed by hand.
5. **Statement file** `RKShort/Attain/Spec.lean` (the supervisor freezes it): `RealStages p : Set ℕ` (the set in
   `ATTAIN_PLAN.md`), the explicit real tableaux of orders 5, 6 and 8 written as readable matrices over ℝ (rationals; for
   order 8 entries `u + v * √21` with `Real.sqrt`) generated from the inputs by a script, and the target statements:
   `MHasOrder` of each tableau, `StrictLower`, and `IsLeast (RealStages p) n` for (5,6), (6,7), (8,11). Each tableau
   definition gets a docstring with its source (file and lines).
6. **Kernel timings** (needed for the plan; report them): time of `decide +kernel` (or the kernel `rfl` route you
   choose) on the checks for orders 5, 6, 8; and, as a timing experiment only (scratch file, not kept), the Stepanov
   order-10 check. For Moenius (order 9), measure the certificate's size in Python (number of vectors, digits) and a
   kernel micro-benchmark of rational arithmetic on numbers of that size, and extrapolate the kernel time.

## Phases

1. Skeleton: everything above except the soundness proof (and the final `IsLeast` proofs may be `sorry`), compiled on the
   workstation, plus the timings and the blueprint (design, statement of soundness, proof plan, risks, estimate). Then
   **stop and report** (under 300 words) and wait for the go-ahead.
2. After the go-ahead: the supervisor may give the soundness proof to another agent; you finish the examples and the
   `IsLeast` theorems. Final report under 250 words with `#print axioms` output.

Rules: `lean/notes/short/COMMON.md`. Kernel checks: if a check needs more than about 25 minutes, `check.sh` stops it (its
timeout); run such a check as your own detached job (`nohup setsid bash -c "ulimit -v 134217728; taskset -c <cores> ..."`,
output and a PID file in your copy) and report. Never use `native_decide`, `Lean.ofReduceBool` or `implemented_by`.
Workstation copy `~/rk_short_att` (built through round 5), cores given in your prompt.
