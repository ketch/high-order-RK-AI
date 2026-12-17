# Brief: part joinbp (RKGen round 3, phase 1): blueprint of the four joining lemmas, with an algebraic ORDINARY

Rules: `lean/notes/gen/COMMON.md`. Read `GENERAL_PLAN.md` (§7, §8), `STATE.md`, `linear_blueprint.md` §5 (joining),
`CHECK-round2.md`, and `lean/RKGen/Join.lean`. Sources: CONSTRUCT Theorem 2 (`realization/quadratic/construct/NOTES.md`,
Section 4), ORDINARY (`realization/quadratic/construct/ORDINARY.md`, "Joining", and the "No unit column in F_k"
paragraph), and the limit sketch in `realization/checks/quadratic_construct/CHECK.md` ("Joining", about lines 54–58;
also its "No unit column lies in F_k" paragraph and its test scripts `zproof.py`, `zcheck.py` if present).

Files you own: blueprint `lean/notes/gen/join_blueprint.md`, scripts in `lean/notes/gen/join/`. In this phase **no Lean
file is edited** (the four statements in `Join.lean` are frozen; if one is false or unprovable as written, report it
with a counterexample before anything else).

## Tasks

1. **Algebraic ORDINARY.** The claim: for the joined tableau of `gL_join` (first system scaled by h1, the reflection of
   the second by h2), all η_s ≠ 0 for generic h1, h2 (given FrontB of the second system at e', i.e. no unit column of the
   second part in F_{e'}). The sources argue by a limit h1 → 0 (z_s → X^{-e-1} y_s(t^{e+1})). Write an algebraic version
   usable in Lean: e.g. η_s (times a suitable nonzero power of h1 or a product of (X − h1 c_v)) is a polynomial in h1
   (and h2) whose value or leading/constant coefficient at h1 = 0 is the nonzero number of the limit; hence it is a nonzero
   polynomial, and an infinite field has a point where all these finitely many polynomials are nonzero. Make every step
   explicit: what is η_s as a function of h1, h2; why it is a rational function with the stated denominator; why the
   coefficient is nonzero (FrontB, the coefficient rows B_d, the choice of rows "by adding null rows"); how the node
   conditions (no common node of the two parts; X ≠ 0) are met. If the claim as stated in ORDINARY/CHECK.md does not
   hold, or needs a hypothesis that `gL_join_ordinary`'s frozen statement lacks, **report it to the supervisor at once as
   a candidate gap** (SendMessage to "main") with the evidence.
2. **Test it exactly** (Python, rationals or sympy, quick): build two small pipeline systems (the checks' scripts or
   `lean/notes/gen/check2/` scripts may help; or the Lean definitions, as check 2 did for the endpoint), join them with
   symbolic h1, h2, compute η_s as rational functions, and confirm the polynomial and its nonzero coefficient for a few
   (e, e'); include a negative control (a second system with a unit column in F_{e'}, where some η_s must vanish).
3. **Blueprint** for all four lemmas: `gL_rescale` (D A D⁻¹), `gL_join` (CONSTRUCT Theorem 2: the map φ, the column
   y(q), the operators L', the Sylvester/diagonalization step to a `GTab`, the induction (a), (b)), `gL_join_ordinary`
   (task 1), `gL_linear_joined` (from `gL_linear_system`/pipeline outputs for both parts, FrontB, the stage counts
   `1 + Δ(0,e) + τ(0,e)` and `1 + Δ(0,e') + e'` — check that these are the counts the frozen statement names and that
   the second part's construction gives FrontB). For each: Lean signature, source lines, numbered steps, Mathlib lemmas
   (grep), estimated lines, risks.

Report (under 300 words) when the blueprint and the tests are done, and wait. Workstation copy `~/rk_gen_join`, cores
in your prompt (CPUs 0–15 only are available to this team).
