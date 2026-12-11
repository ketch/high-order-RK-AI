# Review of the techniques used in this project, and their value for the open goals

Date: 2026-12-11. Written by a research-strategy agent for the realization supervisor, at the user's request.
Not checked by anyone else. This is a review of the record, not new mathematics.

**How to read this.** Statements marked **[R]** are what the project record shows; each cites a FINDINGS item
("F n" = item n of `FINDINGS.md`), a file, or a commit. Statements marked **[J]** are my judgment, with a
confidence (high / medium / low). I read `README.md`, `stage_bounds.md`, all 173 items of `FINDINGS.md` (items
89-148 in shortened form), `FUTURE_TASKS.md`, `MANAGER_STATE.md`, `realization/SUPERVISOR_STATE.md`,
`realization/PLAN.md`, `TEAM_RULES.md`, `one_more/LEADS.md`, the headers and status tables of the notes in
`realization/one_more/`, `growth_measure/`, `growth14/`, `moderate/explicit10, 11, 14, 32`, `superlinear/PROOF.md`,
both files in `realization/connections/`, `lean/README.md` and `lean/SUPERVISOR_STATE.md`, several notes in `cgpt/`
and `analysis/`, and `git log`. I did not read the proofs themselves, the programs, or most of `search/` and
`writeup/`; where a statement depends on those, it is quoted from the summaries.

**Notation.** (p, s) = (order, stages). S(p) = least number of stages of an explicit Runge-Kutta (RK) method of
order p. A, b, c = A1, C = diag(c): the tableau. A *word* is a product of letters A and C. The *caterpillar*
(or spine) conditions of order p are b w 1 = (exact value) for all words w of length at most p-1; they are the
order conditions for linear problems y' = M(t)y (F 14, F 34). J = integration from 0, t = multiplication by t.
E_k = span of the columns w1 with |w| <= k; F_k = the columns in E_k whose polynomial w(J,t)1 is zero ("stage
errors" or "defects"); d_k = dim F_k. An *end* of a method is its first or (after reflection) last block of
stages. DIRK = diagonally implicit RK. Labels used in the project notes: [P] proved by hand, [X] exact
computation over Q, [M] computation modulo primes, [N] numerical.

---

## 1. Where the goals stand

[R] From `README.md` and `stage_bounds.md` (2026-12-10/11):

| goal | state |
|---|---|
| S(p) for p <= 13 | known: 13, 15, 17, 19, 22 at p = 9..13 (F 29/40, 41, 42 + Zhang, 67, 71) |
| order 14 | 24 or 25 (lower F 49; method F 74). Nonexistence of 24 for linear problems: large case analysis, not finished (`cgpt/order14-24/`, `one_more/order14_24_branches/`, `order14_24_finish/`) |
| order 15 | 27 or 28 (F 49, F 82). 27: undecided; tableaux for linear problems exist over the field with 31 elements and do not lift (`one_more/order15_27c/`) |
| order 16 | 30 or 31 (F 151, F 137) |
| orders 17, 18, 19 | 33-35, 36-39, 39-43 (F 166, 164, 163; F 145, 148, 149) |
| orders 20-32 | gap 5 at order 20, growing to 40 at order 32 (README table) |
| general lower bound | about 3 per order (6q-18 at p = 2q), then d_(k+2) >= d_k + 7 for k >= 37 (F 163, 173) |
| asymptotics | 0.236 p^(3/2) <= S(p) <= 0.667 p^(3/2) to leading order (F 50, 55) |
| DIRK | minimum known at orders 14, 15 (20, 23); 25-26 at 16, 28-29 at 17 (F 70, 75, 81, 93) |
| effective order | S_eff(6) = 6; S_eff(7..9) <= 8, 10, 12 numerically; only S_eff(p) >= p proved (F 171) |
| parallel | P(7) = P(8) = 2 numerically (F 169) |

[R] Timeline from `git log` (530 commits): 2026-12-02 start; 12-03/04 numerical searches and the first proof
of s >= p+4 (215 commits); 12-04/05 Lean; 12-07 the dimension-count framework and the p^(3/2) bounds; 12-08
(220 commits) constructions at orders 12-31 and exact existence proofs; 12-09/10 lower bounds at orders 16-30,
side problems (parallel, effective order), order 32.

---

## 2. The techniques, one by one

### T1. Random-start numerical least-squares search on the full order conditions (with reduced parametrizations)

- **Used for [R]:** finding methods at (9,13), searching (9,12), (10,14), order 11 with 17-23 stages
  (2026-12-02 to 12-04). Solvers: MINPACK, the project's own Levenberg-Marquardt (LM), NonlinearSolve.jl LM
  with geodesic acceleration; evaluators `rkjit`, `TriJacRev`, the `fast` kernel (project `CLAUDE.md`).
- **Produced [R]:** new (9,13) methods, including one outside the Khashin pattern and points on 8-dimensional
  families (F 1, 2); the solver comparison (geodesic LM: 13/150 against 1-2/150 at (7,9); 36 against 16 of 2400
  on Stepanov's design, F 11); order-11 methods with 21, 20, 19, 18 stages (F 17, 20, 25).
- **Cost and failures [R]:** 0 successes in 31,258 + 90,000 + 10,700 starts at (9,12) and its linear version
  (F 13, 16, 19; 171 CPU hours for F 19 alone); 0 in 73,818 starts on 18-stage designs obtained by deleting a
  stage (F 23); 0 in about 14,000 starts at 17 stages for order 11 (F 26), where Zhang's 17-stage method exists
  (F 31). Near-misses with growing coefficients occur whether or not a solution exists (F 9); F 44 explains
  this: confluent tableaux (Jordan blocks of C) satisfy all conditions with one stage fewer. "Successes" with
  nearly confluent stages did not refine (F 18).
- **Assessment [J, high confidence]:** this was the right tool in the first two days and produced the first
  records, but it has two structural limits that the record shows clearly. (i) A null result is not evidence:
  the search missed an existing 17-stage method and "found" decreasing residuals for systems proved empty.
  (ii) The number of conditions grows too fast: all records from order 12 on came from structured constructions
  with 2 to 25 remaining equations (T7, T8), not from least squares on thousands of conditions. Future value:
  **low for the stage-count goals at order >= 12**; still useful as a tool inside structured constructions
  (solving the small remaining systems) and for side problems at low order (effective order, parallel: F 169,
  171 were found this way). The fast evaluators matter only where this kind of search is still used.

### T2. Structured "design" searches (prescribed nodes, stage orders, zero patterns, split pairs)

- **Used for [R]:** order 11 with 18-21 stages (`search/hi/`, `designs_hi.py`): Lobatto or Radau nodes,
  prescribed stage-order openings, doubled nodes ("split pairs", an idea from a ChatGPT review, F 25).
- **Produced [R]:** numerical (11,18) methods at a rate of about 1 in 3,200 starts (F 25), then an exact
  18-stage method of order 11 in the Lobatto-7 number field by continuation, 4000-digit refinement, and lattice
  reduction (F 30).
- **Stalled [R]:** every 17-stage design failed (F 26); the 19-stage exact construction stopped at a core of 2
  equations in 2 unknowns (F 20). The result was superseded the same day by Zhang's 17-stage method (F 31).
- **Assessment [J, medium-high]:** a design fixes what the designer already believes about the structure.
  It worked when the structure was close to a published one (Stepanov's), and failed to find the next stage
  count because the needed structure was different. The later constructions (T7) replaced guessed designs by
  structures *derived from the lower-bound proof*, which is why they reached the lower bound at orders 12 and
  13. Future value: **low as a stand-alone method**; the exact-recognition tools (LLL in a known node field)
  remain useful where a method lies in a small number field.

### T3. Stage removal, projected deletion, and study of near-misses

- **Used for [R]:** trying to pass from s to s-1 stages: (9,13) to (9,12) (F 12: 66 high-precision runs),
  order 11 from 19 to 18 and 18 to 17 (F 23, 26), deletion paths.
- **Produced [R]:** no method. Side results: the runs end at singular strata of the solution set (dimension 8
  points, F 12) or at coalescing stages with large opposite weights.
- **Assessment [J, high]:** never succeeded in this project, and F 8 gives the reason: family dimension at
  the minimal stage count is positive at every order where the minimum is known, so freedom is no sign that a
  stage can be removed. Future value: **very low**.

### T4. Direct Groebner bases on the full or spine systems (msolve, Singular)

- **Used for [R]:** nonexistence at (5,5), (6,6), then Sp(7,8), Sp(8,10), (9,12) branches (2026-12-03/04).
- **Produced [R]:** small barriers modulo primes (F 4); nothing at the sizes that mattered: Sp(7,8) did not
  finish at 32-51 GB (F 13, 15); branch systems with 30-67 unknowns ran out of memory at 24-32 GB, and single
  runs at 128 and 150 GB were stopped without result (F 22, 24, 27; `FUTURE_TASKS.md`, memory table).
- **Tool defects found [R]:** msolve's "characteristic 0" answer is a single-prime answer (F 4); msolve misreads
  parentheses and, in version 0.11.0, coefficients >= 2^31 over prime fields (project `CLAUDE.md`; audit
  `realization/checks/msolve_audit/AUDIT.md`: 3 of 85 rerun inputs changed, no committed result affected);
  Singular's `verifyGB` crashed three times on one input and left 189 orphaned processes
  (`SUPERVISOR_STATE.md`, 2026-12-10).
- **Assessment [J, high]:** on raw systems this failed completely and is not worth retrying with more memory:
  the hand proofs that replaced it (F 27-29, then F 39-42) needed eliminations of seconds to minutes. Groebner
  bases are valuable **only after** a structural reduction has left a system in a few unknowns (T6, T8), and
  then mostly as [M] evidence plus an exact certificate over Q.

### T5. Butcher-style case analysis with weights (1-t)^n: peeling, "two-kill", moment coordinates, right cuts

- **Used for [R]:** the first proof that order 9 needs 13 stages and s >= p+4 for p >= 9 (2026-12-03/04):
  reduction to statements (A), (A'), (B) (F 15), moment coordinates and weight classification (F 21, 22), new
  lemmas Red, Rank, W (F 24), right-cut proofs proposed by ChatGPT and checked here (F 27-29), characteristic-0
  version (F 32), written proof (F 35), Lean formalization (T13).
- **Cost [R]:** about two days, many out-of-memory runs (T4), one false reduction ("G(cubic;6,6) is empty",
  refuted by an exact witness from a ChatGPT review, F 22).
- **Superseded [R]:** three days later the short proofs from the dimension count gave the same bounds at
  orders 8-10 by hand (F 39-41), and ceil(3p/2) for p >= 11 (F 42). The long proof keeps one thing the short
  one lacks: the weighted statements at (9,12) (F 40).
- **Assessment [J, high]:** historically important (it produced the lemmas about cuts and the habit of
  independent checks), but as a method it is dominated by T6. Future value: **low**, except that the weighted
  conditions (general n) are the natural language for induction on the order, which T6 has not used since.

### T6. The dimension-count framework: E_k, F_k, pairing of rows and columns, pivots, cuts, reflection

This is the central method of the project.

- **Origin [R]:** Zhang's counting method (credited in F 36 and in the preamble to F 37-45), rebuilt for
  caterpillar conditions only (F 36, 37).
- **Produced [R], all by hand and each checked independently:** ceil(3p/2)-1 (F 37); short proofs at orders
  8, 9, 10, 11 (F 39-42); order 12 >= 19 and order 13 >= 21 (F 46-48); the growth lemma d_(k+1) >= d_k + 2,
  giving about 5p/2 (F 49); superlinear growth, Theorem 1 with the lemma "C diagonalizable, A nilpotent,
  CA - AC = A^2 implies A^2 = 0" (F 50); DIRK bounds (F 58); nonnegative methods (F 61); the same framework
  turned around gives constructions (T7). Items 37-53 are all dated 2026-12-07: one day.
- **Why it works [J, high]:** it replaces 2^(p-1) polynomial equations by linear algebra on a few spaces whose
  dimensions must fit into s stages, and it localizes what remains to a handful of polynomial identities in
  one variable (Lobatto nodes, valuations at a prime, positivity of an integral). F 44 shows these last
  arithmetic steps are necessary: over some finite fields tableaux with one stage fewer exist.
- **Limits [R]:** (i) it uses only linear problems, so it cannot exceed S_lin(p), and F 52/53 show
  S_lin(p) <= about (2/3)p^(3/2); where tableaux for linear problems exist with fewer stages (DIRK order 16
  with 25, order 17 with 28: F 76, 167) the nonlinear conditions are needed. (ii) Each improvement of the
  general bound has needed a longer case analysis than the last (T9).
- **Assessment [J, high]:** by far the most productive idea for lower bounds: every lower bound in the README
  table comes from it. Future value: **high**, but with diminishing returns per unit of effort in its present
  hand-proof form; see T9 and Section 4.

### T7. "One stage beyond nonexistence": constructions derived from the equality case of the lower bound

- **Idea [R]:** keep the structure that the nonexistence proof forces, and find which equation the extra stage
  makes solvable (`one_more/LEADS.md`; started from `cgpt/lower-bound-slack-constructions.md`). Solve the
  conditions for linear problems first (splitting criterion, Theorem J, F 60), then the few remaining
  nonlinear ones: defects of low degree are put on zero-weight stages, and a lemma shows that the linear
  conditions plus 3 to 8 scalar equations imply all rooted trees (F 67, 71, 74, 82).
- **Produced [R]:** S_lin(12) = 19, S_lin(13) = 22 (F 60, 63); S(12) = 19, S(13) = 22 (F 67, 71); order 14
  with 25, order 15 with 28, order 16 with 31, order 17 with 35 (F 74, 82, 95, 132); DIRK orders 14-17 with
  20, 23, 26, 29 (F 70, 75, 81, 93); practical 19-stage order-12 methods (F 72). All on 2026-12-08, and every
  one improved on the best count known to the project before (Zhang's stated 20, 23, 26, 31, 34, 38).
- **Cost [R]:** small: remaining systems of 2-25 equations, solved numerically then certified (T10).
- **Where it stops [R]:** it reached the lower bound at orders 12, 13 (explicit) and 14, 15 (DIRK) only. At
  order 14 with 24, 15 with 27, 16 with 30 no structure was found (F 74, 82; `one_more/order16_30b/`).
  The method cannot say whether that is because no method exists.
- **Assessment [J, high]:** the single most effective idea for upper bounds near the minimum, and the clearest
  case of lower-bound and upper-bound work feeding each other. Future value: **high wherever a new lower-bound
  argument determines the equality structure** (orders 16-19 now have such arguments: F 151, 164, 166, and
  `one_more/order19_39/`), **medium** otherwise.

### T8. Two-part constructions for moderate and large orders (dense predictor + linear correction), and the pipeline

- **Idea [R]:** Moenius's linearization (the correction of a dense approximation of order k is a linear problem
  up to order about 2k, F 54) combined with the project's constructions for linear problems (F 52, 53), reuse
  of stages (Zhang), Theorems E and F (F 56, 68), "preparing integrals in reverse order of need" (F 87, 90).
- **Produced [R]:** the asymptotic upper bound (2/3)p^(3/2) + 4p (F 55); rational methods of orders 10-14 and
  modular ones to order 100 (F 56); then a long sequence of numerical records at orders 17-32, each one or two
  stages better than the last (F 66, 90-91, 97-110, 114-121, 124-136, 140-144, 152, 156, 162, 170), and exact
  versions by ChatGPT (T12).
- **Cost and failures [R]:** this consumed most of 2026-12-08 (F 83-162). Gains became small and expensive:
  the last improvements needed group-by-group solvers with pools of partial solutions, hours per zero
  (`moderate/explicit10/`, F 152: 2.7 hours on one core); two forms of the equations had false zeros and one
  subsystem used in four successive notes was singular at every solution (`moderate/explicit10/NOTES.md`
  Section 2, `explicit11/NOTES.md` Sections 3, 5); eight searches for order 31 with 106 stages aborted
  (`SUPERVISOR_STATE.md`, item 9 of the night report); coefficients reach 1e20 to 1e38 (F 128, 162, 170).
  From order 18 on, the both-ends structure of T7 beat the two-part structure (F 142, 144).
- **Assessment [J, medium-high]:** it settled the asymptotic rate and gave the first methods at orders 15-32,
  which is valuable. But for p >= 20 the gap to the lower bound is 5 to 40 stages, and saving one stage at a
  time by hand-tuned variants does not change that picture. Future value: **medium for the asymptotic
  constant** (a better pipeline would lower 0.667), **low for further single-stage records at orders 20-32**
  unless a structural idea changes the count by more than one or two. [J, medium] The better investment at
  orders 18-25 is to extend the both-ends structure of T7, which the record shows saved 1 stage at 18 and 19
  over the two-part structure and matches the DIRK constructions.

### T9. Sharper general lower bounds by event counts and case analysis (growth9b to growth13, step_two)

- **Idea [R]:** classify stages by their order (the largest k for which the stage adds nothing new to F_k), and
  count how many independent rows can occur before the first row that acts as zero on polynomials; exclude
  small increments (g, h) of d_k over two degrees for k above a threshold N(g, h) (F 51, 153, 157, 160, 161,
  163, 165, 173). Programs compute the resulting stage bounds (`growth9b/count9.py`, `growth13/count13.py`).
- **Produced [R]:** the general bound moved from 5q-11 to 6q-18 (p = 2q) in three days, and 349 at order 100.
  F 173 obtained 44 improved orders with no new lemma, only by combining six checked lemmas in one count.
  `growth14/NOTES.md` computes the gain of hypothetical lemmas before proving them (best: hypothesis H1, not
  proved).
- **Cost [R]:** each step is a long hand proof with two independent checks; every one of F 160, 161, 163, 165
  had a gap or misquoted formula found by the checkers (all closed).
- **Assessment [J, medium-high]:** steady, predictable progress, about +1 stage at many orders per lemma. Two
  observations. (i) The combination step (F 173) and the "gain before proof" computation (growth14) are cheap
  and should always come first. (ii) The method is a sequence of ad hoc local lemmas; nothing in it approaches
  the factor 2 sqrt 2 between the constants (`FUTURE_TASKS.md`, first High item). Future value: **high for
  "about 3.5 per order from a small degree"** (the second High item), **low for the asymptotic constant**
  without a new counting idea.

### T10. Both-ends exclusion proofs at a single order (equality forces the dimensions at both ends)

- **Produced [R]:** order 16 >= 30 (F 150, 151), order 18 >= 36 (F 164), order 17 >= 33 (F 166): by hand to
  a few small polynomial systems, then exact linear algebra over Q (a monomial that cannot vanish is a
  combination of the equations; minutes of computing). Each checked two or three times.
- **Not finished [R]:**
  - *Order 14 with 24 stages* (linear problems): twelve notes `one_more/order14_proof` to `order14_proof12`
    on 2026-12-08, an enumeration over 24 primes (pairs of halves exist only modulo 19,
    `order14_enum/NOTES.md`), then a new case structure by ChatGPT (`cgpt/order14-24/README.md`, 93 kB) with
    branches delegated back. State on 2026-12-11: A-B excluded; branch 2 and one A2 case excluded; branch 1
    excluded orbit by orbit with completeness resting on an exact Groebner basis reconstructed from 1200
    primes whose verification had run 25 hours without output; A2 mixed and regular/regular reduced to proving
    orders of vanishing 240 and 833 at w = 0, 1 in characteristic 0; all seven B-B pairs finite but not
    excluded (`SUPERVISOR_STATE.md`; `order14_24_finish/NOTES.md`). Two agents ended at 700k and 320k tokens
    of context.
  - *Order 15 with 27*: tableaux exist modulo 31 (confirmed by the supervisor) and do not lift to 31^2; the
    agent recommends not to continue the list of about 100 eliminations (`order15_27b`, `order15_27c`).
  - *Order 16 with 30*, *order 19 with 39*: stopped (`order16_30b`, `order19_39`: "much longer than for order
    18").
- **Assessment [J, medium-high]:** the method works when equality in the count forces the dimensions at *both*
  ends and the middle is short (orders 16, 17, 18: the stages 16 to 20 "belong to both ends", F 164). It
  becomes a very large case analysis when equality leaves several types of ends (order 14: types A/B, states
  I/II alpha/beta/gamma) and when the residual systems have genuine solutions modulo small primes (order 15).
  The order-14 effort is the most expensive unfinished item in the project and its remaining steps are of a
  different kind (multiplicities at endpoint fibres, verification of a very large basis) from those that
  succeeded. Future value: **medium**: worth finishing order 14 if the remaining pieces can be closed by a
  different certificate (see `NEW_APPROACHES.md`, idea 1), **low** for repeating the same style at orders 15
  and 19.

### T11. Enumeration and construction over finite fields

- **Used for [R]:** (a) evidence about existence: all ends and pairs of ends over F_q (`order14_enum`: 24
  primes; `order15_27`: 13 primes; `order16_30`: 12-17 primes); (b) searches for counterexamples to lemmas on
  small blocks (F 153, 161, 163, 165); (c) building methods exactly modulo a prime and testing all trees
  (F 52, 53, 56, checks in `checks/quadratic/`, `checks/nonlinear/`); (d) showing that the last arithmetic
  step of a proof is needed (F 44).
- **Results [R]:** (c) and (d) were decisive and cheap. (a) gave correct signals where it could be compared
  (order 12 with 19: 6 to 25 pairs at every prime) but also artifacts: the modular pairs at order 15 were
  partly "artifacts of merged end lists" (`SUPERVISOR_STATE.md`), and a tableau that exists modulo 31 need not
  exist in characteristic 0 (`order15_27c`). `order16_30b` shows the good use: the primes at which special
  ends appeared (23, 59; 17, 37, 41, 73) are exactly the prime factors of resultants of the exact equations.
- **Assessment [J, high]:** very good value as a *guide and a falsifier* (which cases are generic, which
  primes are exceptional, whether a lemma can be true), never as a proof. `connections/NOTES.md` Section 3.3
  states the reason (only finitely many exceptional primes, not known in advance). Future value: **high as
  support**, and the unbuilt exhaustive enumeration of the one-end game modulo small primes
  (`growth_measure/NOTES.md`, item 5) is the most direct way to learn the true small values of d_k.

### T12. Existence proofs: interval or ball arithmetic (Krawczyk), exact number fields, rational constructions

- **Produced [R]:** existence of exact real algebraic methods at orders 12-27 for explicit methods and 14-17
  for DIRK (F 60, 63, 67, 68, 70, 71, 74, 75, 81, 82, 93, 137, 138, 141, 145-149, 154, 155, 158, 159); exact
  methods in a degree-8 field (F 30, 83-89, 96); rational methods (F 56, 62).
- **Pattern [R]:** a hand lemma reduces all trees to the linear conditions plus a few scalar equations; one or
  two regular square systems (3 to 25 equations) are enclosed by Krawczyk's test; certificates run in seconds
  (F 93: 8 seconds) and perturbed systems are refused (F 93).
- **Assessment [J, high]:** reliable and cheap once the reduction lemma exists; it failed nowhere in the
  record. Not done: orders 28-32 (numerical only; the user decided high precision is enough above 30 stages,
  `FUTURE_TASKS.md` 8b). Future value: **routine, high reliability**; it is not a bottleneck for any goal.
  The same tool has not been used for *nonexistence* except in the nonnegative order-6 proof (F 73: dual
  certificates on several thousand boxes), which suggests a use discussed in `NEW_APPROACHES.md`.

### T13. Lean formalization

- **Produced [R]:** Butcher 1975 and 1985 and s >= p+4 for p >= 9 over fields of characteristic 0, and
  s_min(9) = 13, without `sorry`, standard axioms (`lean/SUPERVISOR_STATE.md`; commits of 2026-12-04/05; about
  31,700 lines in `lean/RKBound/`). The blueprints found two errors in Butcher (1975) and misprints in Butcher
  (1985) (`lean/SUPERVISOR_STATE.md`). Zhang's Lean results were built and checked (F 31).
- **Since then [R]:** nothing after 2026-12-05 is formalized; every later item says so (F 37-173).
- **Assessment [J, medium]:** it gave certainty for the one theorem it covers, at high cost, and that theorem
  was superseded as a bound within three days (F 40-42). For the goals listed in the task it has **low direct
  value**; its value is for publication. If formalization resumes, the short proofs (orders 8-11 and the growth
  lemma, F 39-42, 49) are far shorter targets than the proof that was formalized.

### T14. Independent double checking

- **Rule [R]:** two checks before a commit (`SUPERVISOR_STATE.md`); one line by line, one "from the statements"
  with its own code; about 90 check folders in `realization/checks/`.
- **What checks caught [R]:** a wrong statement about D(1) (F 5); the single-prime nature of msolve's answers
  (F 4); a false reduction (F 22); a wrong novelty claim (F 34); gaps in growth10, growth11, growth12, DIRK
  lower3 (F 160, 161, 163, 165); a false numerical claim in the survey, refuted by a method the checker found
  (F 168); a missing credit to Butcher 1972 and two false theorems in Butcher 2016 (F 172); a hidden cap in a
  counting program (F 173). Checkers also improved results: the constant in Theorem 1 (F 50), Lemma E (F 47),
  the extension to all (g, h) (F 157).
- **Assessment [J, high]:** indispensable. With hand proofs written by agents in hours, roughly every second
  lower-bound proof had a real gap. No published claim of the project should rest on fewer checks than now.
  The "from the statements" style found more (F 168, 157) than rereading.

### T15. Delegation to ChatGPT

- **Produced [R]:** the right-cut proofs of (A'), (B), (A) (F 27-29); exact witnesses that refuted a reduction
  (F 22); the caterpillar three-halves note (F 37); slack constructions and cut lemmas (`one_more/LEADS.md`);
  exact methods at orders 18-31 and existence proofs at 16-27 (F 83-89, 92, 96, 112, 113, 122, 123, 137, 138,
  141, 145-149, 154, 155, 158, 159); third checks of lower bounds (F 151, 153, 160); the order-14 case
  structure.
- **Limits [R]:** token limits interrupt work (`SUPERVISOR_STATE.md`: "out of tokens until this evening");
  its code lacked a check that a second agent added (`order14_24_finish/NOTES.md`); its notes are "kept for
  the record; not all of them were checked" (`README.md`).
- **Assessment [J, high]:** a second, differently trained prover was one of the most effective resources: the
  key idea at three turning points (right cuts, split pairs/coupled defects, slack constructions) came from
  it and was verified here. Future value: **high**, used as now: precise prompts, everything rechecked.

### T16. Use of the literature and of external results

- **Record [R]:** Zhang's repository supplied the counting method, the 17-stage order-11 method, dense blocks
  used in the constructions, and the DIRK targets (F 31, 33, 36, 58, 59, 115); Moenius supplied the
  linearization idea and the p^(3/2) theorem one day before the project's (F 50, 54); Stepanov, Cooper-Verner,
  Khashin supplied seeds (F 66). Novelty claims had to be corrected twice (F 34: Kennedy-Carpenter and Verner;
  F 172: Butcher 1972), and the history agent noted that `stage_bounds.md` ignores Butcher 1975 and Ono 2006
  (`SUPERVISOR_STATE.md`). Several classical papers are still unread (F 168, 169).
- **Assessment [J, high]:** external ideas were decisive at least three times. The recurring weakness is
  prior-art search for side results (linear problems, subgroups, parallel methods). Before any side result is
  presented as new, the unread papers listed in F 168/169 and `connections/NOTES.md` Section 9 should be read.

### T17. Transfer of the framework to other classes

- **Produced [R]:** DIRK lower bounds and minimal methods (F 58, 65, 70, 75, 157, 165); SDIRK p^2/8 (F 57);
  nonnegative methods: minima 7 and 10 at orders 5 and 6, growth p^3 log p (F 61, 62, 69, 73); continuous
  methods 2p-1 (F 45); parallel methods (F 168, 169); effective order (F 171, 172).
- **Assessment [J, medium]:** cheap, mostly successful, and each transfer was done in a day. They do not
  advance the listed goals, except that the DIRK work fed back into explicit methods (the both-ends structure
  at orders 18, 19 "came from comparing the dimensions of the defect spaces of explicit and DIRK methods",
  F 142). Effective order is the one side problem with a sharp open question and no lower-bound tool
  (only S_eff(p) >= p, F 171).

### T18. Organization and infrastructure

- **Record [R]:** one committing supervisor, state files, labeled statements ([P], [X], [M], [N]), per-agent
  folders, memory caps and core assignments. Failures: a laptop out of memory (project `CLAUDE.md`), the
  zsh `noclobber` trap, a job killed by a pattern match, jobs dying with the ssh session
  (`MANAGER_STATE.md`), agents exhausting their context (700k, 790k tokens, `SUPERVISOR_STATE.md`), commands
  refused by the permission check mid-task (`order14_proof8`, `explicit10`).
- **Assessment [J, medium]:** the labels and the two-check rule are what make the record usable. The main
  recurring loss is long single-agent case analyses that end at the context limit with work in progress
  (order 14 parts 6, 8; order 16 with 30); splitting such tasks by case from the start would avoid it.

---

## 3. Patterns in the record

1. **[R/J] Structure first, computation last.** Every success has the form "hand reduction to a few unknowns,
   then a small exact or interval computation": F 29 (12 eliminations in two unknowns), F 164/166 (twelve
   cases of exact linear algebra), F 67-82 (systems of 3-20 equations). Every large computation on an
   unreduced system failed (T1 at 17 stages, T4 everywhere). [J, high]
2. **[R/J] Lower and upper bounds advance together.** The equality case of a lower bound was the design of
   the next method (T7), and stored methods were the test of every lemma ("all statements about one end hold
   at 25 ends of stored methods", F 164). [J, high]
3. **[R] Linear problems carry most of the information up to order 13 and for explicit methods to order 18**
   (F 42, 60, 63, 151, 164, 166), **but not for DIRK at orders 16, 17** (F 157, 167), and whether they do for
   explicit order 14 is open (F 60).
4. **[R/J] Numerical absence is not evidence; modular absence is weak evidence; both have misled** (F 9, 26,
   44; `order15_27c`). [J, high]
5. **[R/J] Effort per result is rising steeply at the frontier.** Orders 12 and 13 were settled in a day;
   order 14 with 24 has taken more notes, compute and agent context than all other lower bounds together and
   is not finished; orders 15, 16 (30) and 19 were stopped. General bounds improve by about one stage per
   lemma. [J, medium-high: the comparison of effort is by number and length of notes, not measured time.]
6. **[R] The asymptotic constants have not moved since 2026-12-08** (0.236 from F 50, 0.667 from F 55), and
   the one experiment aimed at them was inconclusive (`growth_measure/NOTES.md`: "It measures neither the true
   constant nor the constant of the generic game").
7. **[R] Checks find errors at a high rate, and tools have silent defects** (T4, T14).
8. **[R] A second independent source of ideas (ChatGPT, Zhang, Moenius) supplied the turning points** (T15,
   T16).

---

## 4. Ranking by future value

Ranked for the open goals named in the task. One line of evidence each; all rankings are [J].

| rank | technique | future value | evidence |
|---|---|---|---|
| 1 | T6 + T9: dimension counts with event counts, "gain before proof" | high (general lower bounds, about 3.5 per order) | every lower bound in the README comes from it; F 173 gained 44 orders with no new lemma |
| 2 | T7: constructions from the equality case | high (orders 16-19 upper bounds; deciding 14, 15) | reached the minimum at orders 12, 13 and DIRK 14, 15 in one day (F 67, 71, 70, 75) |
| 3 | T14: two independent checks | high (every goal) | gaps found in F 160, 161, 163, 165, 168, 173 |
| 4 | T15: a second prover with precise prompts | high | F 27-29, 25, 137-159 |
| 5 | T12: interval/exact existence certificates | high reliability, not a bottleneck | no failure in about 25 uses |
| 6 | T11: finite-field enumeration as guide and falsifier | high as support | `order16_30b`: exceptional primes = prime factors of resultants |
| 7 | T10: both-ends exclusion at one order | medium | worked at 16, 17, 18 (F 151, 164, 166); order 14 unfinished after the largest effort in the project |
| 8 | T8: two-part constructions | medium (constant), low (records) | about 60 items, most for gains of one stage; gap still 5-40 at orders 20-32 |
| 9 | T17: transfer to other classes | medium (new questions), low (listed goals) | F 142 is the one feedback into explicit methods |
| 10 | T13: Lean | low for the goals, value for publication | nothing formalized since 2026-12-05 |
| 11 | T5: weighted Butcher-style case analysis | low | superseded in three days (F 39-42) |
| 12 | T2: guessed designs | low | 0 of about 14,000 at 17 stages where a method exists (F 26, 31) |
| 13 | T1: unstructured least squares at order >= 12 | low | no record at order >= 12 came from it |
| 14 | T4: Groebner bases on unreduced systems | very low | out of memory at every size that mattered (F 13, 22, 27) |
| 15 | T3: stage removal | very low | 0 of 94 + 66 + 7 attempts (F 12, 13, 26) |

## 5. What this suggests for each open goal [J]

- **Order 14 with 24 (and whether S_lin(14) = 24).** Medium confidence that 24 is impossible for linear
  problems (23 of 24 primes without a pair, `order14_enum`). The remaining proof obligations are not of the
  kind the project has closed before. Options, in my order of preference: (a) close the finite remaining tests
  with certified numerics instead of exact multiplicity arguments (`NEW_APPROACHES.md`, idea 1); (b) restate
  the goal over the reals and look for a sign or positivity argument, as at order 13 (F 48), accepting a
  weaker theorem; (c) stop and record the partial result. Continuing the present chain of very large exact
  computations has, on the record, low expected return per unit of effort.
- **Order 15 with 27.** The record says a characteristic-free argument cannot work (tableaux modulo 31).
  The exceptional-prime pattern of `order16_30b` suggests computing the resultants whose factors are 31, 37,
  41 first; if they exist, the exclusion is a short exact computation, as at order 16 with 30. Medium-low
  confidence that this is cheap.
- **Orders 16-19, upper bounds.** The equality structures of F 151, 164, 166 and `order19_39` are the
  designs to try for 30, 33-34, 36-38, 39-42 stages (T7). Medium confidence of gaining at least one stage at
  orders 17-19, because the gap there (2, 3, 4) is larger than at orders where T7 was applied with the proof
  in hand.
- **General lower bound per order.** Prove H1 of `growth14` for kappa = 2 (stated there as the best gain per
  effort); keep using the count programs to rank candidate lemmas; build the exhaustive small-field
  enumeration of the one-end game to learn the true d_k for k <= 10 before proving more. High confidence that
  this gives further improvements of about one stage at many orders; low confidence that it changes the
  constant.
- **Asymptotic constants.** Nothing in the present toolbox is aimed at the factor 2 sqrt 2. It needs either a
  better construction for linear problems or a counting argument over many degrees at once
  (`realization/quadratic/LEADS.md`, item 8, already suggests a potential function). See
  `NEW_APPROACHES.md`, ideas 2 and 3.
- **Effective order lower bounds.** No tool exists yet beyond exact elimination at (7,7)
  (`effective_order/lower7/`, runs started 2026-12-11, result not known to me). See `NEW_APPROACHES.md`,
  idea 5.

## 6. Limits of this review

- I did not verify any proof or rerun any program; a result's status is taken from `FINDINGS.md`.
- Costs are from the notes (starts, CPU hours, memory, context sizes). The record has no systematic account
  of agent time or tokens per result, so "effort" comparisons are approximate.
- Items F 89-148 were read in shortened form (first 750 characters each).
- `FUTURE_TASKS.md` below its two High items dates from 2026-12-03/04 and is largely out of date (for example
  item 5, searches at (10,14), is pointless by F 41; items 1, 2, 11 are settled or superseded by F 29, 39-42).
  I did not edit it.
