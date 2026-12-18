# Tasks to consider pursuing in the future (prioritized)

Notation: (p, s) = (order, stages). Reviewed with the user on 2026-12-11: the items of 2026-12-03/04 that served the
(9,12) barrier and the constructions at orders 10-12 were removed, because those questions are settled (FINDINGS 29,
40, 41, 42, 46; the minimum is known up to order 13). The previous version is in the git history (commit 4b3c038).

## When the project is finished
- **Update `figures/structure/README.md`** (five figures on the structure of the methods, with explanations) to the final best methods: figures, text, date. It is not kept up to date before that, because of the cost (user, 2026-12-08). Start with `FILES` and `PARTS` in `figures/structure/final/common.py`; the commands are in `figures/structure/final/NOTES.md`. The scripts f*.py stop with an error as soon as the main README has a better method; this is intended.

## High
- **(User, 2026-12-10) Narrow the gap between the constants of the asymptotic bounds**, 0.236 p^{3/2} (lower, `realization/superlinear/PROOF.md`, Corollary 2) and 0.667 p^{3/2} (upper, FINDINGS 53 and 55). The gap is a question about linear problems y' = M(t)y: the lower bound uses only their conditions, and the linear construction has the same constant 2/3. It is the factor 2 sqrt 2 between the growth of d_k = dim F_k forced by Theorem 1 there (about sqrt j per two degrees) and the growth of the construction (about sqrt(2k) per degree). Steps: (1) **measure the true growth**: least stage counts and least growth of d_k for one end at moderate k, by exact/finite-field and numerical searches on the workstation (started 2026-12-10, `realization/growth_measure/`); (2) sharpen Theorem 1, or find better constructions, depending on what (1) shows. Caveat: the construction is not optimal at small orders (24 stages at order 12, where 19 is the minimum).
- **(User, 2026-12-10) The next lower bound of the form "at least g more stages per order beyond some order".** Now: about 3 per order (6q - 18, growth10 + growth11: the increments of d_k average at least 3 per degree from degree 9/13 on). d_(k+2) >= d_k + 7 holds for k >= 37 (`realization/growth13/`, FINDINGS 173; before: k >= 42 from the count of `superlinear/step_two`, not 55 as this entry first said). Target: d_(k+2) >= d_k + 7 from a small degree K0, i.e. exclude (2,4), (3,3), (3,2) and (4,2) (the average 3.5 per degree needs all but (4,2)); about 3.5 stages per order. Needed lemmas (growth13/NOTES.md Section 3): a bound on rows with two alpha and four beta while no row acts as 0; bounds on rows with three alpha; the analog of growth10 Lemmas 4 and 5 for b = 3. `count13.make` takes hypothetical rules, so the gain of a candidate lemma can be computed first. First test with the measurements of the previous item (searches modulo small primes for ends with these increments at k = 10..20), then a proof in the style of growth10-growth12.
- **Order 14 with 24 stages** (lower bound 24, best method 25; FINDINGS 60, 74). Excluding 24 stages for linear problems
  raises the lower bound for all explicit methods to 25 and settles order 14. Case split: `cgpt/order14-24/README.md`
  (ChatGPT, rounds 1-10; reduction checked twice, `realization/checks/o14_casesplit_{a,b}/`). Every case is excluded and
  checked twice (FINDINGS 208, 213, 215, 229-240, 243), and the quoted inputs listed in
  `realization/checks/o14_quoted_inputs/INVENTORY.md` are all checked twice (FINDINGS 241, 242, 244-249, 251, 252).
  Next: send ChatGPT the corrections collected in FINDINGS 239-252 (e.g. the row-1 coefficient in round 10's
  `recurrence.md`, the scope of the fixed-fibre paragraph); then one write-up.
- **Order 15 with 27 stages** (lower bound 27, best method 28). A 27-stage tableau of linear order 15 exists modulo 31 but
  none of 32 lifts modulo 31^2 (`realization/one_more/order15_27c/`, unchecked); no real tableau found numerically.
  2026-12-18 (`realization/one_more/order15_27d/`, unchecked): the mod-31 pair explained exactly (a 16-point orbit of
  self pairs), and pairs of type-A ends in one family excluded over Q-bar given a fitted plane cubic [H]; open: prove that
  family (NOTES Section 7), a != 0, the cases without hypothesis (H), type B. Next: decide between an exclusion proof (as
  at order 14) and a search for real 27-stage linear tableaux.
- **Gaps at orders 16-19** (lower bounds 30, 33, 36, 39; best methods 31, 35, 39, 43). One more stage in the lower bound
  at each order (proofs in the style of `realization/one_more/`), or one fewer in the methods. Order 19 with 39 stages was
  reduced to two cases and stopped as too long (`realization/one_more/order19_39/`).
  Order 16 with 30 (2026-12-18, `realization/one_more/order16_30c/`, unchecked): case list with status; bA != b(1-C)
  reduced to the known case; the class-I modular evidence of `order16_30` used an incomplete list of ends (56% missing at
  q = 17), with the full list no pair at q = 17; class II type A curves give no solution modulo one prime; plan in its
  NOTES (class II exactly, then I', then I). Upper bounds at orders 18-22 (2026-12-18, unchecked): DIRK (18,31)
  designs lose parameters, no DIRK end with d_9 = 11 found (`realization/dirk/order18_31/`); explicit (20,46) hybrid
  both-ends design counts +3 by numerical ranks but no zero found (`realization/moderate/explicit20both/`).

## Medium
- **Exact methods (existence proofs) where the best method is only numerical** (user, 2026-12-11: raised from low; this
  replaces the 2026-12-08 decision not to pursue exact values above 30 stages). Explicit: orders 28-32 with 88, 94, 100,
  107, 115 stages (FINDINGS 162, 193 and earlier items; exact methods known: 89 (FINDINGS 174), 94 (FINDINGS 191), 100 (FINDINGS 190), 116 at orders 28-31, none at 32).
  DIRK: order 19 with 36 stages (FINDINGS 104; `realization/dirk/order20/methods/s36_p19_*.txt`; the earlier 37-stage
  method of FINDINGS 59 had coefficients up to 9e4, so check the coefficient size first) and the other numerical DIRK entries. **Route:** every existence proof
  at orders 16-31 so far was made by ChatGPT (FINDINGS 83-89, 96, 112, 122, 123, 137-159), from our numerical methods,
  and checked twice by our team; partial ChatGPT work on orders 28-30 is in `cgpt/certify-28-30/`.
- **Effective order: lower bounds.** Only S_eff(p) >= p is proved (FINDINGS 171). The exact 7-stage systems of
  `realization/effective_order/lower7/` are too large for direct msolve runs (see the rerun list below); next: add the
  stability equations and the nonzero facts (b_7 c_2 prod a_(i+1,i) != 0) or split into cases before rerunning. A result
  "empty modulo a prime" then needs certification over Q.
- **Hypothesis H1 of `realization/growth14/NOTES.md`** (FINDINGS 187): if F_(k+2) is exhausted at s, then x(s) <= 2 kappa(s).
  Open for kappa >= 2 (for kappa = 1 it is growth10 Lemma 5); work on it is paused (user, 2026-12-11; FINDINGS 210). Proved
  and checked twice (FINDINGS 205): the weaker cap x <= kappa(kappa+1) (Theorem 11 of `realization/h1_lemmaIprime/`), already
  used in `figures/lower_bounds.txt`. H1 for kappa = 2, 3 needs only to exclude kills with (x, b) = (5, 3) and (7, 4); the
  loss comes from kills with an early down stage, which exist (FINDINGS 205). Reductions tried: Lemma I is false (FINDINGS
  192); Claim D [H] implies H1 [P]; T1(3) in its local form is false, and its version in a kill, T1k(3), is open (FINDINGS
  210). For kappa = 2, 3 H1 would give d_(k+2) >= d_k + 7 from k = 32 and 357 stages at order 100. Part of the second High
  item; listed separately because it is the best-paying next lemma found so far. The one-end game with reusable nonzero
  nodes violates x <= 2 kappa only with kappa = 1, where H1 holds, and by kill paths that Lemma M of `realization/h1/`
  (FINDINGS 192) rules out, so it says nothing about kappa >= 2 (`realization/checks/relaxed_games_b/CHECK.md`,
  `realization/checks/growth14_a/`, `growth14_b/`). Checker B's stronger closure model ("model+") is the natural setting for
  a proof; in it x = 2 kappa is reached (b = 3, 4) and no violation was found in about 154,000 spaces [M].
- **RKN orders 9 and 10: certify the numerical methods** (FINDINGS 199). S_RKN(9) <= 9 and S_RKN(10) <= 10 rest on
  numerical methods only (`realization/rkn/order10/`). A Krawczyk certificate must fix START and END (c_1 = 0, c_s = 1,
  b_s = 0) exactly and slice the 2-dimensional family through method 1250 (check B, `realization/checks/rkn_order10_b/`).
- **Parallel methods** (`realization/parallel/README.md`): P(7) = 2 exactly and P(p) <= ceil(p/4) for every odd p by
  odd-step GBS (FINDINGS 204); P(8) = 2 and S_dep(8) = 11 numerically (FINDINGS 169, 179); P(9) <= 3 exactly by truncated
  GBS (FINDINGS 201), P(9) >= 3 not proved (FINDINGS 206). Open: p = 0 mod 4 (P(8) = 2 is numerical only; the conjecture
  P(p) = ceil(p/4) is undecided at p = 12, FINDINGS 207), and lower bounds: no structural lower bound on the number of
  processors (FINDINGS 168, 169).

## Low

- **Reproducibility of the opening files of `realization/certify28/`, `certify29/` (2026-12-11, check `realization/checks/certify29_b/`):** `make_opening.py` and `numbuild.py` import `realization/moderate/explicit9/build12.py`, which, with its imports and `explicit9/data/openings.json`, is not in the repository. Commit the whole import chain (check what else it pulls in) or document it. The opening files are committed and checked exactly, so no proof depends on this.
- **Exact values for the positivity question at order 5** (user, 2026-12-08: not now). Maximize the step-size coefficient
  gamma for explicit methods with A, b >= 0 and 7 or more stages; the best so far has 7 stages and 0.385 < gamma < 0.495,
  not optimized (`realization/checks/nonneg_construct/nonconfluent.txt`; FINDINGS 61, 62; rational parametrization in
  `realization/nonneg/construct/NOTES.md`, Section 3).
- **Tools for generic numerical searches** (most recent methods come from structured two-part constructions, where these
  matter less):
  - Search on a reduced, better-conditioned system: inside a design, replace the raw order conditions by an independent
    set of "orthogonal" conditions (products of left vectors from b^T with stage-order defects; about 150 instead of 1205
    for Zhang's design; condition number about 1e8 instead of 1e18 at the 21-stage order-11 methods).
  - Port Zhang's constrained incremental (KKT) search (`ConstrainedRKOCOptimizer`), the one idea from his code not tried here.
  - Generating-function kernel K(x,y) = sum over trees of r_t(x) r_t(y) (ChatGPT review, 2026-12-04; claimed fast, unverified):
    a fast objective and gradient, possibly matrix-free Gauss-Newton at large parameter counts.
  - GPU (workstation RTX 5000 Ada, shared): FP64 is slow, so only batched FP32 screening followed by CPU refinement;
    calibrate on a known design first.

## Jobs to rerun with a higher memory cap
Add an entry whenever a job fails at its memory cap (use the resident-memory cap `systemd-run` `MemoryMax`, not
`ulimit -v`), and remove entries that become superfluous. The entries of 2026-12-03/04 (two-kill route to (9,12)) were
removed on 2026-12-11.

| job | where | what happened | why useful |
|---|---|---|---|
| msolve `-g 1` on `elim_s7_p7_d1.ms` (7 stages, effective order 7, D(1)) and the control `elim_s6_p6.ms` | `realization/effective_order/lower7/`, workstation `~/rk_eff7/` | OOM-killed at 32 GB after 9 min and at 16 GB after 14 min (2026-12-11) | S_eff(7) >= 8 modulo a prime; the control must not be empty. Reformulate first (Medium item above); a direct rerun would need far more memory |
| msolve `-g 1` on `elim_s7_p7.ms` (no D(1)) and the linear control `elim_s7_p7_lin.ms` | `realization/effective_order/lower7/`, workstation `~/rk_eff7/` | OOM-killed at 32 GB after 39 min CPU and at 16 GB (exit 143; found by check `realization/checks/eff_lower7_a/`, 2026-12-11) | S_eff(7) >= 8 |
| msolve `-g 1` on the (5,5) beta-eliminated effective-order system with 5 random slices (positive control) | `realization/checks/eff_lower7_b/`, workstation `~/rk_chk_lower7_b/` | OOM-killed at 8 GB after 88 min (2026-12-11) | shows whether the formulation is feasible at all; reformulate first |
| msolve `-g 1` on `s7p7d1.ms` (g-form, 7 stages, effective order 7, D(1), 19 g-unknowns) | `realization/effective_order/eff2/`, workstation `~/rk_effective/eff2/gen/eff2/ms/` | OOM-killed at 32 GB after 35 min CPU (2026-12-11 05:48, found by checker `effective_order2_b`); the (6,6) 3-slice control reached 27.9 GB | S_eff(7) >= 8 modulo a prime; needs both controls to finish non-empty first |
| msolve, unreduced (7,6) RKN system | `realization/rkn/`, workstation `~/rk_rkn/` | killed at 16 GB (2026-12-11) | S_RKN(7) = 7; the 20 reduced systems may make it unnecessary |
| Julia/Nemo Newton-Puiseux at the zeroX centre (records zeroX1-13), IIβ source curve | `realization/checks/o14_iib_special_second/`, workstation `~/rk_o14_iib_special_second/` | crashed at the 24 GB `ulimit -v` cap (2026-12-14); inf1, inf4-8 stopped after 109 min | second exact computation of 19 records of lem:iib-special (FINDINGS 260) |
| Julia/Nemo q-centre tree following the Cq leaf (h, tau on Aq, Cq) | same | crashed at 32 GB (2026-12-14) | second exact values on the recurrence families (FINDINGS 260) |
| `halves9 19 8 15 3` ((9,12) ends at q = 19, order 16 with 30) | `realization/one_more/order16_30c/`, workstation `~/rk_order16_30c/` | OOM-killed at 16 GB and 28 GB (2026-12-18); relaunched at 96 GB, still running at 03:25 (result in `logs/h19_3.log`, `logs/after19.log`) | completes the class-I enumeration at q = 19 |
| `halves` at q = 127 and 131 (order 15 with 27) | `realization/one_more/order15_27d/`, workstation `~/rk_order15_27d/` | killed at 11 GB (2026-12-18) | not needed for the results there; more primes for the end lists |
