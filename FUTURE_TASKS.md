# Tasks to consider pursuing in the future (prioritized)

Maintained by the manager session. Notation: (p, s) = (order, stages). Items and priorities
were reviewed by the user on 2026-12-03.
Work already in progress is listed at the end for reference.

## When the project is finished
- **Update `figures/structure/README.md`** (five figures on the structure of the methods, with explanations) to the final best methods: figures, text, date. It is not kept up to date before that, because of the cost (user, 2026-12-08). Start with `FILES` and `PARTS` in `figures/structure/final/common.py`; the commands are in `figures/structure/final/NOTES.md`. The scripts f*.py stop with an error as soon as the main README has a better method; this is intended.

## High
- **(User, 2026-12-10) Narrow the gap between the constants of the asymptotic bounds**, 0.236 p^{3/2} (lower, `realization/superlinear/PROOF.md`, Corollary 2) and 0.667 p^{3/2} (upper, FINDINGS 53 and 55). The gap is a question about linear problems y' = M(t)y: the lower bound uses only their conditions, and the linear construction has the same constant 2/3. It is the factor 2 sqrt 2 between the growth of d_k = dim F_k forced by Theorem 1 there (about sqrt j per two degrees) and the growth of the construction (about sqrt(2k) per degree). Steps: (1) **measure the true growth**: least stage counts and least growth of d_k for one end at moderate k, by exact/finite-field and numerical searches on the workstation (started 2026-12-10, `realization/growth_measure/`); (2) sharpen Theorem 1, or find better constructions, depending on what (1) shows. Caveat: the construction is not optimal at small orders (24 stages at order 12, where 19 is the minimum).
- **(User, 2026-12-10) The next lower bound of the form "at least g more stages per order beyond some order".** Now: about 3 per order (6q - 18, growth10 + growth11: the increments of d_k average at least 3 per degree from degree 9/13 on). d_(k+2) >= d_k + 7 holds for k >= 37 (`realization/growth13/`, FINDINGS 173; before: k >= 42 from the count of `superlinear/step_two`, not 55 as this entry first said). Target: d_(k+2) >= d_k + 7 from a small degree K0, i.e. exclude (2,4), (3,3), (3,2) and (4,2) (the average 3.5 per degree needs all but (4,2)); about 3.5 stages per order. Needed lemmas (growth13/NOTES.md Section 3): a bound on rows with two alpha and four beta while no row acts as 0; bounds on rows with three alpha; the analog of growth10 Lemmas 4 and 5 for b = 3. `count13.make` takes hypothetical rules, so the gain of a candidate lemma can be computed first. First test with the measurements of the previous item (searches modulo small primes for ends with these increments at k = 10..20), then a proof in the style of growth10-growth12.
0. **Done 2026-12-03** (Julia ports `search/quadstruct_ns/`, `search/structured_ns/`, validated; the
   geodesic solver wins on both). **Fast structured parametrizations** (`structured2.py`, `quadstruct.py`): compute x(z) and
   dx/dz without JAX (numba, or a Julia port with ForwardDiff so the structured searches can use
   the geodesic solver, as was done for the reduced parametrization). The JAX parametrization
   Jacobian is now the largest cost per evaluation in these searches; the structured search found
   the 8-dimensional (9,13) families. Raised from low after discussion with the user.
1. **(User, 2026-12-04) Targets: Sp_0(9,12) = ∅, and the general bound s >= p+4 for all p >= 9**, which
   by Lemma 1 (peeling, Sp_n(p,s) => Sp_{n+1}(p-1,s-1)) follows from Sp_n(9,12) = ∅ for every n >= 0.
   So write (A) and (B) for general weight (1-t)^n, and check whether Butcher (1985) proves the (8,10)
   result for every n (our notes cite n = 0, 1). The moment formulation is weight-independent, which
   should make general n cheap. **Status change:** G(cubic;6,6) is nonempty (exact witness, FINDINGS 22),
   so (B) cannot be closed by that reduction; it needs constraints carried to the parent system.
   Owner: the new analyzer subagent (2026-12-04).
   Earlier plan: **Finish the two-kill route to Sp(9,12) = ∅** (`analysis/lower_bound/NOTES.md` Sections 7-9): (B)
   needs the last cubic-weight chart of G(r; 6,6); (A) needs its branch systems made small (reapply
   the two-kill lemmas inside each branch, right-side cases a/b/c) before any Gröbner basis, tested
   first on (A') = F(1,7,9), which would also reprove Butcher's (8,10) theorem. Earlier plan: **Prove a first forcing lemma for Sp(9,12): $c_{12}=1$**, by computer
   algebra, after re-deriving Butcher's (6,7) lemma $c_7=1$ as a check of the pipeline. Depends on
   the Sp(9,12) result: none found, about 85% likely empty (`analysis/sp912/REPORT.md`). Its proposed
   route: Sp(6,7) with $c_7\ne1$ saturated, then the D(1) dichotomy and a branch analysis.
2. **Calibrate the algebraic pipeline on Sp(7,8) and Sp(8,10)** (known
   empty). Direct msolve runs on both exceeded 32 GB even with the new generator
   (`analysis/sp912/genms.py`), so this now means smaller pieces: fix $c$ to rational values or branch
   on which D(k)/span conditions fail, starting with the $c_s=1$, D(1) branch of Sp(8,10).

## Medium
3. **Use the 8-dimensional (9,13) families for stage removal** (Moenius session's suggestion: continue
   from the 11 dimension-8 end points of the projected search in an 8-coordinate chart, minimizing the
   truncated residual there). Their
   extra freedom may make removing a stage (or a stage's contribution) more promising than on the
   5-dimensional families tried so far.
   *Stage merging* (two stages with equal padded rows of A can be merged exactly) was suggested as an
   alternative (ChatGPT reviews, 2026-12-03); low priority: it needs about j-1 equations on a 5-8
   dimensional family (deletion of a late stage needs 1-3 and failed 0/94), a merge would itself be a
   (9,12) method, and the near-misses look like confluent (derivative-limit) stages, not exact merges.
4. **Port Zhang's constrained incremental (KKT) search**
   (`ConstrainedRKOCOptimizer`), the one idea from his code not yet tried here.
5. **Searches at (10,14)**, the analogue of (9,12) one order higher, with
   the reduced and structured parametrizations and the geodesic solver.
6. **(Result 2026-12-03: numerical order-11 methods with 21 stages, FINDINGS item 17. Next: certify
   one rigorously; push to 19-20 stages with Radau designs; then order 12.)** **Order 11 and 12 constructions** below the current upper bound of 25
   stages (Feagin), e.g. with Stepanov-type designs. The guesses are 17 and 19 stages.
   *Fallback if the fixed 18-stage designs fail* (ChatGPT review, checked): with nodes 0, 1 and five
   interior nodes, exactness through degree 10 holds exactly when the interior node polynomial is
   P5 + λ P4 (monic orthogonal for t(1-t)); λ = 0 is Gauss–Lobatto, and right Radau with a zero weight at 0
   is another member. Cheap version: register a few fixed λ values as designs (nodes and weights from
   the rule) in `designs_hi.py`; a free λ needs changes to the parametrization and the Julia driver.
   Order 12 needs a 7-point Radau or larger rule: `designs_hi.make` now asserts the degree.
7. **Done 2026-12-03** (Initial (12,9) session, `analysis/BUTCHER2009_NOTES.md`): Butcher (2009), CAMQ 17(3)
   433–445, gives a short rank-1 proof of the first barrier only (no p+2/p+3 proofs; it cites 1965/1985).
   Its template: left/right vector families whose supports are confined by explicitness, entries fixed by
   order conditions, rank conflicts forcing conditions such as $c_s=1$. **Follow-up (medium):** automate
   the search for such rank certificates; calibrate on (5,5), (6,6), then (7,8) before (8,10) and (9,12).
   At (9,12) the supports overlap in about 4 indices, so the rank bound is about 4, not 1 (the session's
   estimate, not computed). Overlaps with option (ii) of the (A') entry (paired left/right kill vectors)
   and could feed the admissible-weight table.

7a. **Perturbation test of the dimension-8 (9,13) points**: are they on 8-dimensional families
   (structured-search methods and the projected-search end points) or singular points, and are the
   two kinds on the same component?
7b. **Run the 12-stage structured designs** (`moenius13_*fix34_bfreeTrue_del5..del13`, defined in
   `search/quadstruct.py` but not run), preferably with the geodesic solver after its calibration.
7c. **Explain $c_{11}=0.62$** in the two dimension-5 structured-search methods.

7d. **Search on a reduced, better-conditioned system** (manager's suggestion, from the user's 2024 notes
   on Zhang's method and the certifier's finding): inside a design, replace the raw order conditions by
   an independent set of "orthogonal" conditions (products of left vectors from $b^T$ with stage-order
   defects; about 150 instead of 1205 for Zhang's design). At the 21-stage order-11 methods the raw
   system's Jacobian has condition about $10^{18}$, the certifier's structured system about $10^{8}$, so
   least squares on the reduced system may converge much more often, and each evaluation is cheaper.

## Low
8. **Exact representation of the 13-stage order-9 method of type $[1,1,1,2,3,2,1,1]$** (user's priority: low). Try other parameter choices for lower algebraic degree, as Moenius did, or many
   more digits.
8b. **Exact values for numerical methods with more than 30 stages** (user, 2026-12-08: not now). Prove that an exact real method exists near the stored numbers (interval Newton for the reduced
   systems, plus a check of the order proof), or find exact algebraic coefficients. First candidate: the DIRK method of order 19 with 37 stages (`realization/moderate/dirk/methods/order19_37.txt`;
   the equations are in `realization/moderate/dirk/NOTES.md`). Its coefficients reach 9e4, so look for a solution with smaller coefficients first.
8c. **Maximize the positivity step-size coefficient gamma at order 5** (user, 2026-12-08: not now). Explicit methods with A, b >= 0 and 7 or more stages; the best so far has 7 stages and 0.385 < gamma < 0.495, not optimized
   (`realization/checks/nonneg_construct/nonconfluent.txt`; FINDINGS 61, 62). The 7-stage methods have a rational parametrization (`realization/nonneg/construct/NOTES.md`, Section 3).
9. **Check the spine/linear-problem correspondence**: the Sp(9,12) agent derived it (Sp plus
   $\sum b=1$ ⟺ order p for all linear $y'=M(t)y$); Zingg & Chisholm (1999) treat only constant $M$.
   The derivation needs an independent check before it is used.
10. **Understand why geodesic acceleration helps** (Transtrum & Sethna,
    arXiv:1201.5885; Transtrum, Machta & Sethna, arXiv:1010.1449), and why our own port of the step
    did not reproduce the gain.
10b. **Generating-function kernel (to test; user, 2026-12-04).** From a ChatGPT review: the cross product
   K(x,y) = Σ_{|t|<=p} r_t(x) r_t(y) has an exact recursion over child multisets that enumerates individual
   trees only up to order floor((p-1)/2) (17 trees at p = 11, 12); ∇_x K|_{y=x} = J^T r and
   ∇_x∇_y K|_{y=x} v = J^T J v (matrix-free Gauss-Newton). Claimed NumPy prototype: 0.47 ms per K at order 11
   (19-20 stages), agreement with explicit enumeration to about 2e-16 (unverified here). The performance
   agent did not try it: with about 56 parameters, matrix-free CG needs many J^T J v products per step, and
   forming J^T J forces normal equations (squares cond(J), about 1e7-1e9). Worth testing at larger parameter
   counts or as a fast objective/gradient; check accuracy along weak directions (cancellation near roots).
10c. **GPU (workstation: NVIDIA RTX 5000 Ada, 32 GB, shared with another user's process; low priority).**
   FP64 throughput is about 1/64 of FP32 (roughly 1 TFLOPS), below the 64-core CPU, so double-precision
   searches and all algebra/high-precision work stay on the CPU. Possible use: batched FP32 screening (many
   starts at once, LM to a residual of about 1e-4 to 1e-5, then CPU double-precision refinement of the best),
   since near-misses below 1e-4 are what separate working designs. Risk: cond(J) is 1e7-1e9, so FP32 steps
   may be too inaccurate; needs a calibration on a known design (lob19 or lob18) before any use. JAX on the
   workstation is CPU-only (a CUDA build would be needed).
10a. **Diagnose the divergent near-misses** (low-medium; ChatGPT review). At (9,12) every near-miss below
   1e-6 has coefficients in the thousands, and the false D(1) "solutions" at (7,9)/(8,11) have c_2 ≈ 1e-4
   with d_1 ≈ -d_2 (`analysis/cs_conjecture/REPORT.md`). Check whether two stages coalesce while
   coefficients of order 1/eps with opposite signs form a difference quotient (a limiting two-derivative
   method): along a bounded-coefficient continuation (|A, b| <= M, M increasing), track stage-row
   differences, coefficient products and node gaps; same on a 13-stage control. Cheap on stored endpoints.
11. **(Now load-bearing: raise when (B) is complete.)** Status 2026-12-03: Singular slimgb over Q
    proves the (5,5) systems empty, but timed out on the (6,6) charts (ga_6_6, gw3_6_6_c1, c2 at 3 h;
    c0 at 1 h; sp3_6_6 ended without a result); runs in $c_i$ variables still going. So the (6,6) charts
    need another exact route (Nullstellensatz certificate from a modular computation, checked over Q;
    or splitting the charts). **Exactly certified versions of the msolve "no solution" results**
    (Nullstellensatz certificate checked over $\mathbb Q$), if they are used in a proof.

11b. **(User, 2026-12-04) Certification target: the smallest stage count found.** Certify a 17-stage
   order-11 method if the search finds one, otherwise an 18-stage one (FINDINGS 25), reusing the 19-stage
   work: structured refinement on the exact design, core analysis, exact construction tools
   (`analysis/certify19/`, `analysis/construct19/`). The 19-stage construction is paused with a core of
   2 equations in 2 unknowns (FINDINGS 20).
   **18-stage hints (ChatGPT review, 2026-12-04; manager checked the decimals):** c_7 = 0.34776507475... agrees to
   10 digits in all three o123334 methods (k156, k3658, k5673) although c_2 ranges over 0.27-0.38: likely a fixed
   algebraic node for that design (compare at structured refinements, then recognize in the Lobatto field; an
   exact equation would remove an opening variable). The split-pair defect matrix (rows sqrt|κ_g| Δ_g over the 9
   order-5 trees) has rank 1 at all four methods (an isotropic subspace of a signature-(2,1) form has dimension
   <= 1): a certificate could encode one defect vector plus pair multipliers and the scalar Σ κ_g d_g^2 = 0.
   **Order 12 (later):** with three split pairs, the order-12 conditions Σ κ_g d_g^2 = 0 = Σ ξ_g κ_g d_g^2 need the
   MIDDLE pair to have the exceptional κ sign (signs +,-,+ by node); all saved order-11 methods have it at an outer
   pair. Suggests Lobatto-7 order-12 designs initialized with signs +,-,+.
11a. **Certification target and tools** (ChatGPT reviews, 2026-12-03). Develop the certificate on
   `s20_p11_rad20_k10` (130 digits, controls), then apply it to the smallest stage count found (19 now;
   candidates `s19_p11_nsgeo_lob19_k7050`, `..._rad19_k11241`; 18 if the overnight run succeeds). Tool:
   for fixed A every order condition, D-defect and cluster sum is linear in b; collect them as
   L(A) b = h(A) on the allowed weight support, solve a well-conditioned pivot block, and reduce the rest
   by fraction-free elimination to compatibility equations in A. This organizes, but does not remove, the
   main obstacle (showing a square subsystem implies all 3047 conditions on a ~30-dimensional solution
   set). Take the zero pattern as an explicit ansatz, and check the pivot determinant on the interval box.
12. **Family membership of the stored methods, and exploring the solution sets** of particular
    (p, s) (user's decision, 2026-12-03: low priority; for now every method of order >= 9 is stored
    without checking families). Prototype: `analysis/family_check.py`, a greedy walk inside the solution
    set toward a target method, with random detours when stuck. On two (15,10) structured-search
    methods it stalled 2.5 and 6.7 away from Stepanov's method in both directions, so as it stands it
    can only show that methods are connected, not that they are not; the double-precision local
    dimension was also unresolved there.

## Jobs to rerun with a higher memory cap
- **(A') open branches** (2026-12-04): `analysis/proof/A79r_beta1_nz.ms`, `A79r_gamma1_{a,ci,cii}.ms`, `A79k1_beta1.ms`
  (Krylov); all hit 24 GB after 40-115 min (peak about 25 GB at the kill). Candidate for a 96-128 GB rerun if the
  hand derivations (D_3 bound with valuations; diagonal cut relation inside γ1) don't close them.
  **User, 2026-12-04: run ONE system with as much memory as possible (MemoryMax=150G, 12 h), hand derivations in parallel.** (user, 2026-12-03: possible on the workstation later)

Each failed or was stopped at its cap. Rerun them with a resident-memory cap (`systemd-run`
`MemoryMax`), not `ulimit -v`, which likely caused some of the "segfaults". Add an entry whenever a job
fails at its memory cap, and remove entries that become superfluous. Removed 2026-12-03: the direct
Gröbner runs on Sp(7,8), Sp(8,10) and their D(1) branches (the two-kill route gets Sp(7,8) = ∅ from
small systems, and the direct route doesn't scale to (9,12)).

**Running since 2026-12-03 ~16:15 (user approved):** chart c3 (mod 1073741827) alone, with a 128 GB resident
cap and a 24 h timeout, in `~/rk_bigmem/` (PID 2780476; result in `summary.txt`, `c3.out`). The generic
(A') branch `gfa_6_7_S` was started at 64 GB and stopped after 10 min in favor of this run.

| job | where | what happened | why useful |
|---|---|---|---|
| `gw3_6_6_c3` (monic-cubic chart of G(r; 6,6)) | `analysis/lower_bound/ms/`, `analysis/proof_check/` | char 0: "segfault" at 15.8 GB under `ulimit -v`; mod 1073741827 under a 32 GB cgroup: killed after 4 h 35 min (2026-12-03) | last piece of lemma (B). Alternative: split the chart (e.g. $c_2=0$ vs $c_2\ne0$) |
| (A') branch systems with f4sat: `A79_beta_S`, `A79_gamma_S`, `gfa_6_7_S` (44-46 unknowns) | `analysis/lower_bound/ms/` | all three killed at the 32 GB cgroup cap (after 67, 81 and 94 min) | lemma (A'); a 64 GB test of `A79_gamma_S` would show whether the direct route can work. Drop if the weight-set split or block reductions close (A') |

## In progress (for reference)
- Independent check of the two-kill reduction and exact recomputation with Singular (proof checker subagent; `analysis/proof_check/`).
- 12-stage structured designs (item 7b) with the geodesic solver (Initial (12,9) search session, started 2026-12-03).
- Order 11 and 12 constructions (item 6; Stepanov session, started 2026-12-03, CPUs 32-43 and 50-53). Item 5 (10,14) deferred: the user expects it to be harder than (9,12).
- Rigorous certification of the 20/21-stage order-11 methods: paused until the weekly usage reset (user, 2026-12-03); resume the certifier agent with the D-side exact reduction (`analysis/certify_p11/NOTES.md`).
  Give it the user's 2024 notes on Zhang's (10,16) method (`~/Library/CloudStorage/Dropbox/stuff from
  2022-2024 laptop/Zhang_method_analysis/`: `main.tex`, `Zhang_reducing_the_trees.ipynb`,
  `Zhang_special_properties.ipynb`). Their "orthogonal" form of the order conditions (left vectors from
  $b^T$ times right vectors ending in stage-order defects $q^{(k)}=kAc^{k-1}-c^k$, after Albrecht) is the
  same structure as the certifier's keys, and their cluster argument (a defect supported on stages with
  equal nodes gives $b^TC^kq=\sum_{\text{clusters}}c^k\sum_{i\in\text{cluster}}b_iq_i$, so cluster sums
  suffice) is the missing D-side mechanism. They reduced Zhang's 1205 conditions to 149 by such arguments. Albrecht's papers (SINUM 1987 and
  1996) are now in `literature/`.
- Lemma (A') (lower bound analyzer): paused until the usage reset. All direct runs failed (three out of
  memory at 32 GB; the exact weight-list elimination `spec_5_5_1mt` timed out at 2 h), and adding equations
  from the block reductions cannot close the generic case (Butcher's case a has real solutions). Options:
  (iii) compute the weight list of G((1-t)·quadratic; 5,5) by homotopy continuation (17 unknowns), then
  certify it, and split the generic branch by it [analyzer's and manager's first choice]; (ii) Butcher-style
  single-monomial identities from paired left/right kill vectors (research step, by hand); (i) the deferred
  high-memory runs.
  **User's decision (2026-12-03, evening): expand route (iii) into a table ("dynamic programming").**
  Tabulate V(p,s,d) = {weights ω of degree <= d : G(ω;p,s) has a solution} for small (p,s) (5-6 stages,
  d <= 4), exactly by elimination where feasible, by homotopy continuation + certification where not.
  Use the peeling/two-kill lemmas as necessary conditions to bound larger entries from smaller ones
  (outer approximations; intersect over all applicable lemmas). Validate on known results first:
  Sp(7,8) empty, c_7=1 at (6,7), if possible Butcher's (8,10) theorem; then (A'), (A), (B), later (10,14).
  The reductions keep one kill combination and lose the rest, so if the outer approximations are too
  weak, enrich the state: joint systems G(r1,r2;p',s') (several weights on the same A, c), or extra
  stage data (c_s, the node α). Cost warning: the exact elimination `spec_5_5_1mt` timed out at 2 h.
  Start after the usage reset (lean, fresh agent; algebra on the workstation).
  **First step: moment coordinates** (from two ChatGPT reviews, 2026-12-03; manager checked the claims
  below). A word of length k maps t to λ_w t^{k+1}, so G(ω;p,s) splits into ω-free word constraints
  D(A)^T P b = 0 (columns λ_w^{-1} w c - C^k c on stages 2..s) and moment conditions
  Σ b_i c_i^m = m_m = ∫ t^m ω, m = 1..p-1. Admissible weights = union over A of the linear moment images
  of ker D(A)^T; weights on the same tableau share one image (the "joint" state). At (5,5): D is 4x11,
  a nonzero weight (1-t)q needs rank D <= 3. Three of the five numerical weights of G((1-t)·quadratic;5,5)
  are explained exactly: P3 = (t-1/2)(t^2-t+1/7) is orthogonal to 1,t,t^2 for t(1-t) (checked); for each
  root x, ω_x = (1-t) P3/(t-x) has point-mass moments m_k = m_1 x^{k-1}, with a witness (RK4 scaled to
  step x plus one stage with row x b_RK4^T). Test on this entry before the homotopy route: the rank-<=3
  formulation, and the saturated systems "all four moments nonzero but m1 m3 != m2^2 or m2 m4 != m3^2"
  plus the sparse moment patterns; together with the lower-rank branches they would give the exact
  weight list. Scaling symmetry: A, c -> λ A, λ c and b -> μ b send m_k -> μ λ^k m_k.
  **Done (FINDINGS 21):** full zero-pattern classification at (5,5), mod p: exactly five admissible weights
  (1-t)q, the five found numerically. **Generic (A') branch split by it: all four systems empty mod p in
  about 10 min each (FINDINGS 21).** Next: the β and γ branches of (A'); certification over Q.
