# D. K. Zhang's archive: general results, tools, and a map (scope: everything except ERK- and DIRK/SDIRK-order work)

Date: 2026-12-11. One AI agent, for the realization supervisor.
Checked twice (checks/zhang_review_a, checks/zhang_review_b); corrections applied 2026-12-11. Corrections are marked
A-n (item n of Section 5 of `realization/checks/zhang_review_a/CHECK.md`) or B-n (correction n of
`realization/checks/zhang_review_b/CHECK.md`).
Source: shallow clone of `github.com/dzhang314/RKResearch` at commit a91c79dd9 (2026-12-11), in `external/RKResearch/`
(read-only). All archive paths below are relative to `external/RKResearch/ai-generated/` unless they start with
`external/` or name a folder of this project. Zhang agreed to any use; this note summarizes and cites, it does not copy.

**Labels.** [Q] quoted or paraphrased from Zhang's archive (path given); [X] exact computation done here; [M] computation
modulo a prime done here; [N] numerical; [P] short argument given here; [H] judgment or hypothesis.
I did not check Zhang's proofs. A [Q] statement is what the archive says, with the archive's own status
(it labels most results "written proof", "exact replay", or "Lean-checked").

**Notation.** p = classical order, s = number of stages, A, b, c = A1, C = diag(c). "Paid" (Zhang's word) means that an
integer is a unit in the coefficient ring, so that the denominator-cleared order conditions can be divided by it.
"Leapfrog path" = explicit midpoint sequence Y_(j+2) = Y_j + 2 h delta f(Y_(j+1)) started by an Euler step.
P(p) = least number of processors for classical order p in p sequential steps (FINDINGS 169); S_dep(p) = least number
of stages at depth p (FINDINGS 204). A *layer* is one sequential step (one more than the longest dependency path, in
edges).

---

## 1. Results and techniques that could help our open problems, ranked [H]

### 1.1 Parallel methods (realization/parallel/, FINDINGS 201, 204, 207): Zhang already has odd-step GBS and a sharp count for it

- [Q] `research/paid-midpoint-extrapolation/PAID-MIDPOINT-EXTRAPOLATION.md`: for every p, unsmoothed explicit midpoint
  extrapolation with an Euler start and levels n = 1, 3, ..., p (p odd) or 2, 4, ..., p (p even), combined by Lagrange
  weights in z = 1/n^2, is an explicit RK method of exact order p with **1 + floor(p^2/4)** stages, over Z[1/p!] (so over
  every ring in which p! is a unit). The proof is a formal-series version of the h^2 expansion (the logarithm of the
  doubled-system map S_h = M_h^2 is odd in h): a formal, all-tree proof of the same h^2 structure as Gragg's expansion,
  not an argument independent of it (A-4; the first version of this note said "not via Gragg's asymptotic expansion").
  The note makes no priority claim ("No literature-priority claim is made") and cites Ketcheson and bin Waheed (2014)
  for the even sequence and Hairer-Norsett-Wanner, Section II.9, Theorem 9.3 (attributed to Gragg) for the odd-index
  expansion (A-4). First committed to Zhang's repository on 2026-11-26 (GitHub API, commit history of that folder;
  one commit, 63c1df748), before this project started.
- [X] Check B (B-4) built Zhang's tableaux from this description for p = 2..16, both parities (levels 2, 4, ..., p for
  even p, 1 + p^2/4 stages): each has exact order p over Q and fails at order p+1
  (`realization/checks/zhang_review_b/logs/spancheck.log`).
- [Q] `research/paid-midpoint-extrapolation/ENDPOINT-ARCHITECTURE.md`: within "affine combinations of unsmoothed midpoint
  endpoints" this count is optimal, and the necessary and sufficient conditions for order p are explicit moment conditions
  E_k = 0, O_k = 0 on the even and odd levels.
- [Q] `research/erk-uniform-leapfrog/UNIFORM-LEAPFROG-WIDTH.md` (committed 2026-11-26): a stronger architecture theorem
  ("an architecture theorem, not an unrestricted ERK lower bound"; Zhang's "width" there means the number of stages).
  Hypotheses in full (A-3): coefficients in a nonzero commutative ring R in which p! is a unit; every path starts at the
  common origin Y_0 = y with an Euler step Y_1 = y + H delta f(Y_0) and continues by Y_(j+2) = Y_j + 2 H delta f(Y_(j+1)),
  with its own mesh delta in R; each stage reads only earlier stages of its own path (no cross-path dependencies);
  **arbitrary signed weights on all derivative evaluations (including intermediate ones), paths of any lengths and
  parities**; only identical evaluations may share a stage. Conclusion: at least 1 + floor(p^2/4) stages for order p;
  attained over Z[1/p!]. Check A read the census argument (not the whole proof) and found no gap; its numerical control
  at p = 4, 5 agrees with the bounds 5 and 7.
- [X] The counts agree with ours: 1 + floor(p^2/4) = (p^2+3)/4 for odd p gives 3, 7, 13, 21, 31, 43, 57 at p = 3, ..., 15,
  the stage counts of our odd-step GBS files `realization/parallel/extrap_picard/methods/s{3,7,13,21,31,43,57}_p*_oddgbs*`;
  at p = 10 it gives 26, our GBS(2,...,10) of FINDINGS 207.
- **Credit [H, high confidence].** The construction of FINDINGS 204 (odd-step GBS, (p^2+3)/4 stages, exact order p) is in
  Zhang's archive two weeks earlier. FINDINGS 204 (update of 2026-12-11) and `realization/parallel/extrap_picard/NOTES.md`
  now cite `research/paid-midpoint-extrapolation/` (check A: the wording is accurate). Check A suggests also citing
  `research/erk-uniform-leapfrog/` there and noting that Zhang's note disclaims priority and cites HNW II.9 and
  Ketcheson-bin Waheed, as FINDINGS 204's own novelty paragraph does. What is ours is the processor count
  (McNaughton schedule, P(p) <= ceil(p/4) for odd p), which Zhang does not consider: the archive has no processor or
  width-of-schedule results (`grep -i processor CURRENT.md`: 0 hits; check A: in the whole archive "processor" occurs
  only in unrelated senses).
- **Consequence for the conjecture P(p) = ceil(p/4) [P, from the [Q] theorem].** With our schedule convention (stage 1
  alone at step 0, the other s - 1 stages in steps 1..p-1, at most W per step), a method in Zhang's leapfrog-path
  architecture at depth p needs s - 1 <= W(p - 1). For p = 4m, Zhang's bound s - 1 >= p^2/4 = 4m^2 gives
  W >= 4m^2/(4m - 1) > m, so **W >= p/4 + 1**. For p = 4m+1, 4m+2, 4m+3 the same count allows W = ceil(p/4). So the gap
  at p = 0 mod 4 (FINDINGS 204: "GBS gives p/4 + 1") cannot be closed by any extrapolation-of-leapfrog-paths method, with
  any meshes or weights: P(12) <= 3, which FINDINGS 207 leaves undecided, would need a different structure (A-2; the
  first version said "P(12) = 3"). The method must lie entirely in Zhang's architecture (truncated GBS, FINDINGS 201,
  does). Checked by both checks (check A line by line, including the schedule convention; check B for the four residues
  of p mod 4). This is consistent with `realization/parallel/high_order/NOTES.md`, whose pipeline methods have
  32 < 37 stages at depth 12, with layer width W = 4 there (A-6; table at line 298 of that file, where the column
  "5 (4)" belongs to the GBS family).
- [Q] Other depth results, for implicit methods (useful only if the parallel work is extended to DIRK):
  `research/dirk-depth-over-rings/README.md`: an exact-order-p DIRK needs and admits **ceil(p/2) layers** (lower bound from
  the commutator R = AC - CA: (2m+1)! b R^m 1 = (-1)^m, and R is supported on dependency edges; construction: implicit
  midpoint extrapolation). `research/strict-sdirk-depth-over-rings/README.md`: strict SDIRK needs p - 1 or p layers,
  decided by a polynomial D_(p-1)(gamma) in the diagonal. `research/sdirk-nine-stable-depth/README.md`: A-stable SDIRK of
  order 9 needs 11 layers. `research/dirk-depth-path-and-odd-embedded/README.md`: odd order at minimum depth with an
  embedded pair.
- [Q] `research/erk-six-ring-minimum/SEQUENTIAL-SUFFIX.md`: appending one parallel layer to a fixed 7-stage order-6 prefix
  cannot raise the order (a prefix-specific statement).
- [Q, low relevance] Row sparsity: with at most r nonzeros per row of A the sharp order cap is (r+1)^2 over any ring
  (`research/rk-row-sparsity-sharp-order-barrier/`); lower bandwidth two caps the order at 9
  (`research/rk-bandwidth-two-sharp-order/`, a 486-stage rational witness); nonnegative b with r predecessors: p <= 4r
  (`research/rk-nonnegative-sparse-row-bounds/`); two predecessors with nonnegative b: order 8, needing a negative
  abscissa (`research/rk-two-predecessor-nonnegative-output-sharp-orders/`). These limit communication per stage, not
  depth or width; no stage counts.

### 1.2 Asymptotic constants (realization/constants_diag/)

- [Q] `research/moenius-asymptotic-lower-refinement/README.md` (refines Moenius's Section 5.1): for any **lower
  triangular** A (ERK, DIRK, SDIRK), over any nonzero commutative ring, using only the caterpillar conditions,
  s >= 1 + sum_(j=0)^(p-2) G(min(j+1, p-j)) with G(N) = min{g >= 0 : (2g+3)(2g+1) >= N}; leading constant
  **sqrt(2)/6 = 0.2357**, the same as ours (FINDINGS 50; `realization/constants_diag/NOTES.md` finds 1/(3 sqrt 2) in every
  scenario). Finite forms: s >= p^(3/2)/5 for p >= 141; 858 (863 for explicit methods) at p = 256.
  [X] Reimplemented (`realization/zhang_review/general/zh_moenius.py`): reproduces 858 and 863 at p = 256. Our bounds are
  larger at every finite order compared: 203 (Zhang, explicit refinement) against 351 (ours, `figures/lower_bounds.txt`)
  at p = 100; 2411 against 3182 at p = 500 (ours from `realization/constants_diag/NOTES.md`, not checked). Zhang's bound
  holds over rings and for DIRK, ours over fields of characteristic 0 for explicit methods.
- [Q] Same file, **conditional improvement**: if the number r of repeated abscissae satisfies r <= alpha p + o(p), the
  lower constant is at least (2 sqrt 2/3)[(1/2 - alpha)^(3/2) + alpha^(3/2)] for alpha <= 1/4; for r = o(p) it is **1/3**.
  For continuous methods with pairwise distinct nodes: sqrt(2)/3. The mechanism: a sparse support argument for rows at
  first occurrences of distinct nodes (Moenius's Proposition 5.5(a), extended).
- [H, medium] This matches an observation of `realization/constants_diag/NOTES.md` (Diagnostic 1): a hypothetical rule
  "at most kappa + 1 new stages per exact block" gives 0.3335 = sqrt 2 x 0.2357. Both point to the same place: the factor
  sqrt 2 in the lower bound is lost to repeated (or confluent) nodes. Suggested cheap diagnostics: (a) count repeated
  abscissae in our best constructions (FINDINGS 53, 55, and the order-28 to 33 methods); if they use Theta(p) repeated
  nodes, the upper constant 0.667 may rely on them; (b) try to prove that a method can trade r repeated nodes for at
  least c r extra stages, which with Zhang's conditional bound would raise the unconditional lower constant.
- [Q] Upper side: `research/moenius-finite-upper-refinement/` (rational methods with at most 2 p^(3/2), then (5/3) p^(3/2)
  stages for all p) and `research/moenius-localized-upper/` ((4/3 + o(1)) p^(3/2) over Z[1/p!]). Both are weaker than
  ours ((2/3) p^(3/2) + 4p, FINDINGS 55). [H] Zhang's localization argument (choose all nodes in {i/p}, truncate before
  integrating) could carry our 2/3 construction to every ring with p! a unit, if that statement is wanted.
- [Q] `CURRENT.md` does not mention these three Moenius notes; they are found only under `research/moenius-*`.

### 1.3 From modular computations to characteristic 0 (RKN FINDINGS 202, 209; order 14 branches)

- [Q] `lower-bounds/CHARACTERISTIC-TRANSFER.md`: for a fixed class, order and stage count, let S be the quotient of
  Z[tableau entries] by the cleared order equations and M the positive generator of ker(Z -> S) (if char-0 fields have no
  solution). The primes p admitting a tableau over some field of characteristic p are exactly the prime divisors of M; any
  integer elimination certificate is a multiple of M. [H, my inference, not Zhang's (check A)] So "empty modulo q" for a
  few primes q is evidence, and a proof needs either a certificate over Q (our practice) or an argument that solutions
  reduce well.
- [Q] Zhang's Lean-checked valuation packets (`research/valuation-prime-place-native/`, theorem
  `no_solution_of_prime_place`; `valuation-unit-root-ingress-native/`, `valuation-projective-tangent-native/`): every
  characteristic-0 field embeds in an algebraically closed valued field with residue characteristic any chosen prime, so
  a characteristic-0 solution becomes a solution in that valued field, with the guards nonzero **in that field**; the
  obstruction must then be proved there. Zhang does not state that a solution reduces to a solution modulo the prime
  with the guards nonzero, and that is false in general: a guard g(x) != 0 can reduce to 0 (A-1; the first version of
  this note paraphrased Zhang that way). `valuation-projective-tangent-native/` concerns vectors in the maximal ideal and
  the lowest-degree homogeneous parts; the top-degree version for non-integral solutions follows by the same scaling
  [P, check A].
- **Warning: do not use the single-prime test that the first version of this note proposed (A-1).** That test said:
  if (a) the affine system *with its inequation guards* is empty over the algebraic closure of F_q and (b) the top-degree
  homogeneous parts of the generators have no common nonzero zero there, then the system has no solution over any field
  of characteristic 0. **This is false as stated** [X, check A, `realization/checks/zhang_review_a/transfer_counterexample.py`]:
  f = x^2 - 7x with guard x != 0. Modulo 7, f = x^2 forces x = 0, which the guard excludes, so (a) holds; the top-degree
  part x^2 has no nonzero zero, so (b) holds; yet x = 7 is a solution over Q. The error is the step "reduces to a
  solution modulo q with the guards still nonzero" (see the previous item). The argument is valid only if (a) is
  emptiness of the system **without** the guards, or if the guards are shown to remain units at the place [P, check A].
  The repair suggested in the first
  version, adding the guards as equations z g - 1, cannot work: for nonconstant g the top-degree part of z g - 1 is
  z g_top(x), and (x, z) = (0, 1) is a common zero of all top-degree parts, so (b) always fails (also with positive
  weights) (A-1). The project's "[C0-p]" argument (`realization/one_more/order14_proof6/NOTES.md`, Section 3) is
  different in the decisive point: all unknowns are points of projective spaces and the nonvanishing conditions are
  encoded by the projective structure, so they survive reduction. **Do not apply the guarded test to the RKN systems of
  FINDINGS 202 and 209.**
- [Q] `research/exact-order-over-rings/INTEGRAL-RESIDUAL-IDEAL.md`: over Z the ideal of the cleared order conditions is
  generated by the bush equations and the residual-product equations b.(c^a * Q(u_1) * ... * Q(u_k)), Q(u) = u! A Phi(u)
  - c^|u|. A smaller generating set with the same ideal over Z, so it can be used for modular and Groebner work
  without changing the solution set in any characteristic.

### 1.4 Effective order (FINDINGS 194, 200) and RKN (FINDINGS 199, 202, 209)

- [Q, by search] The archive has nothing on effective order in Butcher's sense (the phrase occurs only in an unrelated
  meaning in ERK case notes) and nothing on Runge-Kutta-Nystrom methods (two incidental hits:
  `research/erk-accuracy-external-exact-high-orders/SOURCES.md`, `palomar/erk11/formalization.yaml`, which says the
  result "concerns general first-order ODEs, not Runge-Kutta-Nystrom methods").
- [Q] Related only: `research/rk-tree-stump-minimal-realization/README.md` proves that the rank of the tree/stump matrix
  is the minimal number of stages realizing a given full elementary-weight series (classical reduction of
  Hundsdorfer-Spijker and Dahlquist-Jeltsch, as the note says). [H, low] For effective order this is the "Hankel rank"
  idea of `NEW_APPROACHES.md` item 5; it concerns full series, not series matched through order p, so it does not by
  itself bound S_eff.
- [Q] `research/tall-*` and `lean/RKCert/ReviewedNative/TallPoleMultiplierProducer.lean`: tall-tree order of a rational
  stability function P/Q is at most deg P + (deg Q - deg gcd(Q, Q')). [H, low] Only the tall trees, so for explicit
  methods this gives S_eff(p) >= p again (FINDINGS 194 already has it from Butcher and Sanz-Serna 1996).

### 1.5 Continuous (dense) methods

- [Q] `research/erk-dense-width/README.md`: an explicit tableau with an exact dense derivative decoder through tree size
  m >= 6 needs s >= 2m - 1, over fields with 5! a unit for the size-six step and, for general m, over rings with
  (m-1)! a unit and a decoder linear over the ring (A-5; the first version said "5! nonzero"); 11 at m = 6 is attained.
  One commit, 10c21eac0, 2026-11-26. This is our "continuous methods 2p - 1" (FINDINGS 45(a), per `REVIEW.md` T17),
  first written on 2026-12-07: **Zhang's bound is 11 days earlier** (A-5). FINDINGS 45(a) now credits it (update of
  2026-12-11). The scope differs [H]: ours uses only the linear (caterpillar) conditions (y' = M(t)y), over fields of
  characteristic 0; Zhang's uses all rooted trees and holds over rings.

---

## 2. Contradictions with our results: none found in this scope

Checked against `README.md`, `stage_bounds.md`, and the FINDINGS items named in the task.

1. **Characteristic-0 lower bounds.** Zhang's table (`lower-bounds/README.md`, column "any characteristic-zero field")
   gives ERK 12, 14, 18, 20, 21, 23, 25, 27 at orders 9, 10, 12, 13, 14, 15, 16, 17. Ours are 13, 15, 19, 22, 24, 27, 30,
   33 over every field of characteristic 0 (README; FINDINGS 41, 49, 151, 164, 166; order 9 also in Lean:
   `lean/README.md`, `RK.stage_bound_unconditional`, s >= p + 4 for p >= 9 over any field of characteristic 0). This is a
   difference in what is proved, **not a contradiction**: Zhang's column consists of lower bounds, and I found no
   characteristic-0 tableau below our bounds in the summaries. Zhang's archive does not seem to know our results:
   `lean/README.md` says its order-9 proof "certifies 13 stages for ordered fields, but not unordered characteristic-zero
   fields", and `CURRENT.md` (December 4 and later entries) still treats 14 stages at order 10 over characteristic-0 fields
   as open, excluding it case by case. [H] Because Zhang's agents are working hard on exactly these cases, our
   characteristic-0 proofs at orders 10, 12, 13 are good candidates for an exchange; the ERK reviewer should look.
2. **Order 8 over rings vs FINDINGS 44.** [Q] Zhang proves in Lean that ordinary order 8 needs 11 stages over every
   nonzero commutative ring with 8! a unit (`research/erk8-universal-native-floor/`). FINDINGS 44 lists "order 8 with
   10 stages" over fields with 79, 1613, 23 elements. [X, by reading our check] No conflict: these are the weighted
   functionals with index m = 2, 3, 4; `realization/checks/order12/CHECK_ORDER12.md` line 183 states that for ordinary
   tableaux (index 0) none exists over F_P with P > 8. [H] FINDINGS 44's wording ("order 8 with 10 stages (weights
   m = 2, 3, 4 ...)") could say "weighted order 8" to avoid this reading.
3. **Upper bounds.** Zhang's construction tables (`upper-bounds/README.md`; `CURRENT.md` "Real and ordered-field lower
   bounds") give ERK 20, 23, 26, 31, 34, 38 at orders 12-17 and DIRK 21, 24, 27, 30 at 14-17; ours are smaller (19, 22,
   25, 28, 31, 35; DIRK 20, 23, 26, 29). Not a contradiction. **One item to check [H]:** Zhang states "the unrestricted
   [real ERK12] interval remains 19-20" and has excluded many 19-stage charts ("full-image independent fifth-marker
   chart", "aligned two/three late-surplus", "protected" cases, `CURRENT.md` December 4 and 11). Our 19-stage method of
   order 12 (FINDINGS 67) must lie outside every chart Zhang excludes; if it fell inside one, one of the two is wrong.
   This is ERK-order work, so I leave it to that reviewer. (`ERK.md`, Section 1: no contradiction; our tableaux lie in a
   branch Zhang has not excluded, confirmed by both checks.)
4. **Parallel and asymptotics.** Leapfrog/GBS counts agree exactly (Section 1.1, [X]); the lower constant agrees
   (sqrt(2)/6); Zhang's upper constants are weaker. Dense output: consistent, and Zhang's bound is earlier (Section 1.5).
5. **Characteristic transfer.** Zhang's theorem and our labeling practice ([M] for "empty modulo primes", certificate
   over Q for [X]) say the same thing. (The inference that "empty modulo q" for a few primes is evidence is mine [H],
   not Zhang's; check A.)

---

## 3. Tools worth adopting

1. **Exact order verification by span closure** [Q] `research/rk-filtered-exact-order-verification/README.md`: process
   tree expressions by grade in the joint space K^s + K[x]/(x^p) (stage vector, exact polynomial), keep a candidate only
   if it enlarges the span, and schedule its extension and its rooted sums with every kept nonleaf. At most
   1 + (s+p) + (s+p)(s+p-1)/2 candidates verify **all** rooted-tree conditions through order p over a field, and the
   first failure is an actual tree of the smallest failing order. (Idea credited there to multiplicity tree automata.)
   - [X/M] Own implementation, 67 lines: `realization/zhang_review/general/spanverify.py`. Controls: RK4 passes order 4,
     fails at 5. Over Q: `s25_p9_d9_truncgbs246810_exact.txt` passes order 9 (136 candidates), fails first at 10;
     `s31_p11_d11_oddgbs3_5_7_9_11_exact.txt` fails first at 12 (so order 11 holds), 0.4 s in all. Modulo 2^31 - 1 [M]:
     `realization/parallel/high_order/methods/s92_p20_d20_pipe_exact.txt` holds through order 20 and fails first at 21
     (2,971 candidates, 2.4 s), agreeing with the stored claim. Check B reproduced this [M] result (2,585 candidates in
     its scheduling; the count depends on the order of insertion and is not an invariant).
   - [X] Upgrade (B-3): check B's own exact verifier (Python `Fraction`, fully reduced echelon basis) checks
     `s92_p20_d20_pipe_exact.txt` over Q in 38 s: all rooted trees through order 20 hold exactly and the first failure
     is at order 21 [X, one program with controls; `realization/checks/zhang_review_b/logs/spancheck_other.log`]. It
     also checks the 57-stage order-15 file `s57_p15_d15_oddgbs3_5_7_9_11_13_15_exact.txt` through order 16 over Q in
     1.9 s.
   - Limits: with Python `Fraction`, *my* implementation (`spanverify.py`) did not finish an exact check of a 57-stage
     file in 50 s. The first version called it the "57-stage order-16 file"; there is no such file, and check B presumes
     that `s57_p15_...` checked through order 16 was meant (B-3). That time limit is a property of this implementation,
     not of the method (B-3; see the previous item). For numerical tableaux
     the method is only a diagnostic (a small interval around 0 does not certify a linear relation, as Zhang's note
     says).
   - Use [H]: deterministic all-tree checks of our exact rational or modular methods (parallel methods at orders 12-20,
     currently "power series modulo three primes plus testers"; rational methods of FINDINGS 56), instead of tree
     enumeration or random series tests.
2. **Gram recurrence for all residuals** [Q] `research/rk-uniform-order-gram/`, `research/rooted-tree-gram/` (Lean
   verifier), `research/coordinate-rooted-tree-gram/` (number fields via an integral basis, Lean): one (s+1)x(s+1)
   matrix per order, C_n = sum_(r+j=n) C_r o (B_j C_j B_j^T), whose quadratic form at the output vector is the sum of
   squares of all cleared defects of order n. O(p s^3 + p^2 s^2) operations, no tree enumeration; for fixed A it also
   gives a rank test for whether any b attains order p. [H] Exact certificate for rational and algebraic tableaux;
   in floating point it needs about twice the working digits because of cancellation.
3. **Lean root-cut theorems** [Q] `lean/README.md`, `lean/RKCert/RootCuts.lean`, `ResidualProducts.lean`,
   `ScaledRootCuts.lean`: order p is equivalent to the bush moments plus b.(Q(t) o Phi(u)) = 0 (or residual products),
   over characteristic-0 fields; a division-free version over every commutative semiring. [H] This is the formal basis
   for our reduction lemmas "linear conditions plus a few scalar equations imply all trees" (FINDINGS 67, 71, 74, 82), if
   they are ever formalized.
4. **Packaging of certificates** [Q] (`AGENTS.md`, `tools/verify-inputs-v1.py`, `tools/check-lean-modules.py`): every
   result folder has `SHA256SUMS`, a dependency-free replay script (`replay.js`/`check.py`) with `expected.*` output, and
   `PINNED.tsv` listing the hashes of the folders it depends on; Lean results are stated on a small human-reviewed
   definition base (`RKResearch/*.lean`, 234 lines) and have `Audit*.lean` files printing axioms; arithmetic uses
   `decide +kernel`, no `native_decide`. [H] The replay-with-expected-output and dependency-hash conventions are cheap and
   would make our `realization/checks/` folders easier to rerun.
5. [Q, niche] `research/integer-kronecker-circuit-certificate/`: one integer equality p(B, B^m) = q(B, B^m) certifies a
   bivariate polynomial identity over every commutative ring (Lean). `research/rooted-tree-butcher-verner-linear-space-cat/`:
   O(1) amortized generation of rooted trees.

---

## 4. Lean: how Zhang formalizes, compared with ours (brief)

- [Q] Zhang: Lean 4.36.0 with Mathlib 4.36.0 (`lean-toolchain`), compatibility checks on 4.34.1, 4.35.0, 4.37.0-rc1
  (`lean/RELEASE-COMPATIBILITY.md`). [X] 15,473 `.lean` files, 1.31 million lines in the repository (most generated
  certificates); `ai-generated/lean/` has 11,643 `.lean` files and 83 chapter notes. Results are stated on the reviewed
  `HasOrder p A b` (matrix form, `FiniteRootedTree`), usually "native" (directly on that predicate); module system and
  at most 10,000 lines per file (`AGENTS.md`). Coverage (`CURRENT.md`, "Lean certificate coverage"): ERK ordered order 9
  (13), order 13 (20), 16 (25), 17 (27), 19 (30); characteristic-0 order 12 (18), 14 (21), 16-19 (24, 26, 27, 29); order 8
  over all rings (11); order 11 lower and upper (17, Palomar challenge `palomar/erk11/`); many DIRK/SDIRK endpoints.
- [Q] Ours (`lean/README.md`): about 31,700 lines, same toolchain (Lean v4.36.0, Mathlib tag v4.36.0), own `HasOrder a b s p`
  on `Tab K = N -> N -> K` with a Matrix bridge; proves Butcher 1975 and 1985 and s >= p + 4 for p >= 9 over any field
  of characteristic 0, and S(9) = 13 over R. Nothing formalized since 2026-12-05.
- [H] Because the toolchains are identical, a bridge lemma between our `HasOrder` and Zhang's reviewed `HasOrder` is
  probably short, and would let us (a) restate `RK.stage_bound_unconditional` on Zhang's predicate (it gives Zhang's
  archive the characteristic-0 order-9 floor 13, which it lacks), and (b) reuse Zhang's root-cut and order-8 theorems.

---

## 5. Map of the archive (for future agents)

Top level of `ai-generated/` [X: counts from the clone]:

| path | what | size |
|---|---|---|
| `README.md` | 1-page entry: scope (algebraic rooted-tree conditions; ERK / DIRK / strict SDIRK; no stability or sign constraints) and links | 1 kB |
| `CURRENT.md` | dated research log, newest first ("December 11 update", "December 4 update", then thematic sections: active real gaps, ring bounds, exact minima over rings, SDIRK, order raising, general mechanisms, architectures, readouts, quadrature support, Lean coverage) | 405 kB, 569 long lines |
| `lower-bounds/README.md` | **the lower-bound table by coefficient domain** (any ring / char-0 field / ordered field), ERK / DIRK / SDIRK, orders 1-20, with links | 10 kB |
| `lower-bounds/CHARACTERISTIC-TRANSFER.md` | finitely many exceptional characteristics; exceptional primes = divisors of M | 5 kB |
| `lower-bounds/{characteristic-zero, ordered-fields, real-proofs, conditional, paid-beta (+ separated-pure), proof-dependencies}/` | proofs sorted by the field they need; `paid-beta/` = ring ("paid") arguments, including the uniform ceil(3p/2) (`07-WEIGHTED-DETECTOR-STAGE-BOUND.md`) and 3d+2 at odd order 2d+1 (`06-ODD-EXPLICIT-STAGE-BOUND.md`) | 27, 4, 1, 34, 18 (+12), 22 entries |
| `upper-bounds/README.md` | construction table (real algebraic; rational where verified), ERK / DIRK / SDIRK, orders 1-20 | 2 kB; subfolders `rational/` (6), `real-algebraic/` (24), `sdirk/` (8) |
| `lean/README.md` | Lean conventions, the root-cut theorems, table of checked files, chapter list | 26 kB; 569 entries, `RKCert/` 872, `evidence/` 247 |
| `tools/` | `verify-inputs-v1.py` (PINNED.tsv checker), `check-lean-modules.py`, `generated_lean.py` | 3 scripts |
| `palomar/erk11/` | Palomar challenge/solution package for S(11) = 17 (built and checked here earlier, FINDINGS 31; `lean/ZHANG_CHECK.md` of this project) | |
| `release-compatibility*` | Lean-version snapshots | |
| `research/` | 8,336 entries: 8,056 folders and 280 loose notes | see below |

`research/` by prefix [X] (folders; one folder = one result packet with README, replay script, SHA256SUMS):

| prefix | count | content |
|---|---|---|
| `erk12-*` | 2,719 | order 12 with 18 and 19 stages over R: the largest case analysis (18 excluded; 19 open in their record) |
| `dirk14-*` | 2,234 | DIRK order 14 with 20 stages |
| `sdirk*`, `strict-*`, `real-sdirk*` | 923, 115, 14 | strict SDIRK, orders 5-20 |
| `erk16-*` | 483 | ERK order 16, widths 25-26 |
| `erk-*` (general ERK) | 394 | of which `erk-native-*` 129 (Lean pieces), `erk-accuracy-*` 74 (error constants, out of our scope), `erk-near-*` 59, `erk-written-*` 29, `erk-signed-reverse` (ring upper bounds at orders 11-20), `erk-uniform-leapfrog`, `erk-dense-*` |
| `erk10-*`, `erk11-*`, `erk9-*`, `erk8-*`, `erk149-*` | 250, 210, 10, 8, 8 | lower orders, rings, finite fields, p-adic witnesses |
| `dirk11-*`, `dirk12-*`, `dirk13-*`, `dirk10-*`, `dirk-*` | 209, 144, 76, 18, 24 | DIRK; `dirk-depth-*` = layer counts |
| `rk-*` | 114 | general: `rk-native-*` 67 (Lean arithmetic pieces), `rk-accuracy-*` 9, row sparsity / bandwidth / nonnegative sparse (about 10), Gram verifier, span-closure verifier, tree/stump realization, height realization |
| `moenius-*` | 4 | asymptotic lower refinement (sqrt(2)/6 over rings, conditional 1/3), finite and localized upper bounds, SDIRK |
| `exact-order-over-rings/`, `canonical-rk-realization/`, `finite-rooted-reconstruction/` | 3 | exact order over rings (p! unit iff some explicit tableau of exact order p exists), Euler extrapolation, ideal of residuals, equivalence grades |
| `rational-*`, `quadrature-*`, `interval-*`, `uniform-*`, `two-shift-*`, `same-gap-*`, `dyadic-*` | about 15 | rational quadrature support (at least min(17, p-3) rational sites; 18-site order-20 rule) |
| `valuation-*`, `integer-*`, `native-*` | 4, 4, 4 | Lean infrastructure: prime places, integer certificates |
| `paid-*`, `causal-*`, `clock-*`, `affine-*`, `weighted-*`, `tall-*`, `newton-tail-*`, `output-*`, `one-*`, other singletons | about 60 | lemmas used in the case analyses; `newton-tail-order-raising` = cost of raising order by appending stages (floor(p/2) new ERK stages over the reals if output weights may change) |
| loose files | 280 | `ERK11-*` 135, `ERK10-*` 48, replay logs 36, `exact-neighbor-*.log` 19, `WEIGHTED-ORDER-NINE-*` 9 |

How to find things: start from `lower-bounds/README.md` and `upper-bounds/README.md` (tables with links), then
`CURRENT.md` (search by order, e.g. "ERK12", "DIRK14"); general structural results are listed in `CURRENT.md` under
"General mechanisms", "Bounds for particular stage architectures", "Sharp bounds for polynomial stage readouts".
Asymptotic results are not in `CURRENT.md`: see `research/moenius-*`. Every packet states its own scope ("not a stage
bound", "architecture theorem", "conditional"); the tables count only unrestricted results.

---

## 6. Files of this review

- `realization/zhang_review/GENERAL.md` (this note).
- `realization/zhang_review/general/spanverify.py`: own span-closure verifier (exact over Q or modulo a prime; slow over
  Q at high order, see Section 3).
  Usage: `python3 spanverify.py FILE p [prime]`.
- `realization/zhang_review/general/zh_moenius.py`: own evaluation of the refined Moenius lower bounds of Zhang's note.
- Network use: GitHub API (public commit history of four folders of Zhang's repository) to date the first commits; no
  other external access. Laptop only, each check under 1 minute.

## 7. Open, and suggested next steps [H]

1. FINDINGS 204 and the parallel notes now cite `research/paid-midpoint-extrapolation/`; still to add: a citation of
   `research/erk-uniform-leapfrog/`, and the corollary "leapfrog-path methods need p/4 + 1 processors at depth
   p = 0 mod 4" (Section 1.1; checked by both checks, [P] given Zhang's theorem, which was read but not checked line by
   line).
2. Constants: count repeated abscissae in our best constructions; read Moenius's Proposition 5.5 together with Zhang's
   conditional refinement.
3. RKN F202/F209: **do not** use the guarded single-prime test of the first version of Section 1.3; it is false
   (A-1). A valid single-prime argument needs the guards handled as in the project's [C0-p] argument.
4. Use the span-closure verifier for exact all-tree checks (check B's implementation is fast enough over Q at order 20,
   B-3).
5. ERK reviewer: confirm that our 19-stage order-12 method lies outside the 19-stage charts Zhang excludes.
