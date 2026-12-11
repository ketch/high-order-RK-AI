# Machine search on the one-end game (idea 2 of `../strategy_review/NEW_APPROACHES.md`)

Date: 2026-12-11. One AI agent. **Checked 2026-12-11 by two independent checkers, both "holds with corrections":
`../checks/game_search_a/CHECK.md`, `../checks/game_search_b/CHECK.md`; their corrections are applied below.**
Labels: [P] proved here (short argument); [M] exact computation modulo the prime P = 2147483579 with random
choices (an upper bound on N(k) that still needs lifting to characteristic 0); [X] exact computation over Q or
a number field; [Q] quoted from the project record; [H] hypothesis.

Status: first round finished 2026-12-11; all workstation runs finished or stopped (Section 9). All computation runs on the workstation in `~/rk_gamesearch/` (user's instruction of
2026-12-11: the laptop is on battery); the scripts here are copied there.

## 0. Notation

Same as `../growth_measure/NOTES.md`. P_j: polynomials of degree <= j; J: integration from 0; a stage s has a
node c_s, an order h_s (capped at k), a functional nu_s on P_{h_s} (stored by its moments nu_s(t^i)) and a row
r_s (entries at stages <= s, r_s[s] = 1). M_j = span{nu_s|P_j : h_s >= j}; U_j = annihilator of M_j in P_j;
u_j = dim U_j. For a node y, M_j^(y) = functionals of the rows of order >= j that vanish at all stages with node
y, and U_j^(y) its annihilator. N(k) = least number of stages of a system admissible at k (U_k = 0);
d_k = N - k - 1.

Lemma A of `../growth_measure/NOTES.md`: a new stage with node y, order H and functional nu exists iff
nu o J annihilates U_(H-1) and nu o (t-y) annihilates U_(H-1)^(y).

## 1. The environment (`linalg.py`, `env.py`)

Exact arithmetic modulo P = 2147483579 (numba). The state is the row model of `../growth_measure/rows.py`
(stages with node, order, functional, row), plus the matrix A and the column eta, which are built stage by
stage from Lemma A (r A = alpha, r eta = nu(1)). Stage 1 has node 0, functional ev_0 and order k.

**Moves.** A *chain move* chain(y, m, H) adds m stages with the same node y, orders H, H+1, ..., H+m-1 and
functionals psi o J^(m-i) (i = 1..m) for one functional psi on P_(H+m-1). [P] Such a chain is legal iff psi
annihilates
  X_m(y) = J^m U_(H-1) + sum_(i=1..m) J^(m-i) (t-y) U^(y)_(H+i-2),
because the integration predecessor of stage i >= 2 is stage i-1 itself, and the rows of the chain do not
help as multiplication predecessors (each has entry 1 at its own stage and 0 at the other chain stages, so a
combination vanishing at the y-stages does not contain them). m = 1 is an ordinary single stage. m = 2 with
the right y is the opening of lem:opening (stages 4, 5: int_0^xi and ev_xi = psi, psi o J = int_0^xi).
psi is a random element of X_m(y)^perp; every stage must be useful at its own order (else the move is
rejected). The last stage of a chain is extended greedily to the highest order (a stage of order h whose
row has a representative of order h+1 is replaced by it; this is checked by solving the Lemma A conditions
at h+1 modulo M_h).

**Nodes.** y is (i) fresh and random, (ii) an earlier node (repeated node; then U^(y) is computed from the
rows), or (iii) *special*: a fresh y at which the rank of X_m(y) (a matrix affine in y) drops below its value
at a random y. The special values are the common roots of the maximal minors; they are found as the roots in
F_P of det(L X_m(y) R) for random L, R (interpolation, then gcd with y^P - y and equal-degree splitting), and
each root is kept only if the rank really drops. Roots that lie only in an extension of F_P are missed.

**Check.** `verify` rebuilds the closure of (eta, 1) under (A, J) and (C, t) up to length k from A, C, eta
alone and checks dim E_k and admissibility (rank of the stacked pairs = rank of the columns) and A eta = C eta.
Every result reported below passed this check. This check is independent of the move logic but uses the
same modular arithmetic.

## 2. Target (a): the opening and d_4, d_5, d_6 [M]

`test_opening.py`: after two generic stages (orders 1, 2), the special-node polynomial for chain(y, 2, 3)
has one root in F_P; the chain gives stages of orders 3, 4 with the same node, and three generic stages of
order 4 finish: **8 stages at k = 4, d = (0,0,1,2,3)**, verified. With a fresh random node instead, the chain
move is infeasible (only psi = ev_0 survives), which is why the generic beams missed it.

Beam search (`search.py`, B = 20, chains m <= 3, all earlier nodes, 2 fresh nodes, special nodes, L in {0,H}):

| k | 4 | 5 | 6 |
|---|---|---|---|
| stages found [M] | 8 | 11 | 14 |
| d_k | 3 | 5 | 7 |
| generic beam of `../growth_measure` [Q] | 9 | 12 | 15 |
| lower bound d_k >= [Q] (proved for tableaux; for all admissible systems only d_4 >= 3) | 3 | 5 | 7 |

So the best known counts are rediscovered at k = 4, 5, 6 in under 2 seconds each. In all three the special move
is the opening chain(xi, 2, 3); all three (k = 4 included) also use repeated nodes for later stages.

**Lower bounds (corrected after the checks).** The bounds d_k >= 3, 5, 7, 9, 11 (k = 4..8) are proved for
(generalized, minimal) tableaux, not for arbitrary admissible systems. So the statements "N(5) = 11,
N(6) = 14, N(7) = 17" are conditional on these bounds holding for all admissible systems. Exception: checker A
proved d_4 >= 3 for every admissible system (`../checks/game_search_a/CHECK.md`), so, with the system over Q
below, **N(4) = 8 exactly**.

## 3. Target (b): k = 7..16, and lifting to Q

Same beam (B = 20, seed 1, lam = 1; `logs/s<k>_B20.log`, `res/s<k>_B20.json`). "rational mode" (special = 2)
accepts a special node only if its rank-drop locus, after removing the roots 0 and earlier nodes, has degree 1
modulo P. This is a heuristic filter (a degree computed modulo P); what establishes rationality is the replay
over Q (`replay_q.py`, `env_q.py`, python-flint, random small integers for all generic choices), verified
there from (A, C, eta) [X].

| k | 7 | 8 | 9 | 10 | 11 | 12 | 14 | 16 |
|---|---|---|---|---|---|---|---|---|
| this search, all special nodes [M] | **17** | **21** | **25** | **29** | 35 | 40 | 52 | 66 |
| rebuilt and verified over a cubic field with 3 real roots (`replay_q.py`) [X] | **17** | **21** | | | | | | |
| rational mode, rebuilt and verified over Q [X] | 18 | 22 | 26 | 31 | 36 | (43 [M]; replay stopped) | | |
| wider beam B = 60 (Section 4) [M] | | | | | 34 | 39 | 51 | |
| B = 20 with layer macro moves (Sections 5, 7) [M] | | | | | | 40 | **50** | **61** |
| generic beam, `../growth_measure` [Q] | 19 | 23 | 28 | 33 | 37 | 42 | 54 | 67 |
| pipeline with known starting systems [Q] | 20 | 26 | 31 | 36 | | 47 | | |
| plain pipeline N1(k) (formula; rebuilt here by `pipeline.py` at k = 8, 10, 12) | 25 | 29 | 33 | 37 | 46 | 51 | 61 | 77 |

| lower bound d_k + k + 1 from d_k >= 9, 11 [Q] (proved for tableaux only) | 17 | 20 | | | | | | |

(Macro moves, B = 20, beyond the table: **73 at k = 18, 87 at k = 20, 114 at k = 24, 154 at k = 29** [M];
plain pipeline N1 = 89, 101, 134, 177.)
In the first row only 17 and 21 (k = 7, 8) are known exactly (second row, [X]); the others are [M].

d-sequences [M]: k = 10: d = (0,0,1,2,3,5,7,9,12,15,18), i.e. the numbers of stages of order j = 1..9 are
1,1,1,2,2,2,3,3,3. k = 7: d_7 = 9, equal to the bound d_7 >= 9 quoted in `../relaxed_games/NOTES.md` from
`../one_more/LEADS.md`. That bound is proved for tableaux, not for every admissible system (checks), so
N(7) = 17 is conditional on it.

**Reproducibility.** The stored results `res/s4..s10_B20.json` were produced by an older version of
`env.py`/`search.py` (before the special-node polynomial was taken as a gcd of two projections and the
macro/pruning options were added). The current code with the same arguments gives 22 at k = 8 and 30 at k = 10
(checker B), not 21 and 29. The stored systems themselves are valid (both checkers re-verified them from
(A, C, eta)); only the search trajectory is not reproduced exactly. Note: `env.verify` now calls
`env._tables(k)` itself, which is needed when a system is loaded from JSON without constructing a State.

**Lifting.** k = 4, 5, 6 (8, 11, 14 stages) and the rational-mode systems for k = 7..11 (18, 22, 26, 31, 36
stages; `res/qr7..qr11.json`) were rebuilt over Q and verified there [X]: dim E_k = number of stages, admissible at k, A eta = C eta. All
special nodes used there are rational (for example 18/5 for the opening). The heights grow (up to 426 bits
in A at k = 8), which does not matter for the count. **The 17-stage system at k = 7 uses a special node whose rank-drop locus over Q is an irreducible cubic**
(at the move chain(y, 2, 6); the rational factor of the locus is not a rank drop). `nf.py` adds arithmetic in a
number field K = Q[x]/(g) and generic Gaussian elimination, and `replay_q.py` extends Q by a root of such a
factor when no rational special node exists. **Result [X, over Q(xi)]: the 17-stage system at k = 7 was
rebuilt exactly over K = Q[x]/(g), g = 256483885003 x^3 + 33271160180 x^2 - 382165844 x - 55246464, and verified
there: dim E_7 = 17, admissible at 7, A eta = C eta** (`res/qnf7_test.json`; 0.5 s). The later special node
(chain(y, 1, 7)) has a linear locus over K. g is irreducible over Q (a factor returned by FLINT's factorization)
and has three real roots (about -0.1282, -0.0417, 0.0403). [P] Every condition checked (ranks, nonvanishing)
is preserved by a field embedding K -> R, so each real root gives a **real system with 17 stages admissible
at 7**. Together with d_7 >= 9 (if it applies to all admissible systems, see above) this gives N(7) = 17.
**The 21-stage system at k = 8 was rebuilt the same way** over K = Q[x]/(83189987195 x^3 + 10823601004 x^2
- 117365068 x - 17762256) (irreducible, three real roots near -0.1281, -0.0418, 0.0398) and verified there
(`logs/lift_nf.log`, 1.3 s). So **N(8) <= 21 over the reals**. The replays of the 25- and 29-stage systems
(k = 9, 10) stop at a later special move chain(y, 1, 9) for which `replay_q.py` found no root in the cubic
field. [H] They probably need a tower of two extensions, which `replay_q.py` does not support; the gcd
polynomial over the cubic field was not factored, so this is not established. Rational mode gives 26 and 31 over Q there.

**Pipeline as a cross-check of the environment.** `pipeline.py` builds Theorem 1's pipeline with `add_stage`
(which checks Lemma A at every stage). It gives exactly N1(k) stages for k = 3, 4, 6, 8, 10, 12 (7, 12, 18,
29, 37, 51), all admissible by `verify`; its dim E_k is smaller (10, 27, 48 at k = 4, 8, 12) because some
stages of order >= k are not needed at level k.

## 4. Wider beams at k = 11..14 and an empirical formula [M], [H]

B = 60, seed 2 (`logs/wide.log`, `res/w<k>_B60.json`): **34 stages at k = 11 and 39 at k = 12** (B = 20 gave 35, 40).
All counts found for k = 4..12 agree with

  N(k) = k + 1 + sum_(j=1..k-1) ceil(j/3),   i.e. the numbers of stages of order j are 1,1,1,2,2,2,3,3,3,4,4,...

(k = 4..12: 8, 11, 14, 17, 21, 25, 29, 34, 39). It fails from k = 13 on in the plain searches: B = 60 gives 46 at
k = 13 and 51 at k = 14 (formula: 44, 50), and beams pruned to the formula's d-profile (Section 7, target
pruning) found **no** system at k = 13 (slack 0, B = 60, `logs/t13.log`) or k = 16 (slack 1, B = 60,
`logs/t16.log`). The macro-move searches (Section 5) equal it at k = 14 (50) and beat it from k = 16 on:
61, 73, 87, 114 at k = 16, 18, 20, 24 against 62, 76, 91, 125. [H] This is an observation from heuristic searches, not a
proof that these counts are least, and not a statement for larger k. The structure of the 39-stage system
(`analyze.py`): after the opening, every stage is useful at 2 or 3 consecutive levels ending at its order
(intervals [h-1, h] or [h-2, h]); the stages useful at 3 levels are mostly chain ends and special-node stages.
In the pipeline, by contrast, a stage of order i is useful at about sqrt(2i) levels. A family with
ceil(j/3) stages per order has N(k) ~ k^2/6, which beats the pipeline's 0.943 k^(3/2) only for k below
about 27 (k = 20: 91 against 99; k = 29: 175 against 169). So this structure improves the lower-order terms at
moderate k but cannot change the constant; that needs long intervals as in the pipeline.

## 5. Target (c): k = 16..24 against the pipeline [M]

Plain beam (B = 20, same moves): **66 at k = 16, 80 at k = 18, 96 at k = 20, 134 at k = 24** (generic beam [Q]: 67, 84, 98, 136;
pipeline with the best sequences [Q]: 99 at k = 20 (and 137 at k = 25, a different k); plain pipeline N1 at
k = 16, 18, 20, 24: 77, 89, 101, 134). So without macro moves the beam only ties the plain pipeline at k = 24.
At k = 29 the plain beam gives 193 (`logs/s29_B20.log`), worse than the pipeline (169 best sequences, N1 = 177). d-sequence at k = 20:
see `logs/s20_B20.log`. The beam's per-order counts grow faster than ceil(j/3) from about j = 12 on (B = 20
is too narrow there; compare Section 4), so these are upper bounds only.

**With macro moves** (layers and distinct-node J-chains, Section 7; GS_MACRO = 2,3,4,5, B = 20, `logs/mac20.log`):
**61 stages at k = 16** (plain beam 66, N1 77), **73 at k = 18** (plain beam 80, N1 89), **87 stages at
k = 20** [M] (96 without them, 98 for the generic beam, 99 (best sequences) / 101 (plain) for the pipeline),
**114 at k = 24** (`res/mac24.json`; N1 = 134) and **154 at k = 29** (`res/mac29.json`, GS_MACRO = 2..6, 1.5 h;
pipeline 169 with the best sequences, N1 = 177).
At k = 20, d = (0,0,1,2,3,5,7,10,13,16,19,23,27,31,35,40,45,50,55,60,66): the numbers of stages of order
j = 1..19 are 1,1,1,2,2,3,3,3,3,4,4,4,4,5,5,5,5,5,6 (sum 66; corrected after the checks). At k = 29 they are
1,1,1,2,2,3,3,3,3,4,4,4,4,5,5,5,5,6,6,6,6,6,6,6,6,6,7,8 (sum 124). The pipeline's r_j are
1,2,2,3,3,3,4,4,4,4,5,5,5,5,5,6,...,6 (j = 16..21), 7,...: a value m is held for m orders. In the macro-move
systems the values 3, 4, 5 are held for 4, 4, 4-5 orders, and the counts are about r_j - 1 over most of the range,
i.e. one stage per order fewer than the pipeline. The last orders before k are distorted by the end game (the
value 6 held for 9 orders at k = 29 ends with 7, 8). Moves used at k = 20: 12 layers (lengths 2-5, starting at
orders 7-18), 2 special opening-type chains, 14 special single stages, 14 repeated-node stages, 15 fresh
single stages; the distinct-node J-chains were never chosen. [H] The data up to k = 29 are consistent with a value m being held for m + O(1)
orders, which would give the pipeline's leading constant 0.943 k^(3/2) with smaller lower-order terms (154
against 169 at k = 29). They show no sign of a value m being held for about 2m orders (which would give about
0.67 k^(3/2)). So the search improves the counts at k = 16..29 by 12 to 23 stages but gives no evidence that the
constant changes.

## 6. What this implies for S_lin [M, linear problems only, needs lifting]

By the joining theorem (Theorem 2 and Corollary 3 of `../quadratic/construct/NOTES.md`),
S_lin(e + e' + 2) <= N(e) + N(e'). Checker B rebuilt and checked the joined systems modulo P (`join_b.py` in
`../checks/game_search_b/`) and gives, for **ordinary tableaux** [M]:

| order p | 32 | 34 | 35 | 36 | 38 | 40 | 42 | 50 |
|---|---|---|---|---|---|---|---|---|
| joined count (N(e) + N(e')) | **111** (N(14) + N(16)) | 122 | 133 | 134 | 146 | 160 (first part: the k = 20 macro system) | 175 (174 only as a system with z) | 228 |
| joined pipelines [Q], same order | | | | | | 184 | | 258 |

Also S_lin(20) <= 2 N(9) = 50 and S_lin(24) <= 68 [M]; at those orders the project's full methods are smaller
(47 and 65 [Q, README table]). **At order 32 the joined count 111 is below the 118-stage method of the README
table** (that method is for all trees; 111 is for linear problems only). With N(29) <= 154 also
S_lin(60) <= 308 as a system with z (joined pipelines: 338 [Q]); not checked as an ordinary tableau.

Hypotheses still missing before any of these can be used:
(i) characteristic 0 with real nodes: N(9), N(11) and N(14..29) are known modulo P only (k <= 8 are exact,
Section 3);
(ii) z = 1 for the first part, which needs every eta_s != 0; some stored exact systems (s5/q5, qr6, qr7, qr8)
have zero entries of eta;
(iii) z_s != 0 for an ordinary tableau (or the repair of `../quadratic/construct/NOTES.md`).
I did not check whether a better bound at these orders is recorded elsewhere in the project.

## 7. Search methods beyond the fixed beam

- **Pipeline-seeded beam** (`seeded.py`: the beam starts from prefixes of the pipeline of `pipeline.py` with
  15, 25, 35, 42 stages at k = 12): 43 stages at k = 12, worse than the unseeded beam (40; 39 at B = 60) and
  better than the pipeline (51). The pipeline prefixes are a poor start at this k. At k = 20 (prefixes of 40, 60, 75, 88 of the 101
  pipeline stages): 98, against 96 unseeded (`logs/seed20.log`).
- **Policy search** (`policy.py`): a policy is a greedy rule that scores each candidate move by a weighted
  decrease of the dimensions u_j (weights by distance j - front, 8 weights) per added stage, plus bonuses for
  repeated nodes, special nodes and chain lengths; a (1+4) evolution strategy tuned the 12 parameters on
  k = 8, 10, 12 (30 generations, `logs/policy1.log`). It stayed at 21, 31, 41 (beam: 21, 29, 39) and gave
  69, 101, 144 at k = 16, 20, 24 (plain beam 66, 96, 134; plain pipeline N1 77, 101, 134). **Negative result:** a
  one-step greedy rule of this kind does not capture the structure; its counts are close to the generic beam.
- **Macro moves** (`env.py`, `layer`, `jchain_distinct`, enabled by GS_MACRO): a layer of m stages with fresh
  distinct nodes and functionals psi o p_i (the pipeline's layer, with psi free) and a J-chain with distinct
  nodes (functionals psi o J^(m-i)). [P] Legal if (sufficient condition only; corrected after the checks) psi annihilates p_0 U_(H-1) + sum_i p_i J U_(H+i-2), resp.
  J^m U_(H-1) + sum_i J^(m-i)(t - y_i) U_(H+i-2) (multiplication resp. integration predecessors inside the
  block; the others from the old rows). Every stage is again checked by Lemma A when added.
- **Target pruning** (GS_TSLACK = s): the beam drops states in which #{stages of order < j} already exceeds
  sum_(i<j) ceil(i/3) + s for some j (an exact pruning for the question "is the formula of Section 4
  reachable at this k", since these counts only grow).
- **Which ideas worked:** (1) the special nodes (rank drop of the chain constraints) — they give the opening and
  all small-k gains; (2) wider beams (B = 60) at k <= 14; (3) the pipeline's layer as a macro move with a free
  functional psi, combined with the special single stages — this is what beats the pipeline at k = 16..29 by
  12 to 23 stages. Did not help: pipeline-seeded starts, the greedy policy family, distinct-node J-chains.

## 8. Files

All in this folder; the same files and the results are in `~/rk_gamesearch/` on the workstation (results
`res/*.json` with nodes, orders, functionals, A, eta and the move log; logs `logs/*.log`), copied back here
for the finished runs.
- `linalg.py`: modular linear algebra and root finding (numba). `env.py`: the environment (Section 1), macro moves,
  `verify`. `search.py`: beam (options GS_MACRO, GS_TSLACK). `analyze.py`: useful levels of each stage.
- `pipeline.py`: Theorem 1's pipeline in the environment. `seeded.py`: beam from pipeline prefixes.
  `policy.py`: greedy policies tuned by an evolution strategy.
- `env_q.py`, `nf.py`, `replay_q.py`: replay of a modular move sequence over Q or a cubic field (chain moves only;
  layer and J-chain moves are not supported yet).
- `test_opening.py`; shell drivers `launch.sh` (pinned, memory-capped, PID recorded), `lift_small.sh`,
  `lift_rat.sh`, `rat_wide.sh`, `lift_nf.sh`.
Commands, from `~/rk_gamesearch` with `venv/bin/python` (numba, python-flint):
  `python search.py 12 60 2 1.0 1,2,3 -1 2 1 1 res/w12_B60.json` (39 stages, about 2.5 min);
  `GS_MACRO=2,3,4,5 python search.py 20 20 1 1.0 1,2,3 -1 2 1 1 res/mac20.json` (87 stages, about 13 min);
  `python replay_q.py res/s7_B20.json 1 20 out.json` (17 stages over the cubic field, 0.5 s).

## 9. Open points and next steps

- Lift the macro-move systems (k = 14..29) to characteristic 0: `replay_q.py` must learn the layer move, and
  replays need towers of number fields when several special nodes are irrational, or else rational mode.
  Heights grow fast (10^4 bits in A at k = 9 over Q), so a replay at k = 20 over Q may be expensive.
- Whether the layer + special-node structure changes the constant: the runs up to k = 29 suggest it does not
  (Section 5); wider beams at k >= 30 and a policy program that reproduces the k = 20 move pattern (layers of growing length started
  every order, special single stages in between) would settle it for all k.
- Prove d_5 >= 5, d_6 >= 7, d_7 >= 9, d_8 >= 11 for all admissible systems (checker A did d_4 >= 3); then
  N(5) = 11, N(6) = 14, N(7) = 17.
- Exhaustive search at k = 7, 8 modulo small primes remains the way to learn true values.

### Workstation jobs (final status, 2026-12-11)

All finished or stopped; PIDs in `~/rk_gamesearch/pids.txt` (copy: `pids.txt`).
- core 18, PID 707772: macro beam k = 24, finished (114 stages).
- core 19, PID 707776: macro beam k = 29, finished (154 stages).
- core 20, PID 700653: plain beam k = 29, finished (193 stages).
- core 33, PIDs 665896 / 682325 (Q replay of the rational-mode 43-stage system at k = 12, running for 2 h) and
  673422 (queued `rat_wide.sh`): stopped by the agent at 07:01 as no longer useful (the k = 12 rational system
  is worse than the modular ones, and the number-field lifts of Section 3 supersede `rat_wide.sh`).
