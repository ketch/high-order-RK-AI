# Span-closure order verifier: proof, review, tests

Date: 2026-12-12. Task from the realization supervisor (user's request of 2026-12-12): make the span-closure
order verifier a reviewed project tool, with a number-field version. Folder: `realization/checks/tools/spancheck/`.
Usage and formats: `README.md`. Labels: [P] proved here by hand, [X] exact computation, [M] computation modulo a
prime, [N] numerical, [Q] quoted (location given).

**Credit.** The idea and the first proof sketch are D. K. Zhang's
(`external/RKResearch/ai-generated/research/rk-filtered-exact-order-verification/README.md`, with `verifier.js`,
`replay.js`; Zhang agreed to any use of his archive). The project's first implementation is
`realization/checks/zhang_review_b/code/spancheck.py` (check B of the Zhang-archive review). This folder contains a
new implementation written from the proof below; it reuses the structure of check B's `check()` (same scheduling
order, so the candidate counts can be compared) and none of Zhang's code.

## 0. Notation

- s = number of stages; A = (a_ij) an s x s matrix and b a vector with entries in a commutative ring R (A need not
  be lower triangular: explicit, DIRK and fully implicit tableaux are all covered).
- p >= 1 = the order to be checked. A rooted tree t has order |t| (number of vertices) and grade gr(t) = |t| - 1.
  A tree is written by the multiset of the subtrees at its root: t = [t_1, ..., t_m]; the leaf is [] (written `*`).
- Butcher's density: gamma(leaf) = 1, gamma(t) = |t| gamma(t_1) ... gamma(t_m).
- Stage weight vector u(t) in R^s: u(leaf) = 1 (all ones), u(t) = (A u(t_1)) o ... o (A u(t_m)), where o is the
  entrywise product. The order condition of t is b.u(t) = 1/gamma(t). The tableau has order >= p iff the conditions
  of all trees with |t| <= p hold. (This is the standard form for any RK tableau; u(t) is the vector of the
  "internal" elementary weights, Phi(t) = b.u(t).) These are the conditions of the autonomous form: u(leaf) = 1
  means c = A1 (row sums of A). The tool never reads c (a `c` line is an error), so for a tableau whose intended c
  differs from A1 the results concern the autonomous conditions only (remark R2 of check A,
  `realization/checks/spancheck_tool_a/CHECK.md`).
- Merge (Butcher product of roots, Zhang's "rooted sum"): for t = [t_1..t_m] and t' = [t'_1..t'_n],
  t . t' = [t_1, ..., t_m, t'_1, ..., t'_n]. Then |t . t'| - 1 = gr(t) + gr(t'), and leaf . t = t.
- The joint space V = R^s (+) R[x]_{<p} (polynomials of degree < p, multiplied with truncation of degrees >= p;
  this is R[x]/(x^p)).
- Joint vector of a tree: J(t) = (u(t), e(t) x^{gr(t)}) with e(t) = |t|/gamma(t). Leaf: J(leaf) = (1, 1).
- Extension E(v, f) = (A v, I f), where I(x^k) = x^{k+1}/(k+1) for k <= p-2 and I(x^{p-1}) = 0 (integration from 0,
  truncated). Product M((v, f), (w, h)) = (v o w, f h mod x^p). Functional l(v, f) = b.v - sum_k f_k/(k+1)
  (= b.v - integral_0^1 f). E is R-linear, M is R-bilinear and symmetric, l is R-linear, and J(leaf) is the identity
  of M.

**Hypothesis (H):** 1, 2, ..., p are units of R. For a field K this means char K = 0 or char K > p (Zhang's "p! is a
unit"). It is needed for I, for l, and for 1/gamma(t) (all prime factors of gamma(t) are at most |t| <= p).

## 1. The span-closure lemma [P]

**Identities.** For trees with the indicated grades (all < p):
(J1) gr(t) <= p-2 implies J([t]) = E(J(t));
(J2) gr(t) + gr(t') <= p-1 implies J(t . t') = M(J(t), J(t'));
(J3) l(J(t)) = b.u(t) - 1/gamma(t), so the condition of t is l(J(t)) = 0.

Proof. (J1): u([t]) = A u(t). The polynomial part of E(J(t)) is e(t) x^{|t|}/|t| (no truncation since
|t| - 1 <= p-2), and e([t]) = (|t|+1)/gamma([t]) = (|t|+1)/((|t|+1) gamma(t)) = e(t)/|t|. (J2): u(t . t') =
u(t) o u(t') by the definition of u. For the polynomial part, e(t) = |t|/gamma(t) = 1/(gamma(t_1)...gamma(t_m)), so
e(t . t') = e(t) e(t'), and x^{gr t} x^{gr t'} = x^{gr(t . t')} has degree <= p-1 (no truncation). (J3):
integral_0^1 e(t) x^{|t|-1} dx = e(t)/|t| = 1/gamma(t). []

**Decomposition.** Every tree t with gr(t) >= 1 is either [t'] with gr(t') = gr(t) - 1 (one subtree at the root), or
t = t_1 . t_2 with gr(t_1), gr(t_2) >= 1 and gr(t_1) + gr(t_2) = gr(t) (two or more subtrees at the root: split
them into two nonempty groups).

**The algorithm (abstract form).** Candidates are pairs (vector, tree). Keep a list L of retained candidates, each
with its grade. Start with the leaf (grade 0), which is retained. Process candidates in an order in which grades
never decrease. When a candidate c of grade g is processed, it may be discarded only if its vector lies in the
R-span of the vectors of the candidates retained before it; otherwise it is retained. (In a field, "retained iff it
enlarges the span" is the strictest such rule; retaining more is allowed and only costs time.) When c is retained,
schedule E(c) (tree [t_c]) with grade g+1 and, for every nonleaf retained candidate c' (c itself included), M(c, c')
(tree t_c . t_c') with grade g + gr(c'); candidates of grade >= p are not scheduled.

Two facts about any run:

(F1) Each candidate's vector is J of its tree. (Induction over the scheduling, using (J1), (J2): the scheduled
grades are <= p-1, so the truncations never act.)

(F2) Scheduling raises grades (E adds 1; M adds gr(c') >= 1). Hence when the first candidate of grade g is
processed, every candidate of grade g has been scheduled, and every candidate of grade < g has been processed.

Let S_g be the R-span of the vectors of retained candidates of grade <= g, at any time after all candidates of
grade <= g have been processed (S_g does not change afterwards, by F2).

**Lemma 1 (closure).** Consider a run in which all candidates of grade <= G were processed (G <= p-1). Then for
every tree t with g = gr(t) <= G, J(t) lies in S_g (so in S_G). (Under the early exit of Theorem (b) the run stops
inside some grade; Lemma 1 and Theorem (a) are then applied only to the grades below it, which were processed
completely. Remark R1 of check A.)

Proof by strong induction on g = gr(t) (every grade involved is <= G, so the S_h used below are defined). First, every processed candidate c of grade h lies in S_h: either it was retained,
or it was discarded and lies in the span of candidates retained before it, which have grade <= h (grades never
decrease). g = 0: t is the leaf, which is retained. g >= 1, case t = [t']: by induction J(t') = sum_r lambda_r J(r)
over retained r of grade <= g-1. By (J1) and linearity, J(t) = E(J(t')) = sum_r lambda_r E(J(r)). Each E(J(r)) is
a scheduled candidate of grade gr(r)+1 <= g, so it lies in S_{gr(r)+1}, which is contained in S_g. Case t = t_1 . t_2
with g_i = gr(t_i) >= 1: by induction J(t_1) = sum_r lambda_r J(r) (r retained, gr r <= g_1) and J(t_2) =
sum_q mu_q J(q) (q retained, gr q <= g_2). By (J2) and bilinearity, J(t) = sum_{r,q} lambda_r mu_q M(J(r), J(q)).
If r is the leaf, M(J(r), J(q)) = J(q), which lies in S_{g_2}, inside S_g; the same if q is the leaf. If both are
nonleaf, M(J(r), J(q)) was scheduled when the later of r, q was retained (M is symmetric), with grade
gr r + gr q <= g <= p-1, so it lies in S_{gr r + gr q}, inside S_g. []

**Theorem.** Assume (H).
(a) For a run in which all candidates of grade <= g were processed: if l vanishes on the vectors of all retained
candidates of grade <= g, then the conditions of all trees of order <= g+1 hold. In particular, if l vanishes on
all retained candidates of a complete run, the tableau has order >= p.
(b) (Early exit, "first failing tree".) Test l on each candidate when it is retained. If the first retained
candidate with l != 0 has grade g and tree t, then all trees of order <= g satisfy their conditions and t, a tree of
order g+1, does not. So g+1 is the smallest order q for which some tree of order q fails ("the first failing order"),
and t is one failing tree of that order (not necessarily the only one).
(c) (Size, R a field, or R a ring with the rule below.) The retained vectors are linearly independent, so at most
dim V = s + p are retained, at most s + p - 1 of them nonleaf, and the number of candidates evaluated is at most
1 + (s+p) + (s+p-1)(s+p)/2.

Proof. (a) By Lemma 1 each J(t) with gr t <= g is a combination of retained vectors of grade <= g, and l is linear;
(J3). (b) The candidates of grade < g were all processed before t (F2) and all of them that were retained passed,
so (a) applies with g-1; t is an actual tree by (F1), and l(J(t)) != 0 is its condition by (J3). (c) In a field,
each retained vector is outside the span of the earlier ones. The candidates: the leaf, at most one extension per
retained candidate, and at most one product per unordered pair (with repetition) of nonleaf retained candidates. []

**Each step of the algorithm is needed** (remark R3 of check A; its mutant runs, `logs/mutants.log` there [Q]; the
first two examples rerun here with the corrected tool and with mutants generated from it [X]):
(i) Without the product of a candidate with itself, the 3-stage tableau A = diag(1/3, 0, 0), b = (3/2, -3/2, 1)
is reported to have order 3. In fact c = (1/3, 0, 0), b.1 = 1, b.c = 1/2, b.Ac = 1/6 hold, and the tree [*,*]
fails: b.c^2 = 1/6, not 1/3 (the tool: first failure at order 3, tree [*,*], residual -1/6). The only product
that produces [*,*] is the product of the candidate [*] with itself.
(ii) With the span test on the stage part u(t) only (dropping the polynomial part of J), explicit Euler (A = [0],
b = [1]) is reported to have order 5, since u(t) = 0 for every tree other than the leaf; the polynomial part is what
keeps the candidate [*] (the tool: first failure at order 2, tree [*], residual -1/2).
(iii) Without processing in grade order (first in, first out), wrong first-failure reports occur: 14 of 100 planted
cases in check A [Q]. This is the reason for F2.

**Ring version and points.** Over a commutative ring R satisfying (H), (a) and (b) hold with "holds" meaning
"the residual is 0 in R" and "fails" meaning "the residual is nonzero in R". The program decides membership in the
span by reduction against a reduced row echelon basis whose pivots are units (a candidate whose remainder is 0 is an
R-combination of the retained vectors; a remainder whose first nonzero entry is not a unit is never used as a pivot:
see Section 3). With pivots in distinct columns, (c) holds for such rings as well. For a ring homomorphism
phi: R -> C (a "point", e.g. the real root theta* of m, or a real point of a tower), conditions that hold in R hold
at phi. A residual rho that is a unit of R satisfies phi(rho) != 0 for every phi. So if the program reports the first
failure at order q with a unit residual, then at every point the conditions through order q-1 hold and the reported
tree of order q fails: the first failing order at every point is q.

**Comparison with Zhang's statement** (`rk-filtered-exact-order-verification/README.md`, [Q]). His hypotheses (a
field in which p! is a unit), his algorithm (increasing grade, retain iff the span grows, extension and rooted sums
with every nonleaf retained so far including itself, grades >= p omitted), his bound 1 + (s+p) + (s+p)(s+p-1)/2,
and his conclusion (sufficiency through order p; on failure, a tree of the smallest failing order) agree with the
theorem above. His proof sketch is the same induction. Points that his sketch leaves implicit and that the proof
above makes explicit: (i) F2, that every candidate of grade g is scheduled before grade g is processed (needed for
the early exit); (ii) that the truncations x^{p-1} -> 0 and degrees >= p never act on the joint vectors of trees of
grade <= p-1 (F1); (iii) the leaf terms in the expansions (handled because the leaf is the identity for M);
(iv) that the stored candidate vectors must be the unreduced J(t) (true in his code and in ours), so that the
failing candidate is an actual tree. His ring remark (submodule spans, with certificates) is consistent with the
ring version above; he notes that the size bound does not follow from the ring argument; with unit pivots in a
reduced echelon form it does. No disagreement with his statement was found [P].

## 2. Review of the first implementation (check B's `spancheck.py`) against the proof

File: `realization/checks/zhang_review_b/code/spancheck.py` (163 lines) with `rkcore.read_tableau`; not edited.

| lines | what | verdict |
|---|---|---|
| 18-35 | fields Q (Fraction) and F_P | correct; F_P: no primality check, no check P > p (inv of k <= p then raises ValueError with an unclear message) |
| 42 | inv[k] = 1/k, k = 1..p | correct; this is (H) |
| 44-68 | reduce / insert: reduced row echelon basis with pivot 1, kept fully reduced | correct: remainder 0 iff in the span (field) |
| 70-74 | ext = E | correct (x^k -> x^{k+1}/(k+1), x^{p-1} dropped) |
| 76-83 | rsum = M | correct (truncated product) |
| 85-86 | functional = l | correct |
| 88-106 | leaf tested, inserted, extension scheduled at grade 1 if p >= 2 | correct |
| 107-124 | heap ordered by (grade, counter): grades never decrease (F2); candidates built from the stored unreduced vectors (F1); trees as sorted tuples of root subtrees; l tested on retained candidates only; extension and products with retained[1..k] (nonleaf, itself included) scheduled | correct |
| 119 | on failure, 'retained' does not count the failing candidate | cosmetic |
| rkcore 16-39 | exact parsing with Fraction (decimals, p/q) | correct for well-formed lines; three silent behaviors (not fail-fast): duplicate entries overwrite; extra tokens are ignored (`a 2 1 1/2 0.7` is read as 1/2); index 0 is accepted and acts by Python's negative indexing (`a 2 0 1/2` sets a_{2,2}); the last two found by check A (C7; `realization/checks/spancheck_tool_a/inputs/checkB_extra_tokens.txt`, `checkB_index0.txt`) [Q]; rkjit layout and number fields not supported |
| 140-162 | command line | exit status always 0 (a failure is visible only in the text) |

**Verdict [P]:** no mathematical discrepancy between the first implementation and the proof; its results in check B
stand. The silent parser behaviors above do not affect check B's committed results [H]: the files it checked (oddGBS,
parallel `*_pipe_exact.txt`) were read by this tool, which rejects such lines, with identical results (Section 4). The issues are robustness and scope; all are fixed in the new tool: duplicate entries and malformed lines are
errors; primes are tested (Miller-Rabin, deterministic below 3.3e24) and must exceed P; exit status 0/1/2 (all hold /
a failure / an error); rkjit layout; number fields, rings Q[x]/(m) and towers; faster arithmetic (common
denominators, one normalization per dot product). The interface `python3 spancheck.py FILE P [PRIME]` and
`--perturb i j delta` are kept.

**The new code against the proof.** `spancheck.check()` is the algorithm of Section 1 with the strict rule, over a
ring object R: `insert` reduces against the basis (pivot entries 1, fully reduced) and, if the remainder is nonzero,
asks `R.inv_or_split` for the inverse of its first nonzero entry (a non-unit raises, Section 3); `ext`, `prod`,
`functional` are E, M, l; the heap holds (grade, counter, ...) so that grades never decrease and the order inside a
grade is the scheduling order (as in check B and in Zhang's `verifier.js`); the stored vectors are the unreduced
J(t); a failure is reported only after `R.inv_or_split(residual)` succeeds (the residual is a unit, Section 1, ring
version).

## 3. Rings Q[x]/(m) and towers: what the exact modes certify

- **Q** (rational tableaux; `NumberRing` with g = x). [X] over Q.
- **Q[x]/(m)**, m in Q[x] given in the file (`field` line or one `var` line). The program works modulo g = the
  squarefree part of m, so in a reduced ring (a product of number fields), and uses dynamic evaluation: when a
  nonzero remainder has a first entry a that is not a unit (gcd(a, g) = h != 1), g = h q with gcd(h, q) = 1 and
  Q[x]/(g) = Q[x]/(h) x Q[x]/(q) (Chinese remainder theorem). With a `root lo hi` line (Sturm's theorem checks that
  (lo, hi] contains exactly one root theta* of g and no endpoint is a root), the factor with the sign change on
  [lo, hi] contains theta*, and the run restarts modulo that factor (evaluation at theta* factors through it).
  Without a root line, both factors are checked. Each split lowers the degree, so at most deg g - 1 restarts.
  Result: [X] for every root of the final modulus (in particular theta*), by the ring version of the theorem. No
  factorization over Q and no irreducibility proof is needed.
- **Towers** Q[y1, ..., yn]/(m1(y1), m2(y1, y2), ..., mn(y1..yn)), each m_i monic in y_i (Zhang's DIRK export: degrees
  3, 3, 2; Moenius's data: 8, 2). `AlgebraRing`: basis of monomials, structure constants with one common
  denominator; units decided by solving the multiplication system (an element is a unit iff multiplication by it is
  invertible). A zero divisor stops the run (fail fast; towers are not split). If no zero divisor is met, the
  result holds at every point of the tower (every ring homomorphism to C), in particular at the real point meant by
  the source; a failure with a unit residual fails at every point.
- **Modulo a prime P** ([M]): the entries are mapped to F_P by a root r of m modulo P (or a point of the tower
  modulo P, chosen level by level); all coefficients must be P-integral, the leading coefficient of m must not be
  divisible by P (both checked: an error otherwise), and P > p. A pass is evidence, not a proof. A failure proves
  that the residual rho (an element of the ring, P-integral) is nonzero in the ring. This step uses that the
  leading coefficient of m is a P-unit: then, by Gauss's lemma, the P-integral polynomials in m Q[x] are m times
  P-integral polynomials, so phi(rho) != 0 for the reduction phi implies rho != 0 modulo m (check A, C8). For a
  non-squarefree m the conclusion still holds for the reduced ring: phi kills nilpotents, so phi(rho) != 0 implies
  that rho is not nilpotent (check A, [P]). For a field (m irreducible) a failure therefore holds at every root;
  for a reducible m or a tower it holds at some point, not necessarily the real one. A root line is not used
  modulo a prime (the program prints a warning): the roots mod P checked may all belong to factors of m other than
  the one that contains the real root (check B, correction 4).

Choice of arithmetic: pure Python (`int`, `fractions.Fraction`), no third-party package. Reasons: python-flint is not
installed on the laptop or the workstation (installing it is a download, not done here); sympy is on the laptop
only; Nemo is on the workstation only. Exact integer arithmetic in Python is reliable, and the measured times
(Section 4) are seconds to minutes for every exact certificate in the project that was tried, except ChatGPT's
58-stage order-21 tableau (see the table). For the univariate case, elements are (integer numerators, common
denominator) with x^k mod g precomputed; dot products use one common denominator and one gcd normalization.

## 4. Tests and controls

All logs in `logs/`. Laptop: quick runs; workstation: single-threaded, 16 GB cap each
(`tests/ws_job*.sh`).

| test | result | label | time, peak memory | log |
|---|---|---|---|---|
| brute force vs spancheck, 41 comparisons on 40 tableaux (ERK, DIRK, implicit; orders 1-12; repeated nodes, zero rows, unused stage, A = 0, wrong sum b, random ERK/DIRK, 5 planted b-perturbations with first failure at q+1 = 4, 7, 9, 5, 8, Q(sqrt 3), Q(sqrt 15), non-monic field polynomial, ring Q[x]/((x^2-3)(x^2-2)) with and without root) | first failing order, failing tree, and joint-span dimension at every grade agree in all 41 | [X] | 49 s total, 50 MB | `bruteforce_all.log` |
| Zhang's four F_193 rows (13-stage SDIRK P = 9, 10; 55-stage midpoint DIRK P = 20, 21) | identical: (all, 88, 21), (10, 89, 22), (all, 1134, 74), (21, 1135, 75); same DIRK over Q: order 20 exactly, fails at 21 | [M] / [X] | 3 s | `zhang_replay.log` |
| small towers Q[u,v]/(u^2-3, v^2-5) (Gauss 3; planted) vs nested-arithmetic brute force | agree (first failure 7; 3) | [X] | <1 s | `tower_small_brute.log` |
| formats and fail-fast (30 cases: rkjit layout, duplicates, bad lines, composite prime, prime <= P, root interval with 0 or 2 roots, non-squarefree m, non-monic var, zero-divisor tower, float tableau warning) | all as expected | - | laptop | `formats.log` |
| Zhang's DIRK (10,11) in its tower (degrees 3,3,2) | all trees through order 10 hold (71 candidates, 19 retained), no zero divisor; order 11 fails with a unit residual, tree [[*],[*],[[*]],[[*]]]; agrees with check A (`realization/checks/erk_dirk_map_a/exact_trees10.log`, 1205 trees, [Q]) and with our own brute force over the tower (1205 trees hold, all 1842 of order 11 fail, 243 s); perturbation a_73 += 1/1000 fails at 2 | [X] | 0.75 s, 14 MB | `zhang_dirk_tower.log`, `zhang_dirk_tower_brute.log` |
| Moenius's (9,13) in its tower (degrees 8, 2) | all trees through order 9 hold (82 candidates, 20 retained); order 10 fails, unit residual; agrees with `verify_moenius13.py` ([Q], commit 89d5032) | [X] | 14 s, 18 MB | `moenius_tower.log`; own brute force over the tower: all 486 trees through order 9 hold, all 719 of order 10 fail, AGREE (5.4 min, 105 MB), `moenius_tower_brute.log` |
| certify18 (11,18) over Q(g), degree 8 | order 11 holds (151 candidates, 27 retained); order 12 fails (unit residual); same mod a prime at all 8 roots | [X], [M] | 1.2 s, 15 MB | `certify18.log`; own brute force over Q(g): all 3047 trees through order 11 hold, 3546 of the 4766 of order 12 fail, reported tree among them, AGREE (7.7 min, 506 MB), `certify18_brute.log` |
| ChatGPT's 58-stage order-21 tableau (cgpt/order21) over Q(theta), degree 8 | all trees through order 21 hold (1185 candidates, 77 retained); order 22 fails, unit residual (about 9.9e-8 at theta*); first exact all-trees check of this tableau (before: Theorem E + all trees mod primes, FINDINGS 83 [Q]) | [X] | 157 s, 39 MB each | `cgpt_s58_p21_exact_P21.log`, `..._P22.log` |
| ChatGPT's 56-stage (order 21) and 62-stage (order 22) tableaux (cgpt/order21_56, cgpt/order22) over Q(theta) | s56: all trees through order 21 hold, order 22 fails with a unit residual [X]; s62: all trees through order 22 hold [X]; order 23 for s62: fails mod 2147483579 [M]; exact: first failure at order 23 with a unit residual, tree [[*],[*],[[*]],[[*]],[[*]],[[*]],[[*]],[[*]]], about 2.549e-01 at theta* [X] (rerun 2026-12-12, `after_corrections/cgpt_s62_p22_exact_P23.log`, 475 s, 65 MB; the first run's log here is empty, its finished workstation copy is in check B, `logs/tool_ws/`) | [X] / [M] | s56 598 s each, s62 476 s, 65 MB; mod P 0.15 s | `cgpt_s56_*`, `cgpt_s62_*` |
| oddGBS files (orders 3-15) | each holds through its order and fails at the next, as check B found | [X] | <1 s each | `oddgbs.log` |
| parallel `s*_pipe_exact.txt` (orders 10-20) | each holds through its order, fails at the next; new and first implementation agree (failing tree and candidate count); s92_p20 order 20: 2584 candidates, 110 retained; fails at 21 (2585 candidates, same tree as the first implementation) | [X] | up to about 1 min each (s92: 56 s, 21 MB) | `pipe_exact.log` |


## 5. How to reproduce

```sh
cd realization/checks/tools/spancheck
python3 tests/make_inputs.py                  # writes tests/inputs/ (refuses to overwrite)
python3 tests/run_bruteforce.py               # all cases; minutes (mpx_s37 at order 12 is the slowest, ~1 min)
python3 tests/zhang_replay.py                 # Zhang's four F_193 rows, plus the 55-stage DIRK over Q
python3 convert/zhang_tower.py inputs/zhang_dirk_s11_p10_tower.txt      # needs mpmath (laptop)
python3 convert/moenius_tower.py inputs/moenius_s13_p9_tower.txt
python3 convert/cgpt_json.py ../../../../cgpt/order21/s58-p21-exact.json.gz "21904,0,-42784,0,25816,0,-5880,0,441" \
    2.497106131498341986378449315465210517308540942346484867 ../../../../cgpt/order21/s58-p21.txt inputs/cgpt_s58_p21_nf.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
bash tests/ws_job1_bruteforce.sh; bash tests/ws_job2_cgpt21.sh; bash tests/ws_job3_pipe.sh; bash tests/ws_job4_misc.sh
python3 tests/test_corrections.py SCRATCH_DIR    # the corrections of Section 6 (seconds)
bash tests/ws_rerun_corrections.sh 1; bash tests/ws_rerun_corrections.sh 2; bash tests/ws_rerun_corrections.sh 3   # Section 6
```

## 6. Corrections after two independent checks (2026-12-12)

Checks: A (proof and code) `realization/checks/spancheck_tool_a/CHECK.md`, corrections C1-C10 and remarks R1-R3;
B (independent testing) `realization/checks/spancheck_tool_b/CHECK.md`, corrections 1-7 (B-1 ... B-7 here). Neither
check found a mathematical error or a wrong verdict of an exact run; the corrections concern the exit status of
errors (which a script could have read as "a condition fails"), the command line, the parser, a printed
approximation, the [M] mode with a root line, and the documentation. All were applied by an agent other than the author, editing only this folder.

| correction | change |
|---|---|
| A-C1, B-2: errors could exit with status 1 | `__main__` catches every `Exception` (and `MemoryError`) and exits with 2 after `error: ...` (falls back to `os._exit(2)` if printing fails); status 1 now only means "a condition fails". `assert`s replaced by explicit errors (also active under `python3 -O`). |
| A-C2: `--perturb 0 1 1` changed a_{s,1} silently | indices must satisfy 1 <= i, j <= s; `--perturb` needs exactly three arguments (i, j: ASCII integers; delta: exact rational) |
| A-C3, B-1: "(about ...)" was the value at the midpoint of the root interval | value at theta* itself: `rings.value_at_root` narrows the interval by exact bisection on the sign of g until the derivative bound guarantees relative error <= 1e-6; printed by `rings.fmt_sci` (no overflow or underflow) |
| A-C4, B-5: `--root-mod` silently ignored | an error without PRIME, for a rational tableau, and for a tower; also an error without a value or with a non-integer value |
| A-C5, R2: autonomous conditions | stated in `spancheck.py`, README.md and Section 0 (c = A1; c never read) |
| A-C6: floating-point warning missed float64 values | warns when a decimal number has >= 15 significant digits or > 16 digits after the point (`Tableau.max_sigdigits`); README calls it a heuristic |
| A-C7: check B's parser | Section 2 now lists the two further silent behaviors (extra tokens ignored, index 0 accepted) |
| A-C8: mod-P failure needs the leading coefficient of m to be a P-unit | Section 3 and README; exit status 1 without a root line explained (failure at the roots of at least one factor) |
| A-C9: `convert/cgpt_json.py` | stops without writing if the relative difference from the decimal tableau exceeds 1e-30, if a JSON value is not a string or an integer (floats rejected), or if a string is not an exact rational in this parser's syntax; checks replace `assert`s (also in the two other converters) |
| A-C10: rkjit layout identified by count | README and `tabio.py` say so; the first output line prints the count and s |
| R1: Lemma 1 under early exit | Lemma 1 and Theorem (a) now state that they concern grades that were processed completely (Section 1) |
| R3: each step needed | Section 1, after the theorem: check A's examples (product with itself; polynomial part of the span test; grade order) |
| B-3: integers above 4300 digits | `sys.set_int_max_str_digits(0)` in `spancheck.py`, `rings.py`, `tabio.py` (so also in the converters) |
| B-4: [M] mode, reducible m, root line | warning printed whenever PRIME is used with a root line (the root line is not used modulo a prime; for a reducible m the lines and exit status may concern only other factors); also a note whenever m has fewer distinct roots mod P than the degree of its squarefree part (a factor without roots mod P is not checked; this note appears in exactly the 6 [M] runs of check B's reducible (x^2-6)(x^2-5) cases); README and Section 3. Not refused, since for an irreducible m (the usual case, e.g. the README's `cgpt_s58_p21_nf.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) ... auto` example, where all 8 roots exist mod P) the [M] run is meaningful. |
| B-6: `field ... 0` accepted | a zero last coefficient of the field line is an error |
| B-7: underscores, non-ASCII digits | numbers must match an ASCII pattern (integer, p/q, decimal with exponent); indices ASCII digits; the expression tokenizer uses `re.ASCII`; variable names are checked; P, PRIME and `--root-mod` are ASCII integers |

Tests after the corrections (logs in `logs/after_corrections/`; laptop runs under a minute each; workstation,
single-threaded, 8 GB cap, `tests/ws_rerun_corrections.sh`):

| test | where | result |
|---|---|---|
| `tests/test_corrections.py` (31 cases: every former problem case of both checks, plus controls) | laptop | all as expected (`corrections.log`) |
| `tests/test_formats.py` (30 cases) | laptop | all as expected; the float-like decimals now report significant digits (`formats.log`) |
| check A, `code/run_cli_checks.sh` (run from check A's folder) | laptop | former problems fixed: missing file, `--perturb 99 1 1`, `--root-mod` without a value: exit 2 (was 1 with a traceback); `--perturb 0 1 1`: exit 2 (was a silent change of a_{4,1}); `--root-mod 5` on a rational tableau: exit 2 (was ignored); `nf_approx_midpoint`: about 4.142e-01 = sqrt 2 - 1 (was 5.000e-01, the midpoint value). `parse1.txt` is now rejected (exit 2) because it contains `1_000` (B-7, by design). All other lines unchanged (`checkA_cli_checks.log`) |
| check A, `code/compare_random.py` (7 runs, 3990 cases) and `code/compare_crt.py 150 31` (583 runs) | laptop | 0 discrepancies; the outcome distributions are identical to check A's log (`checkA_compare_random.log`, `checkA_compare_crt.log`) [X] |
| check A's six mutants, generated from the corrected `spancheck.py` (scratch copy of `make_mutants.py`) | laptop | all detected, with the same counts as in check A's `logs/mutants.log` (`checkA_mutants.log`) |
| check B, `code/run_adv.py` (87 inputs) | laptop | 0 unexpected (was 6: missing file, `--perturb` out of range and with two arguments, `--root-mod` without PRIME, `field ... 0`, `1e5000`); underscores and the Arabic-Indic digit are now exit 2 (were accepted); other differences only in message text (`checkB_adversarial.log`) |
| check B, other `adv/` files: 4400-digit integer, residual 1e-5000 over Q(sqrt 2), 5001-digit denominators, tower zero-divisor residual (P = 2, 3, 4) | laptop | the 4400-digit input is accepted (was exit 2); the 1e-5000 residual prints "about 1.000e-5000"; the zero-divisor tower still stops with exit 2 (`checkB_adv_extra.log`) |
| check B, `code/run_compare.py` (128 exact runs vs its brute force) | laptop | 0 problems (was 3: the approximations of sdirk2_sqrt2, colloc4_cbrt2_order4/5, now 4.044e-02, -1.673e-04, 5.577e-05, equal to the brute force at the root) (`checkB_compare_exact.log`) [X] |
| check B, `code/run_compare.py --prime` (128 runs) | laptop | verdict lines identical to check B's log; the same 6 entries flagged by its matching (two roots mod P of x^2-6 for a two-component m = (x^2-6)(x^2-5), correction 4), which now carry the root-line warning (where a root line is given) and the note on factors without roots mod P (`checkB_compare_prime_auto.log`) [M] |
| `tests/run_bruteforce.py` (41 comparisons), `zhang_replay.py`, small towers | workstation | identical to the earlier logs apart from times: all 41 agree; Zhang's four F_193 rows agree [X]/[M] |
| certify18, Zhang DIRK tower, Moenius tower (each with P, P+1, `auto`, a perturbation), oddGBS, parallel `*_pipe_exact.txt` | workstation | every result line identical to the earlier logs (the `auto` runs with a root line now also print the warning) [X]/[M] |
| ChatGPT s58 (P = 21, 22), s56 (21, 22), s62 (22) | workstation | identical to the earlier logs, including "about 9.851e-08" (s58) and "about 6.692e-09" (s56) [X] |
| ChatGPT s62 at P = 23 | workstation | first failure at 23, unit residual, about 2.549e-01, 1374 candidates, 475 s, 65 MB [X]; same tree and value as the finished first run that check B copied (`spancheck_tool_b/logs/tool_ws/`, [Q]) |
| exit status out of memory (`ulimit -v` 16-60 MB on s58) | workstation | 24, 30, 40 MB: `error: out of memory (MemoryError)`, exit 2; 16 and 20 MB: the Python interpreter itself fails to start (exit 1), before the program runs (`oom_exit_status.log`) |
| converters | laptop | `cgpt_json.py` (s56, s58, s62), `zhang_tower.py`, `moenius_tower.py` rerun into a scratch folder: outputs byte-identical to `inputs/`; a JSON with a changed entry stops ("differ ... by 0.25"), a JSON float and an underscore number stop with an error, nothing written |

Peak memory of every workstation run: at most 65 MB (cap 8 GB). Verdicts: unchanged in every rerun case.
