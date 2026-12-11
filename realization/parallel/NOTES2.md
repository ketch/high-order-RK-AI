# Parallel explicit RK methods, round 2: P(9), S_dep(8), structural lower bounds

**[2026-12-11, supervisor]** P(9) <= 3 is now exact, and P(11) <= 4: truncated GBS extrapolation methods with rational coefficients (FINDINGS 201; `../checks/parallel_conj_a/CHECK.md` Section 4, `truncgbs_check/`).
**[2026-12-11, supervisor]** Odd-step GBS extrapolation gives P(p) <= ceil(p/4) for every odd p, so P(11) <= 3, P(15) <= 4, P(7) = 2, and S_dep(9) <= 21 (FINDINGS 204; `extrap_picard/NOTES.md`).

Date: 2026-12-11. Research agent for the realization supervisor. Continues `NOTES.md` (not modified). Scripts and
logs: `round2/` here; runs on the workstation in `~/rk_parallel2/` (logs stay there).

**Checked 2026-12-11 by two independent checkers, both "holds with corrections":
`../checks/parallel2_a/CHECK.md` (checker A) and `../checks/parallel2_b/CHECK.md` (checker B). Their corrections are
applied below (marked "correction after the checks").**

**Labels.** [P] proved here by hand; [X] exact computation over Q; [M] modulo a prime; [N] numerical; [Q] quoted
(file or paper, location); [H] heuristic, interpretation or conjecture.

**Notation** (as in `NOTES.md` and `PREFIX_LEMMA.md`). A explicit RK method has s stages, strictly lower triangular
A, weights b, nodes c = A1, C = diag(c). The *level* lev(i) of stage i is the length of the longest dependency chain
ending at i (stage 1 has level 0); the *depth* is 1 + max level. In a method of depth p, levels are 0..p-1;
n_L = number of stages on level L, s_L = n_0 + ... + n_L. P processors means n_L <= P for every level.
P(p) = least P over methods of classical order p and depth p; S_dep(p) = least s over methods of order p and depth p.
"Linear order p" = the caterpillar conditions (order p for y' = M(t)y). Words w in the letters A, C; E_k, F_k,
d_k = dim F_k, row spaces, row polynomials, pivots: as in `writeup/proof/short_proofs.tex` (called SP) and
`realization/superlinear/PROOF.md` (called SL).

S_2(p) = least s with 2 processors at depth p; P_lin, S_lin: the same for linear order.

## 0. Summary

1. **P(9) <= 3 [N]** (round 1: <= 5). The cleanest witness is the 24-stage method `methods/s24_p9_d9_merged_k135.txt`
   (classical order 9, depth 9, level sizes 1,2,3,...,3, no close pairs; merged by checker A from the 25-stage k135).
   Also two 25-stage methods (`methods/s25_p9_d9_w33333333_k120.txt`, `_k135.txt`), polished to 1e-75 with quadratic
   convergence and passing both testers (Section 4.1). **P(9) >= 3 is supported numerically, not proved**: no
   2-processor solution at depth 9 in about 550 classical and 234 linear starts, against 2 regular solutions of linear
   order 9 in 60 starts at depth 10 on 2 processors (correction after the checks: the earlier "controls succeed" was too
   strong; Section 4.2). The failure is already in the **linear** (caterpillar) conditions. With 2 processors plus one
   level of width 3 (18 stages), no solution was confirmed either (Section 4.3).
2. **S_dep(8) = 11 = S(8) [N]**: three 11-stage methods of order 8 and depth 8, each with one level of 3 stages; and
   **S_2(8) <= 12 [N]** (four 12-stage methods on 2 processors). 11 stages on 2 processors were not found (7000 starts
   in round 1); for *linear* order 8, 11 stages on 2 processors exist (two tableaux stored), so the extra stage needed
   on 2 processors at order 8 (if it is needed) comes from the non-caterpillar conditions (Sections 2, 4.2).
3. **Lower bounds: no new bound on P proved.** Proved [P]: A moves stages up one level (3.1); stage order <= level
   (3.2); minimal realizations keep a *grading* with no more stages per step (3.3); under the minimal opening d_4 = 3
   the first five stages form a chain of 3 grading steps, so the column-minimal realization has at most 3 stages on
   steps 1-2 (3.4; for the method itself only if it is column-minimal); the order conditions as chain quadratures on
   the simplex (3.5); and a negative result: the exact values alone cannot force a processor bound, because across a
   window of e+1 levels they factor through one variable (Markov property of order statistics), and some completion of
   the known entries has rank <= floor(e/2)+1 (3.6). Numerically, the prefix problems of `PREFIX_LEMMA.md` are feasible
   on 2 processors (Section 5), so the obstruction at order 9 is global. Conjecture [H]: P(p) = ceil(p/4) (Section 6).
4. Methods: 14 tableaux stored in `methods/` (Section 7): the 11 of this round and three copied from checker A's
   files (the merged 24-stage k135 and the two depth-10 controls). Jobs still running at hand-back: Section 8.

## 1. Tools added in this round (`round2/`)

- `newton64.jl`: float64 Gauss-Newton on the masked unknowns (minimum-norm step from a truncated SVD, step halving
  on the 2-norm of the residual). **Calibration** (linear order 8, 2 processors, 15 stages, where solutions exist:
  26 float64 successes in 60 starts, `~/rk_parallel2/cal8`): every float64 success drops by a factor 10-100 in the
  first step, to a 2-norm of 1e-13 to 1e-14 (the float64 floor); every near miss (residual 1e-9 to 1e-7) stalls at its
  starting value. So one or two Newton steps separate points near a regular solution from the "border points" and
  local minima that the LM search also reports as successes. It is a screen, not evidence of existence; existence
  evidence is the BigFloat polish below. Points that fail the screen were never polished successfully; points that pass
  it can still fail the polish (11 of the 17 polished points that passed converged; the 6 failures are in Sections 4.1, 4.3). [N]
- `polish.jl` (round 1) at 256 or 320 bits, then `check_method.py` (both testers of `../checks/tools/`, order through p
  below 1e-50 and order p+1 violated, depth recomputed). Copies of these, and of the round-1 search `psearch.jl`, run
  on the workstation in `~/rk_parallel2/`.
- `psearch_w.jl` + `make_tables_w.py`: the search of round 1 with the right-hand sides of the *prefix* problem of
  `PREFIX_LEMMA.md` (weight omega_a = (1-t)^a/a!: beta.Phi(t) = r!/(gamma(t)(r+a)!) for a tree t with r vertices,
  the residual taken relative to the target).
- `gaps.py`, `show.py`: node gaps, row distances and simplifying-assumption residuals of a float64 solution;
  `summarize_logs.py`; `run.sh` (workstation launcher: one pinned, memory-capped, detached job per call).

## 2. S_dep(8) = 11 [N]: order 8 at depth 8 with 11 stages exists, with one level of 3 stages

Round 1 had float64 "successes" with 11 stages at depth 8 on profiles with one level of width 3 (log
`~/rk_parallel/p8s11/`, 150 starts per profile: (1,1,1,2,1,3,1) 2/150, (2,1,1,1,1,3,1) 1/150, all other 69 eleven-stage
profiles 0) and with 12 stages on 2 processors; they were not polished in round 1. All of them pass the Newton screen
(2-norm 1.5e-12 to 8e-15 in one step; `~/rk_parallel2/logs/run_nt_cands.out`). Polished at 320 bits (quadratic
convergence, final max residual 1e-94 to 1e-95) and tested with `check_method.py` (both testers PASS: defects through
order 8 below 7e-73, order 9 violated, depth 8 recomputed from the file):

| file (`methods/`) | stages | level sizes (levels 0..7) | processors | c (rounded) | max abs a_ij | min same-level node gap |
|---|---|---|---|---|---|---|
| `s11_p8_d8_w1112131_k104.txt` | 11 | 1,1,1,1,2,1,3,1 | 3 | 0, 1/4, 1/4, 1, .558, .192, 1, .838, .057, .437, 1 | 6.2 | 0.37 |
| `s11_p8_d8_w1112131_k42.txt` | 11 | 1,1,1,1,2,1,3,1 | 3 | 0, .306, 1/4, 1, .571, .143, 1, .795, .687, -.079, 1 | 43 | 0.11 |
| `s11_p8_d8_w2111131_k8.txt` | 11 | 1,2,1,1,1,1,3,1 | 3 | 0, -.285, .095, 0, .192, .558, 1, .513, .816, .338, 1 | 276 | 0.18 |
| `s12_p8_d8_w1122221_k27.txt` | 12 | 1,1,1,2,2,2,2,1 | 2 | | 6.5 | 0.11 |
| `s12_p8_d8_w2112221_k47.txt` | 12 | 1,2,1,1,2,2,2,1 | 2 | | 4.9 | 0.21 |
| `s12_p8_d8_w2122121_k85.txt` | 12 | 1,2,1,2,2,1,2,1 | 2 | | 3.5 | 0.29 |
| `s12_p8_d8_w2122211_k7.txt` | 12 | 1,2,1,2,2,2,1,1 | 2 | | 8.2 | 0.21 |

(Nodes c from the polished files, rounded to 3 digits; the "1/4" entries agree with 1/4 to the 4 digits printed by
the summary script, not checked further.) Consequences [N]:
- **S_dep(8) = 11 = S(8)**: the least number of stages for order 8 is reached at the least depth, with a level of 3
  stages (level 6, the second to last, in all three tableaux). Round 1 had 11 <= S_dep(8) <= 13.
- **S_2(8) <= 12** (2 processors; round 1 had 13). 11 stages on 2 processors: 0 of about 7000 starts over the 34
  profiles (round 1), so S_2(8) = 12 is likely but not shown.
- All the new tableaux are well separated (no two same-level nodes within 0.1), so they are not coalescing border
  points.
- Checks (both checkers, own testers): all seven files confirmed. Checker A's exhaustive scheduling shows that each
  11-stage tableau needs 3 processors also when stages may run later than their level, so the width-3 level cannot be
  removed by rescheduling (for these three tableaux; it is not shown that every 11-stage depth-8 method needs 3).
- (Correction after the checks.) Some stored entries are zero up to rounding but are kept as nonzero entries, e.g.
  a_{11,2} = 1.1e-94 in `s11_p8_d8_w1112131_k42.txt`, a_{12,2} = 5.0e-92 in `s12_p8_d8_w1122221_k27.txt`, and several
  b_i of size 1e-92 to 1e-97. This is harmless for the depth: checker B recomputed the levels with thresholds 0,
  1e-60, 1e-40, 1e-20 and got the same levels in every file.


## 3. Structural facts about levels (toward lower bounds on P)

Throughout, (A, C, eta, b) is an explicit method or a generalized tableau (SP Definition), and the levels are those of
the dependency graph of A. V_{>=j} = columns vanishing on levels < j; "supported on levels <= m" for rows likewise.

**Lemma 3.1 (A moves one level) [P].** If a column x vanishes on levels < j, then Ax vanishes on levels <= j. If a row y
is supported on levels <= m, then yA is supported on levels <= m-1. Hence a column w eta whose word w has j letters A
vanishes on levels < j, and a row b u whose word u has a letters A is supported on levels <= p-1-a when the depth is p.
*Proof.* (Ax)_i = sum over k of a_ik x_k, and a_ik != 0 only if lev(k) < lev(i); if lev(i) <= j, every such k has
level < j, where x vanishes. Rows: the same with the transpose. QED
The lemma and its proof hold for any *grading* g of the stages (a map to {0, 1, ...} with a_ik != 0 => g(k) < g(i)),
with "level" replaced by g; the longest-chain levels are one such grading.

**Lemma 3.2 (stage order is at most the level) [P].** Let stage i of a method (eta = 1) have level l and c_i != 0. The
column r = A^{l+1} 1 - C^{l+1} 1/(l+1)! has polynomial J^{l+1}1 - t^{l+1}/(l+1)! = 0, so r is in F_{l+1}, and
r_i = -c_i^{l+1}/(l+1)! != 0 by Lemma 3.1. So F_{l+1} does not vanish at stage i. In classical terms: if C(l+1) held at
stage i and at every stage it depends on, then (A^{l+1}1)_i = c_i^{l+1}/(l+1)! != 0, which Lemma 3.1 forbids. QED
(Correction after the checks.) For a generalized tableau the column is A^{l+1}eta - C^{l+1}eta/(l+1)!, with entry
-c_i^{l+1} eta_i/(l+1)! at stage i, so the lemma needs **eta_i != 0** there. Checker B's example: A with rows (0),
(1), (1, -1), C = diag(0, 1, 1), eta = (1, 1, 0): A eta = C eta, stage 3 has level 2 and c_3 = 1, but
r = (0, -1/6, 0) vanishes at stage 3 (`../checks/parallel2_b/CHECK.md`, Section 3).

**Lemma 3.3 (minimal realizations keep a grading) [P].** Let n_j be the number of stages of level j. The
column-minimal realization of SP Lemma (lem:min) can be chosen with a **grading** g' (a'_ik != 0 => g'(k) < g'(i)) with
at most n_j stages in step j, with the same column spaces (so the same d_k) and the same values b w eta. The same holds
for the row-minimal realization. (Correction after the checks: the statement is about this grading, i.e. a schedule
of the realization in the same number of steps on at most n_j processors in step j. It is **false for the
longest-chain levels** of the realization, which can have more than n_j stages on a level. Checker B's example: A with
rows (0), (1/2), (0, 1), (1/2, 1/2), levels 0, 1, 2, 2; the adapted eigenbasis e1, e2, e3 + e4/2, e3 has grading
0, 1, 2, 2 but gives a realization whose longest-chain levels are 0, 1, 2, 1, with 2 > n_1 = 1 stages on level 1.
Lemma 3.1 holds for any grading, which is all Lemma 3.4 uses.)
*Proof.* Let U = span{w eta}. The subspaces U_j = U cap V_{>=j} decrease in j, are invariant under C (C is diagonal,
so it preserves supports), and A U_j is contained in U_{j+1} (Lemma 3.1). Each U_j is the direct sum of its C-eigenspace
components. Choose a basis of U of C-eigenvectors adapted to the filtration: for j = p-1, p-2, ..., 0 complete a basis
of U_{j+1} to one of U_j by eigenvectors (possible because U_{j+1} is a C-invariant subspace of the C-invariant U_j,
and both split into eigenspace components); give the new vectors grade j. Then A applied to a basis vector of grade j
lies in the span of basis vectors of grade >= j+1, so in this basis A is strictly lower triangular when the basis is
sorted by grade, with zero blocks within a grade, and C is diagonal. The number of basis vectors of grade j is
dim U_j - dim U_{j+1} <= dim V_{>=j} - dim V_{>=j+1} = n_j (U_j/U_{j+1} injects into V_{>=j}/V_{>=j+1}). The rest is
the proof of lem:min (eta in U, b restricted). Rows: the same with the filtration by "supported on levels <= m" and
right multiplication. QED
So for lower bounds one may assume that a method of depth p on P processors is a column-minimal generalized tableau
with a grading in p steps and at most P stages per step, and number its stages by grade.

**Lemma 3.4 (the opening needs depth) [P].** Let p >= 8 and let a column-minimal generalized tableau with a grading g
(as in Lemma 3.3), stages numbered by grade, have d_j = j-1 for 1 <= j <= 4 (the hypothesis of SP lem:opening). Then
stage 4 has grade >= 2 and stage 5 has grade >= 3. Hence n'_1 + n'_2 <= 3 and n'_1 <= 2: at most three stages of grades
1 and 2. (Correction after the checks: this is about the column-minimal realization of Lemma 3.3 and its grading; for a
method's own levels it follows only when the method is column-minimal, in which case n'_j = n_j. In the proof below,
"level" means the grade g, for which Lemma 3.1 holds.)
*Proof.* SP lem:opening gives xi != 0, a row u_3 on stages 2..4 with u_3 P(C)eta = int_0^xi P for P(0) = 0,
deg P <= 3, and u_3 orthogonal to F_3; and u_4 on stages 2..5 with u_4 P(C)eta = P(xi) for deg P <= 4, P(0) = 0, and
u_4 orthogonal to F_4. Since A^2 eta - C^2 eta/2 is in F_2 and A^3 eta - C^3 eta/6 is in F_3,
u_3 A^2 eta = xi^3/6 != 0 and u_4 A^3 eta = xi^3/6 != 0. By Lemma 3.1, A^2 eta vanishes on levels 0, 1 and A^3 eta on
levels 0..2. So some stage among 2..4 has level >= 2 and some stage among 2..5 has level >= 3; as the stages are sorted
by level, these are stages 4 and 5. QED
*Caveat.* SP states lem:opening for a tableau with the fewest stages. Reading its proof (and that of lem:prefix), it
uses minimality only through the spanning property of lem:min (word columns span K^n, so eta_1 != 0, c_1 = 0) and
the count n >= 10, which hold for the column-minimal realization of Lemma 3.3 of any tableau of order p >= 8. I
checked this by reading, not by an independent proof; "minimal" in Lemma 3.4 means column-minimal in this sense.
Checker A confirmed this reading line by line (`../checks/parallel2_a/CHECK.md`, Section 1): no step of lem:opening or
lem:prefix uses row spanning or global minimality, and n >= dim E_4 = 5 + d_4 = 8 >= 5 already gives the stages needed.
This makes the classical-type opening (c_4 = c_5 = xi, a quadrature of order 4 on [0, xi] from stages 2..5) a
sequential one: a chain of at least three levels inside the first five stages. **It does not give a processor bound by
itself**, because d_4 = 3 is forced only when the stage count is at the count bound (SP thm:count and its equality
cases), and with P = 2 at p = 9 up to 17 stages are available against S(9) = 13.

**Lemma 3.5 (chain quadrature) [P].** For a word w = C^{k_m} A C^{k_(m-1)} A ... A C^{k_1} (m-1 letters A),
b w 1 = sum over chains i_1 < ... < i_m of b_{i_m} a_{i_m i_(m-1)} ... a_{i_2 i_1} c_{i_1}^{k_1} ... c_{i_m}^{k_m},
and the caterpillar condition says that this equals the integral of t_1^{k_1} ... t_m^{k_m} over the simplex
0 < t_1 < ... < t_m < 1 (the Picard polynomial: Q_{Cw} = t Q_w, Q_{Aw} = J Q_w, then integrate). So linear order p means:
for every m <= p the "chain measure" of length m (weights b a ... a on the node vectors of the chains) integrates all
polynomials of degree <= p-m in m variables exactly over the simplex. In a method of depth p the r-th node of a chain
of length m comes from a level in [r-1, p-m+r-1] (Lemma 3.1): a window of p-m+1 levels, so at most P(p-m+1)
distinct values. For m = p the chain is the tall chain through all levels. [This is a restatement, not a bound.]

**What does not work [P for the arithmetic, H for the conclusion].**
- *Counts.* With P = 2 there are up to 2p-1 stages; S_lin(p) <= 2p-1 for p <= 17 (`stage_bounds.md`, the bound of
  `figures/lower_bounds.txt`), so no stage count (sequential or prefix) can exclude P = 2 below order 18. The prefix
  lemma and windows of levels give generalized tableaux with q levels and order q, whose count bounds are no larger per
  level than the global one (`PREFIX_LEMMA.md`, last section, for prefixes; the same arithmetic for windows).
- *Pivot inequalities by level.* For a cut k + i <= p-1 with unique polynomials (2i <= p, 2k <= p-1) and any L, let
  U_L(i) be the polynomials of the columns of E_i vanishing on levels <= L and V_L(k) the row polynomials of the rows of
  Ehat_k supported on levels <= L. These are orthogonal for <.,.>, so dim U_L(i) + dim V_L(k) <= max(i,k) + 1 (the pairing of P_i with
  P_k is injective on the smaller space), and
  Lemma 3.1 gives dim U_L(i) >= i-L, dim V_L(k) >= k+L+2-p. The two lower bounds sum to i+k+2-p <= 1: no contradiction.
  More information on where the pivots lie would be needed.
- *Prefix problems* (Section 5): numerically feasible on 2 processors in every case tested, so the prefix lemma
  alone does not explain the failure of 2 processors at order 9.

### 3.6 Why pairings across a few levels cannot give a processor bound by themselves [P; interpretation H]

A natural attempt at a bound linear in p: rows b u with a letters A are supported on levels <= p-1-a, columns w 1 with
j letters A vanish on levels < j (Lemma 3.1), so the matrix of products (b u)(w 1) over such u, w has rank at most the
number of stages on the e+1 levels j..p-1-a, e = p-1-a-j, i.e. at most P(e+1). If the order conditions forced this
rank to grow with p for fixed e, P would grow linearly in p. They do not. By Lemma 3.5 the known entries
(|u| + |w| <= p-1, so u and w together carry at most e letters C) are moments E[f(t_high) g(t_low)] of the uniform
order statistics 0 < t_1 < ... < t_m < 1 (m = a+j+1, up to the factor 1/m!), where the letters C of w multiply
coordinates t_1..t_{j+1} and those of u multiply t_{j+1}..t_m. Order statistics are a Markov chain, so given t_{j+1} the
lower and upper coordinates are independent, and E[f g] = E[ E[f | t_{j+1}] E[g | t_{j+1}] ] factors through a
polynomial in the single variable t_{j+1}: E[f | t_{j+1}] and E[g | t_{j+1}] have degrees at most deg f and deg g,
whose sum is at most e. So the known entries are entries of a moment (Hankel-type) matrix of one variable up to degree
e. Example e = 2: the rows A^alpha C A^(a-alpha), the columns A^beta C A^(j-beta) give
E[t_r t_s] = r(s+1)/((m+1)(m+2)) for r <= s (the C's multiply t_r, t_s), a matrix of rank 1.

(Correction after the checks.) The first version concluded from "the largest fully known nonsingular square submatrix
has size at most floor(e/2) + 1" that this is the best rank bound obtainable; that step was incomplete, since a
partially known matrix can force a larger rank than any of its fully known submatrices (e.g. [[x, 1], [1, 0]] has rank
2 for every x). The repair (checker A): in polynomial terms a known entry is the SP pairing of a row polynomial divisible
by (1-t)^a with a column polynomial divisible by t^j, i.e. int_0^1 t^j (1-t)^a Ptilde_u Qtilde_w dt with
deg Ptilde_u + deg Qtilde_w <= e (this also covers rows with >= a and columns with >= j letters A). Replace the
integral by the Gauss quadrature rule for the weight t^j (1-t)^a with h + 1 nodes, h = floor(e/2), which is exact to
degree 2h + 1 >= e. The resulting matrix, sum over nodes x_i of omega_i Ptilde_u(x_i) Qtilde_w(x_i), agrees with every
known entry and has rank <= h + 1. **So some completion of the known entries has rank <= floor(e/2) + 1, and no argument
that uses only the exact values on a window of e+1 levels can certify a rank larger than floor(e/2) + 1** [P] (attained
by the Hankel block). Checker B tested the Gauss completion numerically: for p = 4..10 and all (a, j), 210 cases, it
agrees with all known exact entries to a relative 1.9e-60 (`../checks/parallel2_b/completion.out`) [N].
[H] Interpretation: any processor bound must then use the residual spaces F_k, Fhat_k (the part of the method that does
*not* reproduce the Markov structure), or other structural constraints on the unknown entries, as in the sequential
lower bounds; the result above excludes only arguments that use the exact values alone.

### 3.7 Tests of Lemmas 3.3 and 3.4 on the stored methods [N, 80 digits]

`round2/lemma_tests.py` on all 25 depth-p tableaux in `methods/` with p <= 8 (log `~/rk_parallel2/logs/run_lemtest.out`):
the level filtration of the column space U gives n'_j = n_j for every level of every tableau (all of them are
column-minimal, dim U = s), consistent with Lemma 3.3. The dimensions d_k = dim F_k (2k <= p): order 5: d_1, d_2 = 0, 1;
order 6: 0, 1, 2; order 7: 0, 1, 2 (d_3 = 3 for profiles (1,2,1,2,2,1), (1,2,2,1,2,1), 4 for (2,2,2,2,2,2)); **order 8:
d_4 = 4 in all nine depth-8 tableaux with 11 or 12 stages** (classical and linear), d_4 = 5 and 6 for the 13- and
15-stage ones. So no depth-8 tableau found has the minimal opening d_4 = 3 of SP lem:opening, and Lemma 3.4 is never in force
for them (consistent with it, not a test of its conclusion). Whether d_4 = 3 is impossible at depth 8 was not proved.

## 4. P(9): 3 processors suffice [N]; 2 processors fail in all tests, already for linear order 9

### 4.1 Three processors: 25- and 24-stage methods of order 9 and depth 9 [N]

Round 1 ran 200 starts on the all-3 profile (25 stages, widths 3^8; `~/rk_parallel/p9w3`, coefficient bound 30) and had
37 float64 successes, not polished. Newton screen (`logs/run_nt_cands.out`): most of them stall (border points or local
minima: several have two same-level stages with equal rows and opposite weights up to 26); k120 drops from 1.8e-11 to
1.0e-13 in one step. Polished at 256 bits: max residual 3.9e-12, 7.3e-16, 1.6e-25, 5.7e-50, 3.0e-75 (quadratic
convergence); numerical rank of the Jacobian 179 of 301 free unknowns (a family of solutions). `check_method.py`:
**PASS** (defects through order 9 below 5.8e-58 in both testers; order 10 violated: 5.4e-5 and 1.1; depth 9).

`methods/s25_p9_d9_w33333333_k120.txt`: 25 stages, classical order 9, depth 9, level sizes 1,3,3,3,3,3,3,3,3, max
|a_ij| 4.57, max |b_i| 1.37, three stages with c = 1 on the last level. Two level-1 stages are close: c_2 = 0.6409,
c_3 = 0.6418 (gap 9.2e-4, row distance 9.2e-4), with weights b_2 = 1.33, b_3 = -1.30; all other same-level pairs of
stages have row distance at least 0.17 (the last level has three equal nodes c = 1 with different rows). So it is a
genuine method with one close pair (not a confluent artifact; see the checkers' findings below); Newton converged at
the polished point, so the gap does not close. A
better-separated member of the family was not looked for.

A second tableau, `methods/s25_p9_d9_w33333333_k135.txt` (polished 1.3e-12, 6.0e-15, 2.7e-19, 5.3e-40, 1.7e-75;
check_method PASS, defects through order 9 below 5.2e-58), has stages 2 and 3 with *identical* rows (node 0.3653) and
b_2 = -b_3 = 24.05, and b_4 = 0 and (correction after the checks) also b_5 = 0, both to about 1e-75. Merging stages 2
and 3 (b_2 := b_2 + b_3 = 0, a_i2 := a_i2 + a_i3) gives an equivalent method:
**`methods/s24_p9_d9_merged_k135.txt`** (copied from checker A's `../checks/parallel2_a/s24_p9_merged_k135.txt`):
24 stages, classical order 9 (all 486 conditions to 8.1e-60, order 10 fails), depth 9, level sizes 1,2,3,3,3,3,3,3,3,
3 processors (also least possible in 9 steps by exhaustive scheduling, checker A), smallest same-level row distance
0.25, max |a_ij| 1.54, max |b_i| 0.62. The merged stage 2 has b = 0 but a nonzero column, so it cannot be dropped;
checker B finds the 24-stage method irreducible (tolerances 1e-50 and 1e-30). **This 24-stage tableau is the cleaner
witness for P(9) <= 3 [N].** Note that the polish can converge to *reducible* points like k135 (two equal stages with
opposite weights); this is harmless when the reduced method keeps depth and order, as here.

(Correction after the checks.) On k120: checker A found that the close pair is not a near-confluent artifact. Writing
b_2 K_2 + b_3 K_3 as a mean plus a divided difference gives coefficients 0.028 and -1.2e-3, |b| (c_3 - c_2) is about
1e-3, and no weight or coefficient has size 1/gap (max |a_ij| 4.57); the gap did not move during the polish. Checker B
found k120 irreducible (no stages merge or drop at tolerances 1e-50, 1e-30), so 25 is its smallest equivalent stage
count; merging stages 2 and 3 (not an equivalence) gives a method of order 1 only.

**Digits (correction after the checks).** The order-9 files store 61 significant digits, so the stored tableaux meet
the order conditions only to about 1e-59 (3.8e-59 for k120, 8.1e-60 for k135 and the merged k135); the 1e-75 in the
headers is the residual of the polished points before rounding. The other files store 77 digits and meet the
conditions to about 1e-75.

Candidates k12 and k10 stall in BigFloat at 1.1e-13 and 1.3e-13 (not regular solutions); the polish of k162 was
stopped (not needed).

**So P(9) <= 3 [N]** (round 1: at most 5, by Euler extrapolation).

### 4.2 Two processors at depth 9: no solution found, classical or linear [N]

All counts are random starts of `psearch.jl` (LM with geodesic acceleration, "nodes" starts unless stated); a
"success" is a float64 point with max weighted residual < 1e-10; each success was then given the Newton screen and,
where it passed, a BigFloat polish.

| problem | depth | processors | stages | starts | float64 successes | pass Newton screen | polished |
|---|---|---|---|---|---|---|---|
| classical order 9 (round 1, `~/rk_parallel/p9`) | 9 | 2 | 17 | 547 (55 gauss, 492 nodes, 400 of them with coefficient bound 20) | 2 | 0 (k1016, k2303 stall at 1.2e-10, 2.2e-10) | 0 (round 1: k1016 fails) |
| linear order 9 | 9 | 2 | 17 | 150 nodes + 84 gauss | 3 | 0 (k62, k97, k131 stall) | k62 fails at 2.9e-12 |
| linear order 10 | 10 | 2 | 19 | 18 | 0 | - | - |
| control: linear order 9 | **10** | 2 | 19 | 60 | 11 | 3 (k23, k38, k53) plus k51 nearly (checker A) | **2 regular: k38, k53** (checker A; the other 9 stall) |
| control: linear order 9 (underdetermined: 301 unknowns, 256 conditions; not comparable) | 9 | **3** | 25 | 40 | 10 | 9 of 10 (to about 1e-14) | all 10 converge (checker A) |
| control: linear order 8 | 8 | 2 | 15 | 60 | 26 | all | - |
| linear order 9, one level of width 3 | 9 | 2 and one 3 | 18 | see 4.3 | | | |

(Correction after the checks.) The first version said that depth 10 on 2 processors and depth 9 on 3 processors "give
many regular solutions". That was too strong: I had not screened or polished the depth-10 points, and the 3-processor
control is an underdetermined system (301 unknowns for 256 conditions), so its success rate says nothing about the
overdetermined depth-9 two-processor system (145 unknowns, 256 conditions). Checker A screened and polished the
depth-10 points: only **k38 and k53** converge quadratically (1.1e-75 and 2.4e-75; caterpillar conditions through
order 9 to 2e-59, linear order 10 violated, depth 10, 2 processors, smallest same-level row distances 0.72 and 0.19);
the other 9 stall. Both are stored: `methods/s19_p9lin_d10_w222222222_k38.txt`, `_k53.txt` (copied from
`../checks/parallel2_a/ctrl/`; P_lin(9) <= 2 at depth 10 [N]). So the comparison is: **no two-processor solution at
depth 9 in 234 linear starts, against 2 regular solutions in 60 starts at depth 10.** If the two success rates were
equal, 0 in 234 would have probability about 0.01 (checker A, a Beta posterior from 2/60) [N/H]; the depth-9 problem
also has fewer unknowns (145 against 181), so equal rates are not the right null hypothesis either. The stalled
depth-9 points are not all coalescing (the linear near misses checked with `gaps.py` have same-level row distances
above 0.1 and coefficients below 53); they are points where the linearized system is inconsistent (Gauss-Newton does not
reduce the 2-norm at all, which points to an inconsistent linearization rather than slow convergence to a singular
solution). [N, not a proof]

**Conclusion [N/H]: P(9) = 3 is likely**, but the counts do not settle it. If it holds, the obstruction to 2
processors is already in the caterpillar conditions (linear order 9), so it is in principle within reach of the
dimension framework of SP. By contrast, at order
8 the linear problem fits 2 processors with S_lin(8) = 11 stages (`methods/s11_p8lin_d8_w2112121_k42.txt`,
`methods/s11_p8lin_d8_w2122111_k51.txt`: polished to 1e-94, linear order exactly 8 by `linear_series.py`, classical order
only 4), while the 11-stage classical tableaux found all need a level of width 3 (Section 2): **the gap S_2(8) > 11 (if it is
real) comes from the non-caterpillar conditions, and the failure of 2 processors at order 9 from the caterpillar
conditions.**

### 4.3 Two processors plus one level of width 3 (18 stages) [N]

Which level needs a third stage? Searches on the eight profiles "2 everywhere, 3 on one level" (`~/rk_parallel2/lin9one3`,
`p9one3`):

| level of width 3 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| linear order 9: float64 successes / 50 starts | 2 | 1 | 1 | 5 | 4 | 1 | 5 | 4 |
| of these, pass the Newton screen (to <= 3e-13) | 1 | 0 | 0 | 2 | 3 | 0 | 0 | 0 |
| classical order 9: float64 successes / 30 starts | 0 | 0 | 1 | 0 | 1 | 0 | 1 | 0 |
| of these, pass the Newton screen | - | - | 0 | - | 1 (k5) | - | 0 | - |

BigFloat polish of the screened ones: linear level 5 (k15) stalls at 9.5e-15 after 30 iterations, linear level 1
(k23) at 5.1e-14, classical level 5 (k5) at 1.35e-14 (from 1.3e-12: 6.5e-13, 2.3e-13, ..., then a slow linear
decrease). None converges quadratically, so **no 18-stage depth-9 method was confirmed, classical or linear**. The
Newton screen therefore has false positives (here the float64 step reached 2e-13 to 4e-13, and 3.8e-14 for k40
below); only the BigFloat polish decides. Linear level 4, k40 (2.7e-12 to 3.8e-14 in one float64 step, the best screen result): BigFloat 8.4e-13, 1.6e-14, then
the same slow decrease, 1.1e-14 after 20 iterations: not confirmed either. k20 (level 4): BigFloat 6.3e-13, 2.5e-13, 3.2e-14, then
stalled at 3.1e-14 after 20 iterations: not confirmed.
[H] The slow linear decrease in BigFloat is what Gauss-Newton does near a singular solution or a point at infinity; I
did not distinguish the two.

## 5. Prefix problems on 2 processors are feasible [N]

`PREFIX_LEMMA.md`: levels 0..q-1 of a depth-p method, with beta = b A^(p-q), form a weighted tableau of order q
(weight omega_a, a = p-q). If 2 processors failed already for a prefix, the prefix would explain P(9) >= 3 by a much
smaller problem. Linear prefix problems on 2 processors (widths 2^(q-1)), 40 nodes starts each (`psearch_w.jl`,
`~/rk_parallel2/pre/`):

| q \ a | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| 5 | 40 | 40 | 40 | 40 | 36 | 25 | 10 |
| 6 | 39 | 40 | 37 | 33 | 20 | 9 | |
| 7 | 29 | 26 | 25 | 11 | 5 | | |
| 8 | 14 | 14 | 6 | 0 | | | |

(float64 successes out of 40; the success rate falls with a because omega_a concentrates near t = 0 and the problem
becomes badly scaled.) Newton screen for q = 8: a = 1, all 14 successes pass (2-norm to 1e-13 in one step); a = 2,
several pass (k21 to 4.5e-13), others decrease more slowly; a = 0 controls pass. So the prefix of levels 0..7 of a
hypothetical depth-9 (a = 1) or depth-10 (a = 2) two-processor method of linear order 9 or 10 exists numerically: **the
prefix conditions are not what fails; the obstruction involves the words that do not start with A^(p-q)**, i.e. the
last levels together with the rest. [N]

## 6. Data, a conjecture, and what a proof would need

| p | S(p) | S_dep(p) | least P at depth p | source |
|---|---|---|---|---|
| 1-4 | p | p | 1 | classical |
| 5 | 6 | 6 | 2 | round 1 |
| 6 | 7 | 7 | 2 | round 1 |
| 7 | 9 | 9 | 2 | round 1 [N] |
| 8 | 11 | **11** (the 11-stage tableaux found need a level of 3; with 2 processors 12 [N, 11 not found]) | 2 | Section 2 [N] |
| 9 | 13 | between 13 and 24 | **3** (upper bound [N]; 2 fails in every search, also for linear order; not proved) | Section 4 [N] |

[H] **Conjecture: P(p) = ceil(p/4)**, i.e. each processor supports four orders. It fits every value known
(p <= 9, the last three numerically; correction after the checks: the upper bound P(7) <= 2 is also numerical only), and the best upper bound, floor(p/4) + 1 for even p (midpoint extrapolation), has
the same slope. The counting lower bound (S(p)-1)/(p-1) grows only like p^(1/2) (from S(p) >= 0.236 p^(3/2)), so the
conjecture says that the depth constraint, not the number of stages, drives the processor count. It rests on five
nontrivial values (p = 5..9; they show the jumps at 5 and 9 only, and the lower bound at p = 9 is not proved), so it is weak evidence. Evidence for the
slope beyond p = 9 would need linear order 12 on 3 processors (34 stages, 2048 caterpillar conditions) to succeed and
linear order 13 on 3 processors (37 stages, 4096 conditions) to fail; not run (an hour or more per start for the
second).

What a proof would need (Sections 3, 5): the exact values alone cannot give it (3.6, Markov structure), the prefix and
window problems are feasible (Section 5), and stage counts allow P = 2 up to p = 17. The obstruction at p = 9 lives in
the caterpillar conditions (Section 4.2) and couples the whole method through c = A1 (in a window the nodes are free
parameters, in the method they are row sums of A). The natural object is the residual space F_k together with its
level filtration F_k cap V_{>=j}: Lemma 3.2 says every stage of level l < k with c != 0 carries a nonzero entry of F_k,
so wide early levels force large d_k restricted to early levels, and Lemma 3.4 shows how the classical opening turns
into a chain of three levels. I did not find the inequality that closes the argument.

**Structured constructions for P(9) = 2 (the supervisor's item (1)) were not attempted**: since linear order 9 already
fails on 2 processors in every test, any construction from the prefix lemma, extrapolation or a two-part design would
have to satisfy the linear conditions too; I used the compute instead to settle S_dep(8), P(9) <= 3 and the linear
tests.

## 7. Methods stored in this round (`methods/`, 77 or 61 digits, all polished and tested)

| file | stages | order | depth | level sizes | processors | test |
|---|---|---|---|---|---|---|
| `s25_p9_d9_w33333333_k120.txt` | 25 | classical 9 | 9 | 1,3,3,3,3,3,3,3,3 | 3 | check_method PASS |
| `s25_p9_d9_w33333333_k135.txt` | 25 (24 after merging two equal stages) | classical 9 | 9 | 1,3,...,3 | 3 | check_method PASS |
| `s24_p9_d9_merged_k135.txt` (checker A, merged) | 24 | classical 9 | 9 | 1,2,3,...,3 | 3 | both checkers; irreducible (checker B) |
| `s11_p8_d8_w1112131_k104.txt`, `_k42.txt` | 11 | classical 8 | 8 | 1,1,1,1,2,1,3,1 | 3 | check_method PASS |
| `s11_p8_d8_w2111131_k8.txt` | 11 | classical 8 | 8 | 1,2,1,1,1,1,3,1 | 3 | check_method PASS |
| `s12_p8_d8_w1122221_k27.txt`, `w2112221_k47`, `w2122121_k85`, `w2122211_k7` | 12 | classical 8 | 8 | see Section 2 | 2 | check_method PASS |
| `s11_p8lin_d8_w2112121_k42.txt`, `s11_p8lin_d8_w2122111_k51.txt` | 11 | linear 8 (classical 4) | 8 | 1,2,1,1,2,1,2,1 / 1,2,1,2,2,1,1,1 | 2 | linear_series.py, forest_random.py |
| `s19_p9lin_d10_w222222222_k38.txt`, `_k53.txt` (checker A, control) | 19 | linear 9 (classical not tested) | **10** | 1,2,...,2 | 2 | checker A own tester |

Evidence of existence for each is quadratic convergence of BigFloat Gauss-Newton to a residual of 1e-75 (256 bits)
or 1e-94 (320 bits) from the float64 point [N]; no interval certificate. The order-9 files and the two linear depth-10 files store 61
digits, so they meet the conditions to about 1e-59 (Section 4.1); the order-8 files store 77 digits. All 11 files of this
round were confirmed by both checkers with their own testers. The 25-stage tableaux are not in
`search/solutions/` (the supervisor decides where order-9 methods go; CLAUDE.md "Storing new methods").

## 8. Jobs, logs and files

Workstation directory `~/rk_parallel2/` (cores 46, 47, 50, 51, 52, 58, 59, 62; launcher `run.sh`, PIDs in `pids.txt`;
every job single-threaded, pinned, MemoryMax=16G, no swap). Logs: `logs/run_NAME.out`; search logs and float64 points
in `lin9/`, `lin9w3/`, `lin9d10/`, `lin9one3/`, `lin10/`, `cal8/`, `pre/`, `p9one3/`, `lin10w3/`, `lin11w3/`; polished
files in `pol/`. Copies of all job scripts and a snapshot of `pids.txt`: `round2/ws_scripts/`. Searches launched directly
(not through a script): linear order 9 on 2 processors, 150 nodes + 84 gauss starts (`lin9n`, `lin9g`, the latter
stopped early); linear order 10 on 2 processors, 18 of 100 starts (`lin10n`, stopped to free the core); linear order 9 at
depth 10 on 2 processors, 60 starts (`lin9d10`); prefix tests `pre_lin.sh`.

**Still running at hand-back** (stop only by these PIDs):

| name | PID | core | what | expected |
|---|---|---|---|---|
| lin10w3 | 745665 | 52 | conjecture test: linear order 10, depth 10, 3 processors (28 stages), 30 starts + Newton screen | about 5 min per start, 2.5 h |
| lin11w3 | 745668 | 62 | the same for linear order 11, 31 stages, 20 starts | several hours |

Files in this folder: `NOTES2.md`; `round2/` (`newton64.jl`, `psearch_w.jl`, `make_tables_w.py`, `lemma_tests.py`,
`gaps.py`, `show.py`, `summarize_logs.py`, `run.sh`, `ws_scripts/`); 14 new files in `methods/` (Section 7; three of them copied from checker A).
