# Independent check B of `realization/parallel/NOTES2.md` (2026-12-11)

Checker B, own code, written from the statements before reading the author's scripts (I did not read `round2/` or
`check_method.py`). Runs on the workstation, `~/rk_chk_par_b/` (core 13, single-threaded, `ulimit -v` 8 GB); outputs
copied here. Labels: [P] proved, [X] exact, [M] modulo a prime, [N] numerical, [H] hypothesis.

**Verdict: holds with corrections.** All method claims reproduce. Lemmas 3.1, 3.2, 3.3 and 3.6 hold, with three
clarifications (3.2 needs eta_i != 0 for generalized tableaux; "level structure" in 3.3 must mean a grading, not the
longest-chain levels of the new tableau; 3.6 can be strengthened from "fully known submatrices" to "all completions").
The conjecture P(p) = ceil(p/4) is consistent with all data I know of. Small factual corrections are listed in
Section 5.

## Files

- `chk_methods.py`: tree enumeration (counts 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, cumulative 486 through order 9 and
  1205 through order 10; caterpillars 2^(n-2)), elementary weights Phi(t) = prod over children of A Phi(child), with
  c = A 1 implied (the files give only A and b), defect |gamma(t) b.Phi(t) - 1| at 150 digits (mpmath); levels
  (lev(1) = 0, lev(i) = 1 + max lev(j) over j < i with |a_ij| > thr, 0 if there is no such j) for thr = 0, 1e-60,
  1e-40, 1e-20; same-level node gaps and row distances (max norm); and a reduction to an irreducible equivalent method
  (remove stages that influence neither b nor a used stage; merge stages in the coarsest partition whose blocks have
  equal block row sums; repeat), with tolerance 1e-50 and 1e-30. Tested on RK4 and on RK4 with a duplicated stage
  (reduced back to RK4, order 4). Output `methods.out`.
- `chk_merge120.py`: merging the two close stages of k120 (not an equivalence). Output `merge120.out`.
- `chk_lemmas.py`: exact (sympy, over Q) tests of Lemmas 3.1, 3.2, 3.3, 3.6. Output `lemmas_final.out`.
- `chk_lemma36_completion.py`: Lemma 3.6, rank of completions. Output `completion.out`.

## 1. Methods [N, 150-digit evaluation of the stored coefficients]

Max relative defect over all trees of each order (classical; caterpillars for the `p8lin` files):

| file | stages | order holds (max defect through p) | next order (max defect) | depth | level sizes (levels 0..p-1) | max processors |
|---|---|---|---|---|---|---|
| `s25_p9_d9_w33333333_k120` | 25 | classical 9 (3.8e-59) | 10 fails (1.42) | 9 | 1,3,3,3,3,3,3,3,3 | 3 |
| `s25_p9_d9_w33333333_k135` | 25 | classical 9 (8.1e-60) | 10 fails (1.0) | 9 | 1,3,3,3,3,3,3,3,3 | 3 |
| `s11_p8_d8_w1112131_k104` | 11 | classical 8 (4.8e-76) | 9 fails (1.54) | 8 | 1,1,1,1,2,1,3,1 | 3 |
| `s11_p8_d8_w1112131_k42` | 11 | classical 8 (1.5e-75) | 9 fails (1.36) | 8 | 1,1,1,1,2,1,3,1 | 3 |
| `s11_p8_d8_w2111131_k8` | 11 | classical 8 (3.6e-75) | 9 fails (1.24) | 8 | 1,2,1,1,1,1,3,1 | 3 |
| `s12_p8_d8_w1122221_k27` | 12 | classical 8 (2.8e-75) | 9 fails (1.57) | 8 | 1,1,1,2,2,2,2,1 | 2 |
| `s12_p8_d8_w2112221_k47` | 12 | classical 8 (3.9e-76) | 9 fails (3.41) | 8 | 1,2,1,1,2,2,2,1 | 2 |
| `s12_p8_d8_w2122121_k85` | 12 | classical 8 (5.1e-76) | 9 fails (1.06) | 8 | 1,2,1,2,2,1,2,1 | 2 |
| `s12_p8_d8_w2122211_k7` | 12 | classical 8 (2.1e-76) | 9 fails (1.0) | 8 | 1,2,1,2,2,2,1,1 | 2 |
| `s11_p8lin_d8_w2112121_k42` | 11 | linear 8 (8.0e-76) | linear 9 fails (1.0); classical order 4 only (order-5 defect 11) | 8 | 1,2,1,1,2,1,2,1 | 2 |
| `s11_p8lin_d8_w2122111_k51` | 11 | linear 8 (4.8e-75) | linear 9 fails (1.0); classical order 4 only (order-5 defect 6.05) | 8 | 1,2,1,2,2,1,1,1 | 2 |

- Depths and level sizes are the same for every threshold 0, 1e-60, 1e-40, 1e-20, and agree with the file names and
  headers. Some stored entries are numerically zero but kept nonzero (k42: a_{11,2} = 1.1e-94; k27: a_{12,2} = 5.0e-92;
  several b_i of size 1e-92 to 1e-97); none of them changes a level.
- The p = 9 files store 61 significant digits, the others 77, so the defects above (1e-59 and 1e-75) are at the
  rounding level of the stored digits. The headers' 3.0e-75 / 1.7e-75 for the order-9 files refer to the polished
  points before rounding to 61 digits, not to the stored tableaux.
- Nodes, max |a_ij| and min same-level node gaps of NOTES2 Section 2 all agree with mine to the digits printed
  (e.g. min gaps 0.366, 0.108, 0.176, 0.114, 0.206, 0.290, 0.208; max |a_ij| 6.19, 42.8, 276, 6.45, 4.86, 3.49, 8.20).

So, at the level of numerical evidence for the stored tableaux: **P(9) <= 3**, **S_dep(8) <= 11** (hence = 11 given
S(8) = 11), **S_2(8) <= 12**, and **11 stages suffice for linear order 8 at depth 8 on 2 processors** all hold [N].
No existence proof (no interval certificate); I evaluated the stored points only and did not re-polish.

## 2. Degeneracy

Max |b_i|, and min same-level node gap and row distance (max norm over the row) per level with two or more stages:

| file | max \|b_i\| | min node gap / row distance by level |
|---|---|---|
| k120 (p9) | 1.37 (stage 6) | L1 9.2e-4 / 9.2e-4 (stages 2,3); L2 0.071 / 0.40; L3 0.024 / 0.50; L4 0.10 / 0.74; L5 0.041 / 1.33; L6 0.020 / 1.63; L7 0.079 / 1.30; L8 8e-63 (three nodes c = 1) / 2.29 |
| k135 (p9) | 24.05 (stage 2) | L1 0 / 0 (stages 2,3); L2 0.14 / 0.34; L3 0.076 / 0.82; L4 0.0097 / 0.61; L5 0.057 / 0.52; L6 0.17 / 0.59; L7 0.0090 / 0.76; L8 1.5e-62 (c = 1) / 0.52 |
| s11 k104 | 0.254 | L4 0.366 / 0.52; L6 0.379 / 0.62 |
| s11 k42 | 0.546 | L4 0.429 / 0.49; L6 0.108 / 0.36 |
| s11 k8 | 0.781 | L1 0.380 / 0.38; L6 0.176 / 0.93 |
| s12 k27 | 2.29 | L3 0.115 / 5.79; L4 0.499 / 3.70; L5 0.114 / 4.45; L6 0.767 / 5.80 |
| s12 k47 | 0.270 | L1 0.206; L4 0.381 / 4.74; L5 0.322 / 3.45; L6 0.363 / 6.77 |
| s12 k85 | 0.874 | L1 0.290; L3 0.417 / 0.92; L4 0.739 / 1.60; L6 0.335 / 3.50 |
| s12 k7 | 0.381 | L1 0.208; L3 0.441 / 3.12; L4 0.332 / 2.46; L5 0.248 / 3.93 |
| p8lin k42 | 0.305 | L1 0.523; L4 0.279 / 6.37; L6 0.335 / 12.7 |
| p8lin k51 | 2.86 | L1 0.612; L3 0.084 / 0.80; L4 0.220 / 21.6 |

(Level-1 rows are (a_i1) only, so there the row distance equals the node gap.)

**k135.** Stages 2 and 3 have identical rows (node 0.365279) and b_2 + b_3 = 0 to the stored digits. The reduction
merges them and nothing else: **24 stages, depth 9, level sizes 1,2,3,3,3,3,3,3,3**, max |a_ij| 1.54, max |b_i| 0.62,
classical order 9 (same defects as the 25-stage file, order 10 fails). The merged stage has weight 0 but is used by
later stages, so it cannot be dropped. Also b_4 = -3.6e-75 *and* b_5 = 8.6e-76 are zero to the stored digits (NOTES2
mentions only b_4); both stages feed later stages, so they stay. The 24-stage method is irreducible at tolerances 1e-50
and 1e-30: no further merging or removal. Since an irreducible method (in the sense of DJ- and S-reducibility) has no
equivalent method with fewer stages (Hundsdorfer-Spijker 1981, Butcher's equivalence theory; quoted from memory, not
re-derived here), **24 is the smallest equivalent stage count and the depth stays 9; P stays 3**. So the claim of NOTES2
4.1 holds, with the addition that the merged stage has b = 0.

**k120.** Irreducible: at tolerances 1e-50 and 1e-30 no stages merge and none is unused, so 25 is the smallest
equivalent stage count (same caveat on the theorem). The close pair is a genuine pair, not a numerical duplicate:
a_21 = 0.640878, a_31 = 0.641795, b_2 = 1.331, b_3 = -1.303, b_2 + b_3 = 0.028, b_3 (c_3 - c_2) = -1.2e-3. Merging
stages 2 and 3 (column 2 + column 3, weight b_2 + b_3, node c_2, c_3 or their mean) gives a 24-stage depth-9 method
of order 1 only (order-2 defect 2.4e-3, order-9 defect 0.25). So merging is not an equivalence for k120; whether the
122-dimensional solution family (NOTES2: Jacobian rank 179 of 301) contains a member with the pair merged is not
answered by this check.

The three nodes c = 1 on the last level of both p = 9 tableaux have different rows (row distance >= 0.52), so they are
not duplicates.

## 3. Lemmas

**Lemma 3.1 (A moves one level) [P]: holds.** If a_ik != 0 then lev(k) <= lev(i) - 1 by the definition of the level.
For lev(i) <= j every such k has lev(k) < j, where x vanishes, so (Ax)_i = 0. For rows, (yA)_k != 0 needs some i with
y_i != 0 (lev(i) <= m) and a_ik != 0, hence lev(k) <= m - 1. C is diagonal and keeps supports, so a word with j
letters A gives a column vanishing on levels < j, and b (supported on levels <= p-1) times a word with a letters A is
supported on levels <= p-1-a. Exact test: 300 random tableaux with prescribed level sizes, all levels j, m: no
violation [X]. The lemma (and its proof) holds for any grading g with a_ik != 0 => g(k) < g(i), which matters for 3.3.

**Lemma 3.2 (stage order <= level) [P]: holds for tableaux (eta = 1); for generalized tableaux it needs
eta_i != 0.** With eta = 1: r = A^(l+1) 1 - C^(l+1) 1/(l+1)! lies in F_{l+1} (Picard reduction at the rightmost A;
checked exactly in 60 random tableaux: r in the span of the generators w mu_j 1 of F_{l+1}, no failure [X]), and
(A^(l+1) 1)_i = 0 for lev(i) = l by Lemma 3.1, so r_i = -c_i^(l+1)/(l+1)! != 0 (checked at 237 stages [X]).
The classical restatement is also right: C(k) for k <= l+1 at stage i and at all stages it depends on gives
(A^(l+1) 1)_i = c_i^(l+1)/(l+1)! by induction on k, contradicting Lemma 3.1 when c_i != 0.
For a generalized tableau (A eta = C eta, SP Definition) the vector is A^(l+1) eta - C^(l+1) eta/(l+1)! and its entry
i is -c_i^(l+1) eta_i/(l+1)!, which is 0 when eta_i = 0. Example [X]: A = [[0,0,0],[1,0,0],[1,-1,0]],
C = diag(0,1,1), eta = (1,1,0): A eta = C eta, stage 3 has level 2 and c_3 = 1, but r = (0, -1/6, 0). (In this
example F_3 still has a vector nonzero at stage 3, so only the proof, not necessarily the conclusion, fails.)
NOTES2 states 3.2 with 1, so as stated it is correct; it should not be quoted for generalized tableaux without eta_i != 0.

**Lemma 3.3 (minimal realizations keep the levels) [P]: holds if "level structure" means a grading g with
a'_ik != 0 => g(k) < g(i); it is false for the longest-chain levels of the new tableau.** The proof is correct:
U_j = U cap V_{>=j} is C-invariant, A U_j is in U_{j+1} (Lemma 3.1), an eigenvector basis adapted to the filtration
exists (each U_j splits into its C-eigenspace components), A is block strictly lower triangular in it, and
U_j/U_{j+1} injects into V_{>=j}/V_{>=j+1}, so n'_j <= n_j; b w eta and dim F_k are preserved because the basis
matrix is injective. Exact tests [X]: 40 random tableaux (32 with dim U < s, made by duplicating stages), random
adapted eigenbases: the column construction and the row construction both give A' respecting the grading, C' diagonal,
b w eta unchanged for |w| <= 5, n'_j <= n_j, in all 40.
But the *longest-chain* levels of A' (the definition of "level" in the Notation) can differ from the grading, and
then their sizes can exceed n_j. Example [X]: A with rows (0), (1/2), (0, 1), (1/2, 1/2) (levels 0,1,2,2, n = (1,1,2),
c_3 = c_4 = 1, U = K^4). The adapted eigenbasis e1, e2, e3 + e4/2, e3 (grading 0,1,2,2) gives
A' = [[0,0,0,0],[1/2,0,0,0],[1,1,0,0],[-1,0,0,0]], whose longest-chain levels are 0,1,2,1: sizes (1,2,1), so level 1
has 2 > n_1 = 1 stages (the random test hit this in 1 to 4 of 40 cases). This does not hurt the use made of the lemma
(the grading is a valid schedule on at most n_j processors per step, its depth is >= the longest-chain depth, and Lemma
3.1 holds for any grading), but the statement should say "a grading (schedule) with at most n_j stages in step j",
and Lemma 3.4's "stages numbered by level" should refer to that grading.

**Lemma 3.6 (exact values cannot force a processor bound) [P]: holds, and can be strengthened.** Proof check: by
Lemma 3.5 (Picard), b u w 1 = E[f g]/m! over uniform order statistics t_1 < ... < t_m, m = a + j + 1, where the C's
of w multiply t_1..t_{j+1} and those of u multiply t_{j+1}..t_m. Given t_{j+1} = x, the lower coordinates are order
statistics on [0, x] and the upper ones on [x, 1], independent; so E[f | x] = alpha_w x^(deg f) (a monomial, as each
lower monomial scales exactly) and E[g | x] = psi_u(x) has degree <= deg g. A fully known block has rows of C-degree
<= Du and columns of C-degree <= Dw with Du + Dw <= e; its columns of equal degree are proportional and its rows lie
in polynomials of degree <= Du, so its rank is <= min(Du, Dw) + 1 <= floor(e/2) + 1. Exact test [X]: for p = 4..11 and
all (a, j) (276 cases), every maximal fully known block has rank <= min(Du, Dw) + 1, and the bound floor(e/2) + 1 is
attained in all 276 cases. The e = 2 formula E[t_r t_s] = r(s+1)/((m+1)(m+2)) (rank 1) is right for all a, j <= 3 [X].
Stronger statement [P]: *some completion* of the known entries has rank floor(e/2) + 1, so no argument that uses only
these exact values (e.g. a minimal-rank completion, which in general can exceed the largest fully known nonsingular
block) can give more. Proof: the known entries are integral of x^j (1-x)^a times a polynomial of degree <= e (times
constants); replace the integral by the n-point Gauss rule for the weight x^j (1-x)^a, n = floor(e/2) + 1, exact to
degree 2n - 1 >= e. The resulting matrix is a sum of n rank-one terms and agrees with all known entries.
Numerical test of this completion [N, 60 digits]: p = 4..10, all (a, j), 210 cases: the Gauss completion agrees with all
known exact entries to a relative 1.9e-60 (`completion.out`). The rank-window statement "rank of
((b u)(w 1)) <= number of stages on levels j..p-1-a" also follows from Lemma 3.1, as stated.
The concluding sentence ("any processor bound must come from the residual spaces") is an interpretation [H]; what is
proved is only that the exact values restricted to one window of levels give no bound beyond floor(e/2) + 1.

## 4. Conjecture P(p) = ceil(p/4)

Consistent with every value I know of; three of the values it rests on are numerical only.

| p | ceil(p/4) | what is known | status |
|---|---|---|---|
| 1-4 | 1 | S(p) = p, chain tableaux (RK4 has depth 4 on 1 processor) | exact |
| 5 | 2 | P >= 2 since S(5) = 6 > 5; Butcher's 6-stage order-5 method on 2 processors (LITERATURE.md) | exact (quoted) |
| 6 | 2 | P >= 2 (S(6) = 7 > 6); P <= 2 by midpoint extrapolation, and the 7-stage depth-6 method of FINDINGS 168 | exact upper bound from the literature; 7-stage method [N] |
| 7 | 2 | P >= 2 (S(7) = 9 > 7); P <= 2 only from the numerical 9-stage methods of FINDINGS 169 (literature: <= 4) | upper bound [N] |
| 8 | 2 | P >= 2; P <= 2 from numerical methods (FINDINGS 169, and NOTES2 12-stage ones checked here); literature: <= 3 | upper bound [N] |
| 9 | 3 | P <= 3 [N] (checked here); P >= 3 only from failed searches (NOTES2 4.2) | both bounds [N]/[H] |
| even p | | P <= ceil((p+2)/4) (midpoint extrapolation, FINDINGS 168): equal to ceil(p/4) for p = 2 mod 4, one more for p = 0 mod 4 | consistent |
| 18-100 | >= 5 | proved lower bounds P >= 3 (p >= 18), P >= 4 (61 <= p <= 100) (FINDINGS 168) | consistent |

The counting lower bound (S(p) - 1)/(p - 1) with S(p) >= 0.236 p^(3/2) grows like p^(1/2), below p/4 for all p, so it
never contradicts the conjecture. The only nontrivial jump the data show is at p = 9 (and the trivial one at p = 5);
the slope "one processor per four orders" is supported by a single value (P(9) = 3), and that value's lower bound is
not proved. NOTES2 Section 6 says the conjecture "fits every value known (p <= 9, the last two numerically)": the upper
bound for p = 7 is also numerical only, so it is the last three. "Four nontrivial values (p = 5..9 ...)" is five
values. I agree with NOTES2 that this is weak evidence [H].

## 5. Corrections and remarks for NOTES2

1. Section 4.1 / Section 7: in k135, b_5 = 8.6e-76 is also zero to the stored digits (only b_4 is mentioned); and the
   merged stage (2+3) of k135 has weight b_2 + b_3 = 0, so the 24-stage method has max |b_i| 0.62, not 24.
2. Section 4.1 / file headers: the residuals 3.0e-75 and 1.7e-75 are those of the polished points; the stored
   61-digit tableaux satisfy the order-9 conditions to 4e-59 and 8e-60 (consistent with the "below 5.8e-58" of
   check_method).
3. Lemma 3.2: add "eta_i != 0" when applied to generalized tableaux.
4. Lemma 3.3: "level structure" should be "grading (schedule)"; with longest-chain levels of the realization the
   inequality n'_j <= n_j can fail (example in Section 3).
5. Lemma 3.6: can be stated for completions (Section 3), which makes the negative conclusion stronger.
6. Section 6: "the last two numerically" should be "the last three" (p = 7 has only a numerical upper bound).
7. Files carry numerically-zero entries stored as nonzero (a_{11,2} = 1e-94 in s11 k42, a_{12,2} = 5e-92 in s12 k27,
   b_i ~ 1e-96 in several); harmless for the depth (thresholds up to 1e-20 give the same levels), but worth zeroing.

## 6. Run log

Workstation `~/rk_chk_par_b/`: `run_all.sh` (chk_methods.py then a first chk_lemmas.py run, which stopped at a wrong
example of mine; fixed), `run3.sh` (chk_merge120.py and the final chk_lemmas.py; started three times by a retry loop
of mine after ssh connection resets, the three copies finished within minutes and wrote identical outputs), and
chk_lemma36_completion.py. The output of the failed first lemma run was discarded. All on core 13 only, under 1 GB, minutes each.
