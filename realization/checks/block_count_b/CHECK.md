# Check B of `realization/block_count/NOTES.md`: independent recomputation

Date: 2026-12-12. Independent checker B (one AI agent). Not peer reviewed. I did not import any program of the author
(`block_count/*.py`, `count_big.cpp`); I read `fromsys.py`, `blocks.py` and `lemD_test.py` only to learn the input format and
the author's conventions, and wrote my own programs from the definitions of `superlinear/step_two/NOTES.md` Section 1 and
`growth13/NOTES.md` Section 0. The count is a copy of check B of constants_diag (`../constants_diag_b/own_count.cpp`,
`ref_count.py`, `own_bounds.py`, written and validated by that checker) with the budget rule added by me. I compared numbers with the
author's result files, but no code. I did not coordinate with check A.

Labels: [P] proved; [X] exact computation (over Q or over the integers); [M] exact computation modulo P = 2147483579 (the prime of
the stored plays); [N] numerical (floating-point least-squares fits); [H] hypothesis; [Q] quoted (place given).

**Notation** (as in the author's NOTES). Level k; U_j(s) = polynomials of the elements of E_j whose column vanishes at stages 0..s;
x = dim U_k, kappa = dim U_(k+1) - x - 1; alpha, beta, rho = stages of order k, k+1, >= k+2; new = cuts U_k; down = cuts U_(k+1)
only. Exact block = maximal run without alpha, beta or down stage; q = its number of new stages; (a, b] = the block, a the stage
before its first stage, b its last new stage. Q = Z_b/Z_a, with S (from A) and tau (from D); its dual Q* = U_k(a)/U_k(b) =
U_(k+1)(a)/U_(k+1)(b) carries J (integration from 0) and t (multiplication by t), the transposes of S and tau. m_c = number of new
stages of the block with node c; pairs = sum_c floor(m_c/2). e_X = 1 if X(b) != 0, else 0; e_exact = dim(W_b cap <e_1>), which is the
e of the proof of L1 ([S2] Lemma 1: the kernel of S on W_b); it is 1 exactly when every polynomial of U_(k+1)(b) has zero
coefficient of t. N_R(g,h) = count with budget R (scenario budR); N_gen = scenario stored; S_lb(p) = stage lower bound from a table.

## Verdicts

1. **Block data: confirmed [M] (mod-P plays), [X] (the nine plays given over Q).** My own code recomputes all 62 stored systems
   (not only 15): 1,829 exact blocks, the largest q for each kappa (1, 2, 2, 3, 4, 6, 7, 9, 7, 2, 3 at kappa = 1..11), 19 blocks with
   a repeated node, one block with q > kappa + e (wm38, level 35, kappa = 8, q = 9, X = 0, three pairs), none with q >= 2 kappa - 1 at
   kappa >= 2, q <= kappa + 1 in every block, and the event string of wm40 at level 30. All agree with the NOTES.
2. **Lemma D: holds on every block, and every step of its proof was verified on every block [M/X].** Beyond the inequality, on all
   1,829 blocks: J^2 = 0 on Q*, tJ = Jt, t is diagonalizable with eigenvalue multiset equal to the nodes of the new stages of the
   block (step (i)), rank(J on each eigenspace) <= floor(m_c/2) (step (ii)), dim ker J <= kappa + e_exact (step (iii)). The proof is
   correct as written as far as I re-derived it (steps (i)-(iii); Section 2) [P, checked]. Remark 3 (the finish end) was not checked.
3. **Long and excess blocks [X], [M]; negative controls.** h1_t1 block (nodes 0, 1, 1, 3), exactly over Q: q = 4, kappa = 2,
   e_exact = 1, one pair, rank J = 1: the bound 4 is attained. wm38 excess block [M]: rank J = 3 = pairs, dim ker J = 6, bound 11.
   Both violate the false version q <= kappa + e; the h1_t1 block also violates q <= kappa + pairs (no e). Fake distinct nodes in the
   wm38 block are rejected by the eigenvalue test.
4. **Count with budget: confirmed [X].** My C++ count agrees with my Python reference (full state) at g + h <= 14 in 7 scenarios
   (stored, blkhalf, bud0, bud1, bud2, bud3, bud5; Section 3), and with the author's stored tables at all 3,003 pairs (g + h <= 80) in
   scenarios stored, bud0, bud1, bud3, bud10, and at all 780 pairs of `tab_bud5_S40.txt`, `tab_bud20_S40.txt`. bud0 = blkhalf (tables
   and S_lb at all 4,981 orders 20..5000). Every entry of the table of NOTES 3.1 is reproduced, in particular 388, 1052, 11125 at
   p = 100, 200, 1000; the first orders above the general count, 38, 40, 44, 84; the relation min(N_R, N_gen) = min(N_gen, N_0 + R)
   (R = 1, 2, 3, 5, 10, 20 on g + h <= 40; R = 1, 3, 10 on g + h <= 80), with 699 and 682 of 703 pairs at R = 5, 20; the hand
   bound N_0 <= g^2 + gh + 3g + 2h + 1 on all 3,160 pairs of the table; N_0 = g^2 + gh + h - 1 for 10 <= g, h.
5. **Leading constant: confirmed [N].** My fits on [1000, 5000]: a = 0.3336 (pi = 0), 0.3337 (1), 0.3339 (3), 0.3348 (10), 0.2353
   (general), equal to the NOTES. The DP run on the hand bound itself (N = g^2 + gh + 3g + 2h + 1) gives a = 0.3334, consistent
   with the sketch 3.2(b) and its value 1/3 [N]; I read 3.2(a) and 3.2(b) and found no error [P, sketch, as the author says].
6. **Corrections: two (Section 5), one of a statement, one of wording.** No conclusion changes.

## 1. Block data

### 1.1 Own program `blk_own.py` (with `la.py`)

- `la.py`: my own Gaussian elimination over GF(p) (numpy int64; products < 2^62; matrix products split into 11-bit limbs) and over
  Q (Fractions).
- E_j is generated from (A, C, eta) as span{(w eta, w(J,t)1) : |w| <= j}, level by level. F_j = columns with polynomial 0. Stage
  orders h_s = largest j with s not a pivot (leading position) of F_j; they are checked to be monotone and equal to the stored
  orders. Dimensions use a **rank formula** different from the author's echelon-by-pivot construction:
  dim U_j(s) = (dim E_j - rank Col_j[:, 0..s]) - (dim F_j - rank F_j[:, 0..s]) (valid because the column map is injective on E_j,
  which is checked: admissibility). Also checked at every level: degrees <= j, the polynomials span P_j, U_j is killed at the end,
  stage 0 cuts only the constants (dims k, k+1 after stage 0), drops are 0 or 1, stages of order < k cut nothing, an alpha never
  cuts U_(k+1), no stage cuts U_k without U_(k+1), exactly k new stages, kappa >= 0 while U_k != 0, kappa constant in each exact
  block, L1.
- **dim X(s) computed directly** as (number of stages 1..s of order >= k) - (k - x(s)) (rows of V_k on stages > 0 minus dim Z_s),
  and compared with the rule "X != 0 from the first old alpha or down stage on" at every stage of every level: no difference.
- For every exact block, bases of U_k(a), U_k(b), U_(k+1)(a), U_(k+1)(b) are computed (row reduction of [Col_j[:, 0..s] | Pol_j]);
  the program checks that U_k(a)/U_k(b) -> U_(k+1)(a)/U_(k+1)(b) is an isomorphism (U_k(a) cap U_(k+1)(b) = U_k(b) and
  U_k(a) + U_(k+1)(b) = U_(k+1)(a)), that J and t map U_k(a) into U_(k+1)(a) and U_k(b) into U_(k+1)(b), and computes the q x q
  matrices of J and t on Q*. Then: J^2 = 0, tJ = Jt, for each node value c of the block dim ker(t - c) = m_c with sum q
  (so t is diagonalizable with the right eigenvalues), rank(J restricted to ker(t - c)) <= floor(m_c/2), rank J = sum of these,
  e_exact from U_(k+1)(b), e_exact <= e_X, dim ker J <= kappa + e_exact, and Lemma D with e_exact and with e_X.
  Any failure stops the program (fail fast).

### 1.2 Results (`logs/run_all.log`, `results/all_blocks.json`; 61 s on the laptop, one core)

Systems: all 62 of the NOTES: `game_search/res/` mac12-29 (7), q4-q6, qr4-qr9 (9, exactly over Q), r4-r12 (9), s4-s29 (15),
seed12, seed20, w11-w14 (4); `constants_diag/res2/` wm22-wm40 (13), wv26_B60, wv26_M8, wv30_M8. Extra: qr10, qr11 (skipped by the
author) modulo P; the nine Q files also modulo P (`logs/ws/controls_fields_extra2.log`).

| item | result |
|---|---|
| exact blocks | 1,829 (as stated) [M/X] |
| largest q by kappa = 1..11 | 1, 2, 2, 3, 4, 6, 7, 9, 7, 2, 3 (as in the table of 1.2) |
| blocks with a repeated node among their new stages | 19 (as in `lemD_all.log`) |
| q > kappa + e (e_exact or e_X) | one: wm38, level 35, kappa = 8, q = 9, e_exact = e_X = 0, node multiplicities 2, 2, 2, 1, 1, 1 |
| q <= kappa + 1 | every block |
| kappa >= 2 and q >= 2 kappa - 1 | none |
| Lemma D (e_exact or e_X) | no violation; every proof step held on every block |
| rank J (= rank S) | 0 on blocks with distinct nodes; **equal to the number of pairs in all 19 blocks with a repeated node** (sum 30) |
| e_exact vs e_X | e_exact = 1 in 19 of the 113 blocks with X(b) != 0; e_exact = 0 whenever X(b) = 0 |
| wm40, level 30 | `A+x2 B+ A+ B+ r+ A+ B+ r+x2 A+ B+ r+x3 A+ B+ r+x3 A+ r+ A+ B+ r+x5 B+ rdx6 Bd rdx2` (as in 1.2), kappa up to 8 |
| q4-q6, qr4-qr9 over Q vs modulo P | identical blocks (positions, q, kappa, e, pairs, rank J) [X] |
| qr10, qr11 modulo P (new) | 6 and 9 blocks, all q = 1, no excess; all proof steps hold [M] |

Observation (new, [M/X]): in all data, rank S equals the number of equal-node pairs of the block, so in step (ii) of the proof
each pair contributes rank exactly 1; the only excess comes from the wm38 block, where dim ker S = 6 = kappa - 2 and rank S = 3.
Also, X(b) != 0 does not mean e = 1: e_exact = 0 in 94 of the 113 such blocks, so Lemma D with e_exact is sharper than with e_X.

### 1.3 Long blocks and negative controls (`logs/h1t1_block.log`, `logs/controls_eigen.log`)

- **h1_t1 block** (`h1t1_block.py`, exactly over Q). In the closure model of `h1_lemmaIprime/NOTES.md` Section 1, W = U_k(a)
  (`ex/cc_2_8.json`, coefficient index i <-> t^(i+1), checked on w and g = t w' - 2 w), W1 = W + JW + tW = U_(k+1)(a), U_k(b) = U =
  <w, g>, and U_(k+1)(b) = Q_1(U) + <J s2> (Proposition R of `h1_t1/NOTES.md`: M_4 = v^perp, v = class of J s2). Computed: dim W = 6,
  dim W1 = 9 (b = 3, kappa = 2), dim Q_1(U) = 4, dim U_(k+1)(b) = 5, U_(k+1)(b) cap W = U; on Q* (dimension 4) J^2 = 0, tJ = Jt,
  eigenvalues of t: 0 (1), 1 (2), 3 (1), i.e. the nodes 0, 1, 1, 3; rank J = 1 (on the eigenspace of 1); e_exact = 1. Lemma D:
  q = 4 <= 2 + 1 + 1 = 4, **attained**. That the computed t has exactly the stated eigenvalues confirms the identification.
  Second example `ex/cc0_2_9.json` (nodes 0, 0, 1, 1): q = 4, two pairs, rank J = 1, e = 1, bound 5.
- **wm38 excess block** (stages 194-202 of wm38, level 35): rank J = 3 = pairs, dim ker J = 6 <= kappa + e = 8; bound 11 >= 9.
- **Negative controls.** (a) The false version "q <= kappa + e" (pairs dropped) fails on the wm38 block (9 > 8) and on both h1_t1
  blocks (4 > 3). (b) The false version "q <= kappa + pairs" (e dropped) fails on the cc_2_8 block (4 > 3). (c) Giving the nine new
  stages of the wm38 block pairwise distinct fake nodes makes `analyze_block` stop ("eigenspace of t at node 1000000: dim 0 !=
  multiplicity 1"), so the eigenvalue test is not vacuous.

## 2. Lemma D: the proof re-derived [P, checked; Remark 3 not checked]

(i) In an exact block the stages are rho stages; at a new stage s, w in V_(k+1)(s) with w_s = 1 gives wD in V_k (F4) and
w(D - c_s) has entry 0 at s, so it lies in V_k(s-1); hence tau(Q_s) is in Q_s and tau = c_s on Q_s/Q_(s-1). Correct; the flag
grows exactly at the new stages because Z and W grow together in an exact block.
(ii) S^2 = 0 is [S2] Section 1 / `superlinear/PROOF.md` [Q]; with DA - AD = A^2 on Q this gives tau S - S tau = S^2 = 0 (dually
tJ - Jt = J^2 on polynomials, which I checked on 1, t). So S preserves each eigenspace G_c of the diagonalizable tau, and S^2 = 0
there gives rank <= floor(m_c/2).
(iii) dim ker S <= kappa + e is the first paragraph of the proof of [S2] Lemma 1 [Q], with e = dim(ker S on W_b) <= 1.
The computation of Section 1 confirms each of these on all 1,829 blocks, including the triangularity claim (eigenvalue multiset =
node multiset) and diagonalizability, which the proof takes from [S2].
Not checked: Remark 3 (the finish end, D = Pi(I - C)Pi after a change of basis, lem:hsix). The count of Section 3 uses Lemma D at
both ends, so the bounds for pi pairs depend on it, as the author says.

## 3. The count with a budget

### 3.1 Programs

- `bud_ref.py`: copy of `../constants_diag_b/ref_count.py` (full state, plain memoized recursion; validated by that checker against
  `growth13/count13.py`) with a state component ex: a new rho stage with run > kappa + X (run = its position in the exact block,
  X = 1 if X != 0) sets ex = ex + 1, and states with ex > R are not allowed. Option blk = blkhalf (run <= kappa + X).
- `bud_count.cpp`: the same rule added to `../constants_diag_b/own_count.cpp` (6 more key bits; R <= 62). Terminal caps of
  scenario stored (kappa = 2: 6, kappa = 3: 12, no beta left), as in the author's budR.
- `own_bounds.py`: unchanged copy of check B's program (KMAX = 2500, GMAX = 220; "strict" forbids pairs outside the table).

Reading of the rule: Lemma D gives per block q - kappa - e <= pairs of the block, the blocks of one level are disjoint, and
sum over blocks of floor(m_c/2) <= floor(M_c/2), so the total excess at a level is at most pi; e <= X. So budR with R = pi is a
valid relaxation for every method with at most pi pairs [P], given Lemma D at both ends.

### 3.2 Controls [X]

| control | result |
|---|---|
| `bud_ref.py` = `bud_count`, all g, h >= 1, g + h <= 14 | equal for stored, blkhalf, bud0, bud1, bud2, bud3, bud5 (`logs/ws/job_c40b.log`); bud20 not completed (Section 6) |
| bud0 = blkhalf | tables equal at all 3,160 pairs of g + h <= 80 and all 780 of g + h <= 40; S_lb equal at all 4,981 orders 20..5000 |
| stored, blkhalf vs check B of constants_diag (`T_*_80.txt`) | equal at all 3,160 pairs |
| stored, bud0, bud1, bud3, bud10 vs the author's `res/*_S80_K2500.json` (arrays T) | equal at all 3,003 pairs (g, h >= 2) |
| bud5, bud20 at g + h <= 40 vs the author's `res/tab_bud*_S40.txt` | equal at all 780 pairs |
| S_lb vs the author's `res/*.json` (R) | equal at all 4,981 orders 20..5000 in stored, bud0, bud1, bud3, bud10 |
| table range | S_lb with pairs outside the table forbidden (strict) = S_lb with them allowed (Thm 1 only), at every order 20..5000, in all scenarios: the table g + h <= 80 is large enough |

Cost at g + h <= 80 (`logs/ws/T_*_80.log`): stored 36.7 M states, 2.0 GB, 24 s; bud0 24.4 M, 1.0 GB, 15 s; bud1 41.7 M, 2.0 GB;
bud3 73.2 M, 2.9 GB; bud5 4.5 GB; bud10 192 M states, 8.4 GB, 2 min.

### 3.3 Results

Stage bounds [X, conditional on the rules of [G13] for every (g,h) and on Lemma D at both ends] (`logs/analyze_counts.log`):

| p | 40 | 50 | 60 | 80 | 100 | 150 | 200 | 300 | 500 | 1000 | 2000 | 5000 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| general (stored) | 106 | 143 | 178 | 259 | 351 | 604 | 890 | 1556 | 3182 | 8527 | 23199 | 88524 |
| pi <= 10 | 106 | 143 | 178 | 259 | 354 | 634 | 974 | 1788 | 3852 | 10867 | 30611 | 120212 |
| pi <= 5 (new) | 106 | 143 | 179 | 269 | 367 | 664 | 1012 | 1841 | 3931 | 10995 | 30799 | 120535 |
| pi <= 3 | 106 | 143 | 181 | 273 | 374 | 676 | 1028 | 1863 | 3964 | 11047 | 30877 | 120665 |
| pi <= 2 (new) | 106 | 143 | 183 | 275 | 378 | 682 | 1036 | 1875 | 3980 | 11073 | 30916 | 120730 |
| pi <= 1 | 107 | 143 | 185 | 278 | 383 | 688 | 1044 | 1887 | 3996 | 11099 | 30955 | 120795 |
| distinct nodes (pi = 0) | 108 | 144 | 187 | 282 | 388 | 695 | 1052 | 1898 | 4012 | 11125 | 30994 | 120860 |

Every entry of the NOTES table is reproduced. First order with S_lb above the general count: 38 (pi = 0), 40 (1), 42 (2), 44 (3),
60 (5), 84 (10), as stated for 0, 1, 3, 10. **But the bounds are not larger at every later order** (correction 1): they equal the
general count at p = 47, 48, 49 for pi = 0 (133, 136, 140), at 47-51 for pi = 1, 47-55 for pi = 3, and 91-97 for pi = 10; they are
never smaller than the general count at any order 20..5000.

Relation (`logs/relation40.log`, `logs/analyze_counts.log`) [X]: min(N_R, N_gen) = min(N_gen, N_0 + R) at all pairs g, h >= 2 with
g + h <= 40 for R = 1, 2, 3, 5, 10, 20, and with g + h <= 80 for R = 1, 3, 10; N_R > N_gen nowhere. N_R = N_0 + R at 702, 701, 701,
699, 694, 682 of the 703 pairs (R = 1, 2, 3, 5, 10, 20); the exceptions are small pairs ((2,2), (2,3), ...) where N_R = N_gen.
"699 of 703" (R = 5) and "682 of 703" (R = 20) as stated.

Hand bound [X]: N_0(g,h) <= g^2 + gh + 3g + 2h + 1 at all 3,160 pairs g, h >= 1, g + h <= 80 (least slack 5); N_0 = g^2 + gh + h - 1
at all 1,891 pairs with g, h >= 10.

Fits S_lb(p) = a p^(3/2) + b p + c, least squares over all integers p in the range [N]:

| range | general | pi = 0 | pi = 1 | pi = 3 | pi = 10 |
|---|---|---|---|---|---|
| [1000, 5000] | 0.2353 | 0.3336 | 0.3337 | 0.3339 | 0.3348 |
| [2000, 5000] | 0.2353 | 0.3335 | 0.3336 | 0.3338 | 0.3345 |
| [500, 2000] | 0.2350 | 0.3338 | 0.3341 | 0.3347 | 0.3369 |

The [1000, 5000] row equals the NOTES. The DP applied to the closed form N = g^2 + gh + 3g + 2h + 1 (the bound 3.2(a), no other
table; `gen_formula_table.py`, `results/B_Fhand_120.json`) gives a = 0.3334 on [1000, 5000] and [2000, 5000] (and N = g^2 + gh gives
0.3336), consistent with 1/3 = 0.3333 [N]; S_lb(bud0) >= S_lb(hand formula) at every order (difference 929 at p = 1000).

## 4. Section 3.2 read [P, sketch]

(a) The count is right: kappa = (new alphas so far) - (downs so far); at most g downs before U_k = 0; at most 2g + h separators;
kappa bounds i, g - j, g for the blocks after the i-th alpha, the j-th down stage, a beta; sum g^2 + gh; plus e <= 1 per block and
at most g + h new alphas and betas. (A beta that is also a down stage is counted once as a down stage; the bound still holds.)
(b) The grouping argument is sound as a sketch: if g_k < g_(k+1) then with s = g_k + g_(k+1), k <= g_k s + 3s + 1 <= s^2/2 + 3s + 1
gives s >= sqrt(2k) - O(1) directly (the case distinction "if s is larger than sqrt(2k)" is not needed); otherwise
2 g_k^2 + 5 g_k + 1 >= k. Each index is covered once (pair, single after an up step, or down index). The constants and the end
effects (a run of up steps reaching K-1) are O(1) per index, so O(K) in total, as the author says. The numerical value 1/3 agrees.

## 5. Corrections

1. **Summary item 3, "it is larger than the general count from order 38 on"**: not at every order. For distinct nodes the bound
   equals the general count at p = 47, 48, 49 (133, 136, 140); it is larger at every other order 38..5000 and never smaller [X].
   Suggested: "it is at least the general count at every order and larger at every order >= 38 except 47-49". (Section 3.1 states
   only the first orders, which are right; for pi = 1, 3, 10 the bounds equal the general count at 47-51, 47-55, 91-97.)
2. **Wording, Section 2 (iii) and the count:** e in Lemma D is dim(W_b cap <e_1>), and it can be 0 while X(b) != 0 (94 of the 113
   such blocks in the data). The count uses e <= [X != 0], which is valid; the NOTES' "e = 0 if X = 0 at the end of the block, e <= 1
   otherwise" is right, but stating e exactly would make the data test sharper (all statements still hold with e_exact).

Not corrections, but additions: rank S = number of pairs in every data block with a repeated node; pi = 2, 5 rows above; the table
range check (strict) for the budget scenarios.

## 6. Not done here / open

- Remark 3 of Section 2 (finish end) and the [H] statements of Sections 1.3 and 4 (adversarial search; general case) were not
  checked; I did not rerun the adversary.
- The Python reference for bud20 at g + h <= 14 (full state) was stopped by me after 13 minutes at 8.4 GB; it is not needed: the
  rule is the same code for every R and agrees for R = 0, 1, 2, 3, 5, and the C++ bud20 table at g + h <= 40 equals the author's.

## 7. Files and reproduction

Laptop: `python3 -B run_all.py all results/NEW.json` (61 s; all 62 systems, all proof steps), `python3 -B controls.py eigen`,
`python3 -B h1t1_block.py ../../h1_t1/ex/cc_2_8.json 0,1,1,3`, `python3 -B analyze_counts.py`, `python3 -B relation40.py`.
Workstation (folder `rk_block_count_b/realization/checks/block_count_b` in the home directory, with copies of `game_search/res` and
`constants_diag/res2` at their relative places): `g++ -O2 -std=c++17 -o bud_count bud_count.cpp`; `job_tables.sh CORE 80 SCEN...`
(tables and bounds), `job_ctrl.sh CORE` (reference comparison g + h <= 14), `job_ctrl2.sh CORE` (tables g + h <= 40, `controls.py
fields extra`), `job_formula.sh CORE` (bounds from the closed forms). Tables in `tables/`, bounds in `results/B*_*.json`, workstation
logs in `logs/ws/`.
