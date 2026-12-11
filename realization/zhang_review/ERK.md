# Zhang's RKResearch archive: explicit Runge-Kutta (ERK) results compared with ours

Date: 2026-12-11. Reviewer: one AI agent (Claude), laptop only, read-only use of the clone `external/RKResearch/`
(commit a91c79dd9). Not peer reviewed.
Checked twice (checks/zhang_review_a, checks/zhang_review_b); corrections applied 2026-12-11. Corrections are marked
A-n (item n of Section 5 of `realization/checks/zhang_review_a/CHECK.md`) or B-n (`realization/checks/zhang_review_b/CHECK.md`);
both checks give the verdict "holds".

Labels: [Q] quoted from Zhang's archive (path relative to `external/RKResearch/ai-generated/`) or from our files;
[X] exact computation; [N] numerical (high precision unless stated); [I] interval/ball arithmetic; [P] proved;
[H] judgment.

Notation (Zhang's, used below): grade = tree size minus one; c = A1, C = diag(c), Y = I - C, B = diag(b);
E_g = span of the stage vectors Phi(t) of all rooted trees of grade <= g (size <= g+1); F_g ("pure space") = the
combinations in E_g whose exact polynomial model is zero (stage defects); f_g = dim F_g; L_t = backward pure rows of
cost <= t; W = Ann(E_6) (row vectors killing E_6); "aligned" means bA = bY (our D(1)); "full spread" means
F_6 = F_5 + C F_5; "one-spill" means dim(F_5 + C F_5) = 6 < f_6 = 7.

## 1. Order 12: is there a discrepancy? (No.)

**What Zhang claims [Q].**
- `CURRENT.md` (Dec 4 and Dec 11 updates; table "Real and ordered-field lower bounds"): ERK order 12 over the reals is
  **19-20**. Lower bound 19 over ordered fields from a written exclusion of 18 stages
  (`research/erk12-eighteen-real-coverage-join/PROOF.md`, `research/erk12-eighteen-last-minimum-complete/`); over
  unordered fields of characteristic 0 and over rings only 18 (`lower-bounds/README.md`,
  `lower-bounds/paid-beta/05-PAID-ORDER-TWELVE.md`). Upper bound 20: a real algebraic tableau with a certified real
  root (`research/erk12-f9-offmesh-interleaved-repeat-twelve/`); 21 certified in Lean
  (`research/erk12-twenty-one-native-ordinary/`).
- At 19 stages Zhang has only tableaux of exact order 11 (`research/erk12-f9-transmitting-terminal-one-eleven/`,
  `research/erk12-nineteen-aligned-cubic-reverse-order-eleven/`), and an ongoing case analysis to exclude 19 stages
  (944 folders `research/erk12-nineteen-*`). `CURRENT.md`, section "Active real stage-count gaps (December 4, 2026)",
  line 42: "Other 19-stage cases are still open." (A-7: this sentence is from the December 4 section, not the
  December 11 update; line 46 has a similar one.)
  The rank reduction leaves (f_5, f_6) in {(5,6), (5,7)} after (6,7) and (5,8) were excluded.

**What we claim [Q].** FINDINGS 67 and 72: five 19-stage tableaux of classical order 12 with real algebraic
coefficients (existence by hand plus Krawczyk/ball arithmetic, `realization/checks/one_more_order12_nonlinear/CHECK.md`);
lower bound 19 over every field of characteristic 0 from the linear (caterpillar) conditions (FINDINGS 46, 49).
Files: `realization/one_more/order12_nonlinear/methods/s19_p12_{small,first}.txt`,
`realization/one_more/order12_opt/methods/s19_p12_{balanced,minerr,smallcoef}.txt`.

**My checks.**
- [N] Own program (`erk_scripts/treecheck.py`, fixed-point integers with 110 digits, trees generated independently,
  counts 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486): all 7813 conditions through order 12 hold with
  max |b Phi(t) - 1/gamma(t)| = 8.3e-100 (small), 2.0e-96 (first), 3.4e-110, 4.1e-110, 2.3e-110 (balanced, minerr,
  smallcoef); order 13 fails (max defect 1.6e-7, 4.9e-5, 1.7e-7, 1.4e-7, 7.4e-7). Negative control: changing one
  entry of `s19_p12_small` by 1e-30 gives defects of 1e-31 at every order >= 2. (Check B, own program: 8.3e-100,
  2.0e-96, 1.0e-110, 1.5e-110, 5.6e-111; the last digits of the three smallest differ through rounding, all far below
  the accuracy of the stored decimals.)
- [I] Reran `realization/checks/one_more_order12_nonlinear/certify.py` on `s19_p12_small.txt`: both Krawczyk tests
  PASSED, 131 quantities certified nonzero, 7 s. (I did not reread the hand proof.)
- [N] Placement of our tableaux in Zhang's case tree (`erk_scripts/zhangpred.py`, `pure.py`, `ranks.py`, `catL.py`;
  60-90 digits; every rank decision had a gap of at least 1e-6 versus 1e-57 or smaller; check B, with its own code and
  normalization, gets the same ranks with smallest accepted residual 6.0e-9 and largest rejected 3.6e-94: the threshold
  numbers depend on normalization and insertion order). All five tableaux have the same invariants (check B recomputed
  every row of this table except the L, W and C-invariant rows, and agrees):

  | invariant | value |
  |---|---|
  | dim E_g, g = 0..10 | 1, 2, 4, 6, 8, 11, 14, 16, 17, 18, 19 |
  | f_g, g = 2..10 | 1, 2, 3, 5, 7, 10, 12, 14, 16, so (f_5, f_6) = **(5, 7)** |
  | bA - bY | 0 to 1e-60: **aligned** |
  | (bA)_18 = b_18 (1 - c_18) | -0.096 (small): **protected** |
  | dim(F_5 + C F_5) | 6: **one-spill**, not full spread |
  | maximal C-invariant subspace of F_6 | 0 |
  | dim L_2..L_5 | 1, 2, 3, 5 ("late adjoint surplus" (3,5)); dim W = 5, dim(W + WC) = 7 |
  | terminal | c_19 = 1, e_19 in E_6, b_19 = 0.02255 (small), not 1/42 |
  | zero weights | stages 2, 3, 4, 6; repeated nodes (4,5), (6,7), (15,16) (and (3,8) in the opt tableaux) |
  | head | c_4 = c_5 = 2 c_3; Ac - c^2/2 is supported on stage 2 only |

- [N] Zhang theorems whose hypotheses our tableaux satisfy, and whose conclusions hold for them:
  (f_5, f_6) in the allowed list, b_19 != 0, c_2 != 0 (`research/erk12-nineteen-high-pure-rank/`);
  aligned (5,7) with dim L_5 = 5 implies (bA)_18 != 0 (`research/erk12-nineteen-aligned-five-seven-unprotected/`);
  dim E_g = f_g + 13 - g for g = 6..10, (dim E_7, f_7) = (16, 10), the terminal axis has scalar model
  42 b_19 X D(X) with D = 132X^5 - 330X^4 + 300X^3 - 120X^2 + 20X - 1 (I checked 42 b_19 F(c) - e_19 in F_6),
  and b_19 != 1/42 forces a one-spill (`research/erk12-nineteen-aligned-five-seven-terminal-alias-ranks/`);
  "a literal coordinate three-plane F_4 is impossible" (our F_4 has dimension 3 on 4 coordinates;
  `research/erk12-nineteen-five-pure-distinct-active-reduction/`); no invariant intermediate between F_5 and F_6.
- [Q]+[X] Why no Zhang exclusion covers our tableaux: 255 width-19 notes contain F_6 = F_5 + C F_5; those I read (late-surplus, two-escape, quiet complementary, five-head) assume this full spread and so do not
  apply (ours is one-spill); the one-spill results I found (`erk12-nineteen-five-seven-dense-unit-prefix`,
  `-nonunit-first-complete`, `-unit-free-local-products`, `-invariant-second-complete`,
  `-noninvariant-eigenline-outside-terminal`, `erk12-nineteen-five-pure-distinct-active-reduction`) all assume
  nonalignment (bA != bY); the "quiet/nonquiet complementary" exclusions assume nodes at the roots of D
  (0.0849, 0.2656, 0.5, 0.7344, 0.9151), which ours do not have; and three aligned (5,7) notes say explicitly that
  they do not treat the one-spill case (`erk12-nineteen-aligned-five-seven-five-head-noncore-complete`, end;
  `-maximal-double-head`, Result; `-terminal-alias-ranks`, Section 3). I did not audit all 944 folders.
- [Q]+[N] Check A (Section 2) confirmed the hypotheses above and read the result statements of all 22 of the 944
  `erk12-nineteen-*` READMEs that mention one-spill (255 contain F_6 = F_5 + C F_5). Besides those named above:
  `five-pure-cyclic-fold`, `-cyclic-repeat-ingress`, `-distinct-active-exit`, `five-seven-full-spread-unit-inertia`,
  `-noninvariant-eigenline-terminal-unit`, `-two-label-maximal-living` assume nonalignment; `five-pure-head-graph` and
  `five-head-three-adjoint-protected-solitary-complete` assume full spread; `folded-high-pure` and `large-raw-ingress`
  are about f_6 = 8; `high-pure-rank`, `aligned-five-seven-unprotected`, `aligned-five-seven-terminal-alias-ranks` give
  necessary conditions that ours meet. The one exclusion not mentioned above, `erk12-nineteen-five-pure-localized-spill`
  (one-spill, (5,7)), needs a single-clock vector eta in F_6 outside F_5 + C F_5; `s19_p12_small.txt` has none: every
  single-clock part of F_6 lies in F_5 + C F_5 [N, check A, `realization/checks/zhang_review_a/singleclock.py`, 80
  digits, tolerance 1e-40]. So **no exclusion among the 277 notes that mention a spread hypothesis covers our tableau**;
  the about 667 notes that mention neither were not read.

**Verdict [H, high confidence; supported by both checks, within the notes read].** There is no contradiction. Zhang's "19-20" is the interval Zhang can prove without
our construction; our method lies in the aligned, protected, one-spill (5,7) branch that Zhang has not treated. Zhang's
necessary conditions for 19-stage methods hold for our tableaux, which is a check of both sides. With our tableaux
(existence [I]+[P], not peer reviewed) the minimum over the reals is 19. Zhang's agents are still spending effort on
excluding 19 stages (Dec 11 update), so telling Zhang about `s19_p12_small.txt` and its invariants (table above)
would be useful to both projects (the user decides; I sent nothing). Remark: Zhang's derived structure in the
full-spread "two-escape core" (`erk12-nineteen-aligned-five-seven-two-escape-core-cubic`: Ac - c^2/2 on a single
clock c_2, c_4 = c_5 = 2c_3) is also the structure of our tableaux.

## 2. Other orders

| order | Zhang, reals [Q `CURRENT.md`] | Zhang, char. 0 fields [Q `lower-bounds/README.md`] | ours [Q `stage_bounds.md`] | consistent? |
|---|---|---|---|---|
| 9 | 13 | 12 | 13 (char. 0) | yes |
| 10 | 15 | 14 | 15 (char. 0, FINDINGS 41) | yes |
| 11 | 17 | 17 | 17 (Zhang's method) | yes |
| 12 | 19-20 | 18 | 19 (char. 0) - 19 | yes (Section 1) |
| 13 | 20-23 | 20 | 22 - 22 | yes |
| 14 | 21-26 | 21 | 24 - 25 | yes |
| 15 | 23-31 | 23 | 27 - 28 | yes |
| 16 | 26-34 | 25 | 30 - 31 | yes |
| 17-20 | 27-38, 29-42, 30-46, 32-51 | 27, 28, 30, 31 | 33-35, 36-39, 39-43, 42-47 | yes |

Our intervals lie inside Zhang's at every order; our lower bounds (characteristic 0) are higher from order 13 on and
also higher in characteristic 0 at orders 9, 10, 12. No Zhang construction has fewer stages than ours, and Zhang has
no ERK exclusion at a width where we have a method (Zhang's ERK16 work is at widths 25-26, `research/erk16-*`; its
only ERK13 and ERK15 folders are a rational control and a fixed-chart scout).

My checks of our methods at these orders [N] (`erk_scripts/treesample.py`, 110-120 digits):
- order 13, `realization/one_more/order13_nonlinear/methods/s22_p13_first.txt`: all 20,299 trees <= 5.3e-107; all
  32,973 trees of order 14 checked, max defect 6.7e-7 (fails).
- order 14, `realization/one_more/order14_nonlinear2/methods/s25_p14_small.txt`: all 53,272 trees <= 2.0e-107;
  40,000 random trees of order 15, max 1.8e-6 (fails). Check B checked all 87,811 trees of order 15 (max 1.76e-6).
- order 16, `realization/one_more/order16_31/methods/s31_p16_first.txt`: all trees through order 13 and 15,000 random
  trees at each order 14-16, max 6.3e-110; order 17 sample max 7.8e-4 (fails). In double precision
  (`treecheck_np.py`) all 376,464 trees through order 16 are <= 3.4e-10 and order 17 reaches 5e-3. The existence
  proof (FINDINGS 137, `realization/checks/orders16_21_exact/`) was not rerun.
- [N] The caterpillar growth lemma of FINDINGS 49 (dim F_{k+1} >= dim F_k + 2 for 5 <= k <= p-5) holds on the
  19-, 22- and 25-stage tableaux (`catF.py`; the caterpillar E_k equal Zhang's rooted E_g here).

## 3. Lower-bound techniques of Zhang that might help our open problems (ranked) [H]

General judgment: Zhang's lower-bound machinery is the same kind of flag framework as ours (E, F, L spaces, rank
windows, chronology), applied to the full rooted-tree conditions and often using the reals. At every ERK order >= 13
it gives weaker bounds than our counts for linear problems, so it will not move our general bounds or the constant
0.236. Its value for us is in the two places where linear-only, characteristic-free arguments stall.

1. **Signed bilinear (isotropy) bounds from rooted products** (medium). Products of stage vectors are stage vectors of
   trees (Phi(t1) Phi(t2) = Phi of the tree with joined roots), so for u in F_i, x in E_j with i + j <= p - 1,
   b (u x) = 0; with a backward seed s instead of b the grade bound changes. Zhang uses this with "a totally
   isotropic subspace of a nondegenerate m-dimensional diagonal form has dimension at most floor(m/2)"
   (`research/erk16-width25-eighth-nine-stationary-single-first-seed/README.md`, around line 111; valid over any
   field) and, over the reals, signature counts. For order 14 with 24 stages *for nonlinear problems* this gives
   conditions that the linear case analysis cannot use, e.g. dim of F_i restricted to the stages with b_k != 0 is at
   most min(n_+, n_-) when 2i <= 13 (n_+-, number of positive/negative weights), and F_i is b-orthogonal to E_j there.
   Our FINDINGS 63 already lists the product conditions; the signature step is the new part. Worth a short test on
   the order-14 equality structure before more exact case analysis.
2. **Positivity over the reals, then real-closure transfer** (medium for order 15 with 27, medium-low for order 14
   with 24). Example: a pure-model vector supported on stages with clock 1 and nonzero weight has zero scalar model
   because int_0^1 (1-X) p(X)^2 dX > 0 (`research/erk12-nineteen-five-pure-distinct-active-reduction/README.md`,
   Section 1); Zhang's DIRK14 "Gaussian contrast" is of the same kind. At order 15 with 27, linear tableaux exist
   modulo 31 (`realization/one_more/order15_27c/`), so a characteristic-free proof cannot work; an argument over the
   reals can, and Zhang's transfer (statement over R => every ordered field) is the standard way to state it. This is
   option (b) of REVIEW.md Section 5. Caveat [H]: non-lifting of the mod-31 tableaux to Z/31^2 does not by itself
   exclude solutions over ramified extensions of the 31-adic integers or with 31 in denominators, so it does not
   settle characteristic 0.
3. **Terminal-marker model** (medium-low). In an equality case the last axis lies in E_6 with scalar model
   42 b_s X D(X), D the Jacobi polynomial orthogonal to P_4 for X(1-X); in full spread this fixes b_s = 1/42
   (`erk12-nineteen-aligned-five-seven-terminal-alias-ranks`). The analogue at order 14 with 24 stages (terminal axis
   in E_7, degree-7 model) would pin weights in the type A/B ends of `cgpt/order14-24/`; cheap to test on our 25-stage
   order-14 tableaux.
4. **Characteristic transfer and "paid" denominators** (low-medium). `lower-bounds/CHARACTERISTIC-TRANSFER.md`:
   nonexistence over all characteristic-0 fields implies an integer N with N = 0 in any ring carrying a
   counterexample, so only primes dividing N are exceptional. Zhang's notes track which integers a proof inverts
   (factorials, Hilbert/Beta determinants through about 2p), which predicts the exceptional primes. Zhang's 20-stage
   ERK12 witnesses exist in characteristics 29, 31, 37, 41 (`research/erk12-twenty-characteristic-{29,31,37,41}/`),
   the same range as our exceptional primes at orders 15 and 16 (31; 31, 37, 41). A char-0 proof at order 15 with 27
   must therefore use a step whose determinant is divisible by 31; finding that step first is in line with REVIEW.md.
5. **Rank windows, Hermite gain floor((j+1)/2), invariant-intermediate debit, characteristic-free "paid" proofs at
   orders 13-20** (low): these give Zhang's bounds 20-32, all below ours.
6. **Asymptotic constants** (none found): Zhang's general ERK bounds are linear in p (3d+2 at order 2d+1, ceil(3r/2));
   the "uniform leapfrog" bound 1 + floor(p^2/4) (`research/erk-uniform-leapfrog/UNIFORM-LEAPFROG-WIDTH.md`) holds only
   within that architecture. Nothing bears on 0.236 p^(3/2).

## 4. Constructions and ideas we lack

- No Zhang ERK tableau over the reals has fewer stages than ours at any order 9-20 [Q `upper-bounds/README.md`].
- Rational coefficients [Q]: order 9 in 14 stages (`research/erk9-fourteen-rational-triple/`, Lean-certified in
  `research/erk9-fourteen-native-upper/`), order 10 in 16 (`research/erk10-sixteen-rational-mirror/`); ours: order 10
  in 17 (FINDINGS 56), none at order 9 that I know of. Not relevant to stage bounds over the reals.
- Finite fields and p-adic lifts [Q]: 20-stage ERK12 over F_p and Z_p for p = 29, 31, 37, 41; portfolios of tableaux
  covering all fields of characteristic 0 or > 11 (`research/erk9-fourteen-field-portfolio/`).
- End-to-end Lean certification of a real algebraic tableau of order 12 (21 stages,
  `research/erk12-twenty-one-native-ordinary/`) [Q]: a route to formalize our 19-stage method, whose proof is
  currently by hand plus ball arithmetic [H].

## 5. Reproduce (from the repository root, laptop, each < 15 s)

```
S=realization/zhang_review/erk_scripts
python3 $S/treecheck.py realization/one_more/order12_nonlinear/methods/s19_p12_small.txt 19 12 110
python3 $S/zhangpred.py realization/one_more/order12_nonlinear/methods/s19_p12_small.txt 19 10
python3 $S/pure.py      realization/one_more/order12_nonlinear/methods/s19_p12_small.txt 19
python3 $S/ranks.py     realization/one_more/order12_nonlinear/methods/s19_p12_small.txt 19 10
python3 $S/catL.py      realization/one_more/order12_nonlinear/methods/s19_p12_small.txt 19 6
python3 $S/catF.py      realization/one_more/order12_nonlinear/methods/s19_p12_small.txt 19 8
python3 $S/treesample.py realization/one_more/order16_31/methods/s31_p16_first.txt 31 16 15000 115
python3 $S/treecheck_np.py realization/one_more/order16_31/methods/s31_p16_first.txt 31 16
(cd realization/checks/one_more_order12_nonlinear && python3 certify.py ../../one_more/order12_nonlinear/methods/s19_p12_small.txt)
```

Open: the about 667 `erk12-nineteen-*` notes that mention neither full spread nor one-spill were not read (check A read
the 22 one-spill notes; none covers our tableaux); Zhang's DIRK results are reviewed elsewhere.
