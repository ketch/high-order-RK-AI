# Check B of `effective_order/hankel/NOTES.md` (Hankel rank profiles for effective order, linear problems)

Checker B, 2026-12-11. Focus: the computations, redone with independent code. Nothing was imported from the
author's scripts or from `catlib.py`; the author's `tri_bound.py` and logs were read only to compare results
after mine were computed. The text of the NOTES was not edited.

**Labels.** [P] proved (argument given or checked by hand); [X] exact rational computation; [M] exact computation
modulo the primes 2^31 - 1 and 998244353 (both used for every [M] item); [N] numerical (mpmath); [Q] quoted.

## Verdict: holds with corrections

Every computational claim I checked holds, except one miscount in a table. I also have three corrections to
statements and an addition about the classical-profile locus. In detail:

1. **Miscount** (Section 3 table, row (8,9)). The NOTES give 13 / 14 / 10 files for the three (8,9) profile classes.
   That is 37 files, but there are 36 (8,9) files. The correct split is **13 / 13 / 10** [N], and the author's own
   log `logs/stored_p8.log` gives the same 13 / 13 / 10. So the table has a typo.
2. **Lemma W needs a nonempty window** (Section 4). As stated ("for integers a, a' >= 0"), the lemma would allow
   rows and columns that are empty, and then it gives the false bound s >= a + a'. With a = a' = p - 1 my first
   implementation got W = 2p - 2 at beta = 0. The fix is to require a <= j and a' <= k. Then the tall-tree entry
   1/(a+a'+1)! makes r_{a,a'}(j,k) >= 1, so the window has at least one stage, and the proof goes through. The
   author's `tri_bound.window_bound` already imposes a <= j and a' <= k (and j1 >= j, k1 >= k, which changes
   nothing). So the computed W values are correct; only the statement needs this condition.
3. **Omitted entries** (Section 3 table). The (9,11) method has r(5,3) = 7 (the H-generic value is 8), and so do
   the (9,12) linear classes with r(4,3) = 7 (the 4 + 5 + 1 files). The NOTES leave these entries out of the column
   "differs from H-generic at". The rest of each row is correct.
4. **The classical locus at p = 5 is more than a curve** [N, with a hand argument]. Besides the curve of the
   NOTES, 7 of my 10 random starts at p = 5 converged to nonzero beta **in H**: beta([.]) = 0 and
   beta(t_{Aw}) = -beta(t_{Cw}). At these points the Jacobian of the rank conditions has two singular values below
   1e-101 (others >= 2), so the solution set there has local dimension 2 (assuming the variety is smooth there).
   Why [P given the M profile]: in H at p = 5 the only block whose H-generic rank exceeds the classical one is
   (2,2) (4 against 3). So the classical locus in H is one determinant condition on a 3-dimensional space through
   0, which leaves a set of dimension at least 2. At the curve points of the NOTES the local dimension is 1, as
   claimed. This does not contradict any statement in the NOTES, but "a curve" is not the whole locus. At p = 6,
   none of 10 starts found such H points (8 found the curve, 2 stalled at residual 2.5e-3) [N; not a proof that
   there are none].

**Addition (answers part of Section 6, item 2).** I found the curve in closed form, and it does not continue to
p = 7. See item (4) below.

## What was reproduced

Code: `cat.py` contains caterpillar words and trees, the character product "chi first, then psi" over
root-keeping subtrees, the inverse, gamma_beta = beta e beta^(-1), Hankel blocks, ranks modulo a prime, and W
written directly from its definition. The tests in `test_cat.py` (log `logs/test_cat.log`) all pass:
- cuts of caterpillars stay caterpillars;
- the product is associative, chi chi^(-1) = 1, and e e = e_2 [X];
- the product agrees with composing two random rational tableaux (first, then second) [X];
- b w 1 = alpha(t_w) for all words of length <= 4 [X];
- conjugating by beta = 0 gives e [X];
- gamma(t_{A^n}) = 1/(n+1)! for random beta [X].

### (1) Generic profiles and strata [M]

`profiles_mod.py`, `run_mod.sh`, `summary_mod.py`; logs `logs/mod_*.log` and `logs/summary_mod.log`.
- **Generic beta**, p = 5..10, 2 samples per prime: r(j,k) = min(2^(j+1) - 1, 2^k) for k >= 1 (and 1 for k = 0)
  at every j + k <= p - 1. **Holds.**
- **Generic beta in H** (S_1), p = 5..10: r(j,k) = min(2^j, 2^k). **Holds.**
- **Dimensions of the beta spaces.** H: 3, 7, 15, 31, 63, 127 for p = 5..10. Strata S_2..S_5 at p = 7, 8, 9:
  7/3/1/0, 15/7/3/1, 31/15/7/3. These match the Section 4 table.
- **Strata S_2, S_3, S_4 at p = 9.** My full tables are identical to the author's logs. Anti-diagonals: S_2 gives
  2, 3, 5, 9, 8, 4, 2 with r(4,4) = 9; S_3 gives r(3,3) = 4 and r(4,4) = 6; S_4 gives r(3,3) = 4, r(4,4) = 5 and
  r(5,3) = 7. **Holds.** Every stratum gave a single profile per prime.
- **Smallest profile.** det(1/(i+m+1)!)_{i,m<=q} is nonzero for q <= 9 [X] (`misc_exact.py`). gamma = e and the
  classical profile hold at beta = 0 [X]. **Holds.**
- **Section 1 (free coordinates).** For n = 3..10, the linear map from beta on order n-1 to gamma on the C-leading
  trees of order n is square of size 2^(n-3) with full rank [M] (`misc_exact.py`). **Holds.** (The author's check
  is over Q; mine is modulo the two primes.)

### (2) W(gamma) [M]

Same runs. W = max over a <= j, a' <= k, j + k <= p - 1, j1 + k <= p - 1, j + k1 <= p - 1 of
a + a' + r(j1,k) + r(j,k1) - r(j,k).

| beta | p = 7 | p = 8 | p = 9 | p = 10 |
|---|---|---|---|---|
| generic | 9 | 16 | 18 | 32 |
| H | 9 | 10 | 17 | 19 |
| S_2 | 7 | 10 | 11 | - |
| S_3 | 7 | 8 | 11 | - |
| S_4 | 7 | 8 | 9 | - |
| S_5 | 7 | 8 | 9 | - |
| beta = 0 | 7 | 8 | 9 | - |

This agrees with the NOTES, including W = p on S_{p-5} (dimension 7) and at beta = 0. **Holds.** (The p = 10
values are mine; the NOTES give none.) At p = 5, 6: generic 5, 8; H 5, 6; every stratum and beta = 0 give p.

### (3) Stored methods [N]

`stored_num.py` computes everything from the tableau entries (mpmath, 80 digits). It forms b u v 1 and takes the
SVD of every block r_{a,a'}(j,k). The rank counts singular values above 1e-40 times the largest entry of the block.
It ran on the workstation, two cores, about 3 minutes in all. Logs: `logs/stored_num_{0,1}.log`, summary in
`logs/summary_stored.log`.
- **Gap.** Over all blocks of all 150 files, the largest dropped singular value is 6.9e-78 of the largest entry
  (the working-precision level), and the smallest kept one is 2.2e-10.
- **Positive control.** gamma_beta computed from each file's beta lines with my own conjugation agrees with
  b w 1 on caterpillars of order <= p to within 2.3e-78, in all 150 files.
- **Profile classes.** The classes and their counts agree with the table, except for the (8,9) count (correction
  1) and the omitted r(5,3) entries (correction 3):
  - (6,6): 4 files with no difference (1, 2, 6, 8) and 4 files with r(1,2..4) = 3 and r(2,3) = 6;
  - (7,7): all 30 have r(3,3) = 7, as do all 3 (7,8) files;
  - (8,9): 13 (7,7,8) / 13 (7,8,7) / 10 (8,8,8);
  - (8,10): all 5 as stated;
  - (8,11): both as stated;
  - (9,11): as stated, plus r(5,3) = 7;
  - (9,12) linear: 7 / 4 / 5 / 1 as stated, plus r(5,3) = 7 in the 4 + 5 + 1 files;
  - (9,12) and (9,13) for all trees: 30 / 11 / 7 as stated.
- **W.** W <= s at all 150 files. W = s at all (6,6), (7,7) (all 30), (7,8), (8,9) methods and at the (9,11)
  method. W = 8 at (8,10); W = 9 and 10 at the two (8,11) methods; at (9,12), W = 10 (34 files) or 12 (17 files);
  at (9,13), W = 10 (10 files) or 11 (4 files). **Holds.**
- **Random 8-stage D(1) tableau** [X] (`misc_exact.py`, rational entries, c_8 = 1, b from D(1)). Three random
  tableaux all have r(3,3) = 8, so the r(3,3) = 7 drop of the (7,8) methods is not forced by D(1) and 8 stages.
  **Holds.** Also: random 7-stage D(1) tableaux give 7, 7, 7; random non-D(1) tableaux with 8 and 9 stages give 8;
  with 7 stages, one of three gave 6, probably an accidentally degenerate draw, which I did not investigate.

### (4) The curve with the classical profile at p = 5, 6

**Numerical solve** (`curve.py`). It uses the Schur complements of the stability block in every maximal block,
plus |beta| = 0.05. It runs scipy least squares, then Gauss-Newton at 150 digits, then an SVD of every Hankel
block. Logs: `logs/curve_p5.log`, `logs/curve_p6.log`.
- The solutions have beta([.]) = ±0.0489 or ±0.0497 and residual 1e-151.
- The classical profile is certified with a clear gap: the smallest kept singular value is at least 0.005 of the
  largest, and the largest dropped one is at most 1e-101 of it.
- The rank conditions have a single near-zero Jacobian singular value (1e-98 at p = 5 and 4e-66 at p = 6, the
  latter limited by 100-digit finite differences; the next singular value is about 1), so the local dimension is
  1 [N].
- At the solutions, max |gamma - e| on orders 3, 4, 5, 6 is 0.098, 0.147, 0.157, 0.148, and beta vanishes on
  orders 3 and 5.

This reproduces the NOTES [N].

**Closed form** [X] (`curve_theta.py`, `curve_exact.py`, `curve_rank_exact.py`). I fixed beta([.]) = th instead
of the norm, solved at th = 1/20, 1/10, 1/30 and -1/20, and recognized the values as rationals; they agree to
1e-150. That gives the curve
- beta([.]) = th;
- beta = 0 on order 3;
- beta on order 4 = (-th/120 + th^2/2, -th/60 - th^2, -th/40 - th^2/2, -th/20 - 3 th^2) on the trees of the words
  AAA, ACA, CAA, CCA (that is [[[.]]], [[.,.]], [., [.]], [., ., .]);
- beta = 0 on order 5.

With sympy, all 10 (p = 5) and 46 (p = 6) Schur-complement equations vanish identically in th, and
gamma([.,.]) - 1/3 = -2 th. So **for every th != 0 this beta is nonzero, gamma_beta != e, and gamma_beta has the
classical profile through p = 6** [X]. Direct exact ranks of all blocks at th = 1/20 and -3/7 confirm it without
the Schur formulation.

**p = 7** [X, for this branch]. I kept the curve on orders <= 5 and took beta on order 6 (16 values) as unknowns.
Holding order 5 at 0 is justified near the curve: with th fixed, the p = 6 solution is isolated [N]. The p = 7
equations have degrees 1 and 2 in these unknowns, and their 56 equations of degree <= 1 are **inconsistent over
Q(th)**. At th = 1/20, 3/7 and -2/11 the ranks are 16 for A and 17 for [A|b] (`logs/curve_exact.log`,
`logs/curve_p7_ranks.log`). So the curve does not continue to p = 7, except possibly at finitely many th
(th = 0 is one). I did not compute that finite set. This is consistent with the stalled p = 7 searches of the
NOTES, but it does not show that no other p = 7 branch exists.

## Not checked here

- The hand proofs of Section 5 (generalized growth lemma; "D(1) and D(2) as tableau identities force s >= p + 1").
- The Zariski tangent-space dimensions 4, 5, 7 of `classical_locus.py`.
- The quotes from Butcher and Sanz-Serna (1996), apart from the tall-tree invariance, which I tested
  computationally (test 6).

## Files (all in this folder)

- `cat.py`, `test_cat.py`: library and tests.
- `profiles_mod.py`, `run_mod.sh`, `summary_mod.py`: items (1) and (2), modular.
- `misc_exact.py`: tall-tree determinant, random D(1) tableaux, free coordinates.
- `stored_num.py`, `summary_stored.py`: item (3). Run as `python3 stored_num.py out.json <method files>`.
- `curve.py` (usage `p eps nstarts seed [dps]`), `curve_theta.py`, `curve_exact.py`, `curve_rank_exact.py`,
  `curve_p7_ranks.py`: item (4).
- `logs/`: all outputs quoted above.

Everything except `stored_num.py` over all files runs in under 30 s on the laptop. `stored_num.py` takes about 3 s
per p = 9 file.
