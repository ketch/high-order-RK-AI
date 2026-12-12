# Check A of `realization/effective_order/seff7_repeated/NOTES.md` (2026-12-12)

Independent checker A for the realization supervisor. Object: the search for an explicit 7-stage method of
effective order 7 with one prescribed pair of equal nodes c_i = c_j (101,698 starts, no candidate), its (8, 7)
positive controls, and the three short proofs of its Section 1. Workstation folder `rk_checks/seff7_repeated_a`
(the search's own folder `rk_seff7_rep` was only read).

Labels: [P] proved here (argument given), [X] exact computation, [N] numerical, [H] heuristic or judgment,
[Q] quoted (location given).

## 0. Verdict

**Holds, with three small corrections to the text (Section 5); no error in the code, the counts or the stored methods.**

| item | verdict |
|---|---|
| 1. the three [P] statements | all three hold [P]; rederived below with their assumptions stated |
| 2. formulation (`eo7r.jl`) | correct [N]: substitution keeps c_i = c_j exactly, mode d1 gives D(1), c_s = 1, sum b = 1; the 85 residual rows agree row by row with my own code (own trees, composition and gamma) to 1e-73 relative, at s = 7 for all 38 searched pair-modes and at s = 8 for the 10 stored controls |
| 3. counts | every number recounted from the raw logs and confirmed: 38,356 / 36,837 / 15,321 / 11,184, total 101,698, 76 runs, 0 candidates, no errors, no repeated or missing start indices; the control table and the per-pair table are right, apart from the minor items in Section 5 |
| 4. stored methods | all 10 stored methods, and all 128 refined control points on the workstation, have effective order 7 with 8 stages [N]. Own code at 150 digits, beta solved independently: max gamma(t)\|E(t)\| <= 7.8e-61 (10 stored: <= 2e-65). The prescribed nodes are equal, and the two stages differ (sd >= 1.2e-4) |
| 5. strength of conclusions | stated appropriately as a failed search with measured power. Corrections C1-C3 concern side observations only |

## Notation

As in the checked NOTES: alpha(t) = b^T Phi(t), e(t) = 1/gamma(t), beta = conjugating character with beta(.) = 0,
E(t) = (alpha.beta)(t) - (beta.e)(t), where a.b is the character of "a first, then b";
res = max over the 85 rooted trees with |t| <= 7 of gamma(t)|E(t)|. c = A1. D(1): b^T(A + C - I) = 0 (C = diag(c)).
sd = max over trees u with |u| <= 6 of |(A Phi)_i(u) - (A Phi)_j(u)| (difference of the B-series of stages i, j).
R(z) = stability function. tall_k = the tree with k vertices in one chain.

## 1. The three [P] statements

**Definition used.** Effective order p: there is a B-series character beta with (alpha.beta)(t) = (beta.e)(t) for
all |t| <= p. Three remarks on hidden assumptions:
- The order of composition does not matter: the other convention (beta.alpha = e.beta) is the same condition with
  beta replaced by its inverse.
- The normalization beta(.) = 0 is no restriction. With e_tau the exact flow over time tau, beta.e_tau also
  conjugates, since e and e_tau commute, and (beta.e_tau)(.) = beta(.) + tau.
- beta is determined by alpha: given the lower orders, the order-n equations are affine in beta on the trees of
  order n-1, with full column rank (used and confirmed in `mpcheck.py`). So for a real method beta is real, and
  nothing changes for complex coefficients.

c = A1 is the convention throughout (B-series of autonomous problems).

**Lemma (stability function) [P].** Effective order 7 with s = 7 explicit stages gives b^T A^6 1 = 1/7!. Proof: for
y' = Ly every elementary differential except F(tall_k) = L^k y vanishes (sigma(tall_k) = 1), and on tall trees the
composition is the Cauchy product. Restricted to such problems, the condition reads R(z) chi(z) = chi(z) e^z
mod z^8, with chi(z) = sum_k beta(tall_k) z^k and chi(0) = 1, so R(z) = e^z mod z^8. For an explicit 7-stage
method R(z) = 1 + sum_{k=1}^{7} b^T A^(k-1) 1 z^k, so b^T A^6 1 = 1/5040. Since A is strictly lower triangular,
b^T A^6 1 = b_7 a_76 a_65 a_54 a_43 a_32 a_21 (the only chain of length 6). Hence b_7 and all subdiagonal entries
are nonzero. This agrees with [Q: `lower7/NOTES.md` 1.1; Butcher and Sanz-Serna 1996, eq. (21), as quoted in
FINDINGS 171]. It holds over C as well.

**(a) (1, 2) is impossible [P].** c_2 = a_21 != 0 = c_1 by the lemma. Assumptions: s = 7 exactly, so that the
product above is the whole of b^T A^6 1; at s = 8 the lemma says nothing about a_21. No D(1) is needed.

**(b) Under D(1), (6, 7) and (1, 7) are impossible [P].** Column j of D(1) reads sum_k b_k a_kj = b_j (1 - c_j).
- Column 7: 0 = b_7 (1 - c_7), and b_7 != 0, so c_7 = 1. Then (1, 7) would need c_7 = c_1 = 0.
- Column 6: b_7 a_76 = b_6 (1 - c_6). With c_6 = c_7 = 1 this gives b_7 a_76 = 0, which contradicts the lemma.

Assumption: D(1) is **imposed**, not derived; effective order does not imply D(1) [Q: `../NOTES.md` Section 2, as
quoted in seff7_search NOTES 0]. So both pairs are excluded only in mode d1, and the NOTES say so: (6, 7) and
(1, 7) were searched in mode full only. The code agrees: `eo7r.jl` rejects rep=i,s in mode d1 unless
2 <= i <= s-2.

**(c) A (7, 7) solution with a repeated node cannot be reduced to fewer stages [P].** Suppose sd = 0 for i < j.
Merge stage j into stage i: a'_ki = a_ki + a_kj, b'_i = b_i + b_j, then delete stage j. By induction on |t|,
- Phi_i(t) = Phi_j(t) for |t| <= 7, since all children have order <= 6;
- (A'Phi')_k(u) = (A Phi)_k(u) for k != j and |u| <= 6.

So alpha' = alpha on all trees with |t| <= 7. The merged method is explicit: a_kj = 0 for k <= j, so only rows
k > j > i change, in column i. It has 6 stages, so b'^T A'^6 1 = 0, which contradicts the lemma.

The argument proves more than the NOTES state: **no** explicit method with <= 6 stages has effective order 7.
Hence any reduction that keeps alpha through order 7 and explicitness is impossible, not only this merge.
"Identical rows need a_(j,j-1) = 0" is also right: a_ik = 0 for k >= i, and j-1 >= i.

## 2. Formulation

**Code reading (`eo7r.jl`, identical bytes to the workstation copy) [P, by inspection].**
- Unknown counts: full 28 - 1 = 27, d1 21 - 1 - 1 = 19 at s = 7, as the code computes.
- Mode full: a_j1 is eliminated and recomputed as c_i - sum_{k>=2} a_jk. Row i is complete at that point, since
  i < j and in mode d1 j < s.
- Mode d1 with j < s: the same substitution is made before the D(1) back-substitution, which uses the new c_j.
- Mode d1 with j = s:
  - a_i1 is set so that c_i = 1;
  - w_k is back-substituted for k > i;
  - a_si = -sum_{i<k<s} w_k a_ki is exactly D(1) column i with c_i = 1 (w_s = 1);
  - a_s1 is set so that c_s = 1;
  - w_i is a free unknown, then back-substitution for k < i, and b = w / sum w.

  Normalizing by w_s = 1 is no restriction under D(1): b_s = 0 would force b = 0.
- The hinge row of the prescribed pair is set to 0. The log's gap excludes that pair; the log field "pair"
  prints the smaller index first. The candidate test uses only the 85 E rows.
- `refrep.jl` refines in mode full with the substitution kept, no D(1), no hinge. A point counts as genuine if its
  last residual is < 1e-60, and the tables also require the quadratic-step flag.

**Tests (own code).** `mpcheck.py` is written from scratch: trees by leaf addition (1, 1, 2, 4, 9, 20, 48 per
order), own ordered-subtree enumeration and composition, own gamma, beta solved by least squares order by order.
- The composition convention is tested against a hand computation [N, exact arithmetic at 150 digits]: "exact flow,
  then Euler" gives 4/3 on [., .], while the other ordering gives 7/3. Also e.e = flow over 2h to 5e-150.
- **Row-by-row comparison with `eo7r.jl`** (`cmp_eo7r.jl` / `gen_s7.jl` write eo7r.jl's 85 rows; `cmp_rows.py`
  compares them):
  - (i) s = 7, all 38 searched pair-modes, real and complex (76 random points, rows up to 1e4): max |row - own
    gamma E| <= 1.5e-73, gamma of every row equal to my own, the row trees equal to the 85 trees. Substitution:
    |c_i - c_j| <= 2e-77, A strictly lower. In mode d1: D(1) defect <= 9e-77, |sum b - 1| <= 1e-76,
    |c_7 - 1| <= 2e-77. The zfromtab/tableau round trip holds to 9e-78 [N].
  - (ii) s = 8, the 10 stored controls in modes full and d1, perturbed by 1e-3 in the unknowns (rows up to 1.8):
    agreement to 1.8e-75 [N]. The C38d1 file covers the j = s branch.
  - The tables `s7p7.json` and `s8p7.json` differ only in the field s.
- **Positive control:** at the stored methods, tableau(zfromtab(A, b)) reproduces (A, b) to 0 (full) or <= 8e-67 (d1,
  where b is recomputed from D(1); the size of the method's own D(1) defect); the eo7r.jl residual is 1e-76..2e-65
  in BigFloat and 6e-16..1.1e-13 in Float64 [N].
- **Negative control:** a_(j,j-1) changed by 1e-10 gives residual 1.6e-10..1.6e-9 in both modes [N]. In my own code,
  a_32 + 1e-10 gives 4e-10..2e-9, and a_85 + 1e-20 (C38d1) gives 3e-20 [N].

So the residual covers exactly the effective-order-7 conditions: all 85 trees, beta as joint unknowns on the 36
trees of order 2..6, rows scaled by gamma(t). Modes d1 and full mean what NOTES Section 0/2 say [N].

## 3. Counts

`recount.py` is my own parser of the 84 raw logs `rk_seff7_rep/runs/*.log`; output in `logs/recount.txt`.
- Every log has one header, start indices 1..N without gaps or repeats, no "error" lines, and candidate counts equal
  to the ok flags and to the `.sol` line counts. Every queue ended with rc=0. The 84 seeds are distinct, and the
  settings are identical except rep/mode/cplx/tmax (1800 controls, 2100 real, 2400 complex) [X, as counts].
- (7, 7): 76 runs, all four category totals (real d1, real full, complex d1, complex full) and the total 101,698
  match the NOTES, with 0 candidates. Runs per pair: 4, except (1,7) and (6,7), which have 2 (full only).
- The NOTES give 20 full pairs and 18 d1 pairs; the logs agree.
- Per-pair table: every best residual, gap and pooled start count matches.
- Other numbers of NOTES 4 that are confirmed:
  - 1,522 end points with res < 1e-6; closest other pair (1,2) 1,128, (6,7) 247, (2,4) 62, (1,4) 42;
  - 29,858 filtered end points, best 9.45e-8 (Y34f, gap 1.19e-3, pair (1,2));
  - best with gap >= 3e-3: 2.65e-7 (Y34f, gap 4.69e-3);
  - best overall: 5.40e-8 (Y45f) and 5.69e-8 (Y34f).
- Control table: starts, candidates, refined, genuine (with the quadratic flag), classical orders and min sd all
  confirmed from the raw logs and refinement outputs. Exception: X23f min sd is 1.5e-3, not 1.6e-3 (C3).
  Rates: 41/1153 = 3.6%, 20/1134 = 1.8%, 16/1135 = 1.4%, 6/1118 = 0.54%, 7/1145 = 0.61%, 22/529 = 4.2%
  (388/529 x 22/30 = 54%), 16/359 = 4.5% (123/359 x 16/30 = 18%).
- Expected counts [H] all recomputed:
  - 62, 27, 81, 48, 30, 47 for the single-run rows;
  - the four D(1) runs with c_i = c_7 = 1 have 8,846 starts;
  - pooled controls: 70/4551 = 1.54%, giving 590;
  - real full runs except (6,7): 35,079 starts, giving 619.

## 4. Stored control methods (own 150-digit check)

`mpcheck.py`, outputs in `logs/mpcheck_controls.txt` (the 10 stored files) and `logs/mpcheck_all_rref.txt`
(all 129 `.rref` files on the workstation: the 128 controls plus K3_line42).

For the 10 stored methods [N]:
- 8 stages; residual with my own beta 8e-77 .. 2e-65, and with the stored beta 1e-76 .. 2e-65;
- |own beta - stored beta| <= 4e-68, at the level of each method's residual (so the stored beta uses the same
  convention);
- |7! b^T A^6 1 - 1| <= 5e-66;
- prescribed nodes equal: |c_i - c_j| <= 6.5e-76 (C67d1 line 18; the others <= 1e-77);
- other gaps >= 1.15e-3;
- the two stages differ: sd = 5.7e-3 .. 1.76, and rd >= 2.1e-2;
- D(1) holds to <= 3e-74, also for the C23f and X23f files found in mode full;
- the complex files are genuinely complex (max |Im| 0.65 .. 9.7).

For all 128 controls [N]:
- residual (own beta) <= 7.8e-61; |c_i - c_j| <= 6.5e-76; other gaps >= 1.0e-3; rd >= 2.7e-3; sd >= 1.2e-4;
  D(1) defect <= 6.1e-60;
- classical orders 3 or 4, with exactly the counts of the NOTES table;
- complex controls: max |Im| >= 0.42.

**Other reductions.** I also checked that no other reduction applies [N]: min |a_(k+1,k)| >= 4.4e-5 and
|b_8| >= 1.7e-3 over the 128 controls. So every stage feeds the output through the subdiagonal chain, and no stage
can be dropped. Other pairs of stages cannot be merged, since their nodes differ by >= 1e-3 and equal stage B-series
need equal nodes. Hence "none reducible to a (7, 7) method" holds for these kinds of reduction as well, not only for
the merge of the prescribed pair.

Observation [N]: in 5 of the 7 C67d1 points the stages 6 and 7 also agree at order 2
(sum_k a_6k c_k = sum_k a_7k c_k to < 1e-50) and first differ at order 3. This is harmless: sd >= 1.2e-4.

## 5. Strength of the conclusions; corrections

The main statements are worded appropriately:
- "no candidate in 101,698 starts" [N];
- "a search with measured power, not a proof" (NOTES 6);
- the expected counts are [H], with the optimistic premise (positive-dimensional (8, 7) sets vs probably isolated
  (7, 7) points) and the inexact pair mapping both stated;
- the (6, 7) and (s-1, s) pairs are stated to have no working control.

The scope is given in NOTES 2: one prescribed pair, other gaps >= 1e-3, max|A,b| <= 100, 2000 LM iterations,
uniform starts. **Suggestion:** repeat it in the status line at the top, e.g. "within: one prescribed pair c_i = c_j,
all other node gaps >= 1e-3, max|A,b| <= 100", as seff7_search does in its Section 0. The 3/N bound assumes
independent starts with a fixed success probability [H].

Corrections (all in side observations; none changes a result):
- **C1 (NOTES 4, first observation).** "the best end points lie away from the barrier (gap 0.02-0.23) with max|A,b|
  at the cap R = 100" is wrong in two ways.
  - The gaps of the eight best points at (1,3) and (2,3) range over 7.6e-3 (S23d) .. 0.225.
  - The two best of all, Y13f (3.35e-5) and Y23f (1.24e-4), have max|A,b| = 0.37 and 0.64, far below the cap, and
    imaginary parts 0.35 and 0.51. They are genuinely complex.

  The cap holds for S13d, S13f, S23d, S23f, Y13d and Y23d.
  Fix: "lie away from the barrier (gap 7.6e-3 .. 0.23); in modes d1 and real full, max|A,b| is at the cap R = 100;
  the best of all, in complex full mode (Y13f 3.35e-5, Y23f 1.24e-4), are complex points with max|A,b| below 1."
- **C2 (same paragraph).** "The best complex end points there are real to about 5e-8 and coincide with the best
  real ones" holds only for Y13d (imAb 4.8e-8; equal to S13d, 1.579e-4).
  - Y23d's best (1.94e-4, imAb 3.8e-7, gap 0.106) is not S23d's best (4.21e-4, gap 7.6e-3).
  - Y13f and Y23f are complex (C1).
  - "stall early (about 1 s per start)": Y13d 1.07 s, Y23d 1.23 s, Y13f 1.74 s, Y23f 2.23 s per start, against
    2.5-6.3 s for the other complex runs except Y27d (1.95 s).

  Fix: restrict the sentence to the d1 runs Y13d and Y23d. Say that Y13d's best is real to 5e-8 and coincides with
  S13d's, and that Y23d's best is real to 4e-7.
- **C3 (NOTES 3, trivial).**
  - "|c_i - c_j| <= 1e-76" should be <= 6.5e-76 (C67d1 line 18, coefficients near 100, 256-bit values).
  - X23f "min sd 1.6e-3" should be 1.5e-3 (line 54: 1.515e-3).

## 6. Files and reproduction

This folder:
- `recount.py`: own log parser. Run on the workstation: `python3 recount.py <rk_seff7_rep>/runs`.
- `mpcheck.py`: own 150-digit effective-order check. Usage: `python3 mpcheck.py FILE ...`, or with
  `--perturb I J EPS` for the negative control.
- `cmp_eo7r.jl`, `gen_s7.jl`: drive eo7r.jl. Usage: `julia --project=<env> cmp_eo7r.jl <dir of eo7r.jl> TABS FILE
  i j PREFIX` and `julia gen_s7.jl <dir> s7p7.json`.
- `cmp_rows.py`: row-by-row comparison of eo7r.jl's rows with `mpcheck.py`.
- `djcheck.py`: subdiagonal and b_s screen.
- `run_ws.sh`: the workstation driver.

`logs/`:
- `recount.txt`;
- `mpcheck_controls.txt` (10 stored methods), `mpcheck_negative.txt`, `mpcheck_all_rref.txt` (129 files);
- `cmp_eo7r.txt` (s = 8 substitution, controls and row comparison);
- `gen_s7.txt` (s = 7, all 76 pair-mode-field cases).

Run time: all checks together took under 15 CPU minutes; peak memory under 1 GB.
