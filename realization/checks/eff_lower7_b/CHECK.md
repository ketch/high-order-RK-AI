# Check of `realization/effective_order/lower7/NOTES.md` (checker B, 2026-12-11)

**Verdict: holds with corrections.** The notes claim no proof of S_eff(7) >= 8, and that is right. The
structural facts of 1.1, 1.2 and 1.4 hold. The definitions of the systems in 2.1 hold. All nine `.ms` inputs equal
my own independent formulation, and the laptop msolve results reproduce. One substantive statement is wrong: the
[H] count in 1.3 (and in the Summary) that "32 of the 49 conditions through order 7 are linear in log alpha". There
are 32 abelian invariants, but **41** of the 49 conditions are linear in log alpha; only 8 are nonlinear
(correction 1). The status paragraph at the top also needs a fix: the `elim_s7_p7.ms` run was killed by the OOM
killer too (correction 2). The "expected" column of the table in 2.3 states the logic backwards (correction 3).

I worked independently of checker A and did not read A's files. Everything below was computed with my own code in
this folder. It imports nothing from `lower7/`, apart from the tree *ordering* used to label the z variables of
the beta-kept files (`compare_sys_b.py`).

## A. Facts derived from the definitions before reading the notes

The setting is an explicit 7-stage method of effective order 7, with alpha*beta = beta*e on trees of order <= 7 and
beta(.) = 0:
- Order 1 gives b^T 1 = 1, and order 2 gives b^T c = 1/2 (beta([.]) cancels). At order 3, beta([.]) is free: one
  condition, b^T A c = 1/6, and b^T c^2 = 1/3 - 2 beta([.]). After beta is eliminated, T_n - T_(n-1) conditions
  remain at order n >= 3, so 1, 1, 1, 2, 5, 11, 28 = 49 through order 7.
- On tall trees the conjugation terms cancel order by order. E(tall_n) - (alpha - e)(tall_n) equals
  sum_k (alpha - e)(tall_k) beta(tall_(n-k)), by the k <-> n-k symmetry of the remaining sum. So effective order 7
  forces b^T A^(k-1) 1 = 1/k! for k = 1..7, i.e. R(z) = sum_(k<=7) z^k/k!. The z^7 coefficient
  b_7 a_76 a_65 a_54 a_43 a_32 c_2 = 1/5040 makes all of these factors nonzero.
- Under D(1), column 7 of b^T (A + C - I) is b_7 (c_7 - 1) (column 7 of A is zero), so c_7 = 1.

This is exactly 1.1 of the notes. **1.1 holds [P].** The same argument shows that the 7 stability equations lie in
the ideal of the beta-eliminated system (by induction on n), as Section 3, item 2 of the notes asserts.

## B. Point-by-point

1. **1.1** holds (Section A).
2. **1.2** holds. I read Butcher (2016), Theorem 324B, in `literature/`. Its proof uses b^T A^(p-4) X and
   b^T A^(p-5) X, i.e. trees Gamma^(p-4)(u) and Gamma^(p-5)(u) of orders p-2..p, and the support of b^T A^(p-k) on the
   first k stages, as stated. Label: the step for p = 6 rests on the (6, 6) methods, which are [N], so "[P]" should
   read "[P, N]" (minor).
3. **1.3: the count of abelian invariants holds; the count of linear conditions does not.** See correction 1.
4. **1.4** holds as an [H] count: 49 = T_7 + 1 conditions on 28 entries, 42 on 21 after the stability function;
   85 conditions and 45 entries for classical (7, 9); local dimension 1-2 at (7, 8) as in `../NOTES.md` Section 2.
5. **2.1 system definitions** hold. The counts are 27 unknowns (6 c, 15 a_ij with j >= 2, b_2..b_7), 48 equations,
   and 7 D(1) equations, giving 55. Beta-kept: 28 + 36 = 64 unknowns and 85 + 7 = 92 equations. The pivot structure
   holds [X] (`pivot_b.py`, `pivot_b.log`, n = 3..8): ordered by decreasing root degree of u, the row u o . has its
   off-diagonal entries only at trees of larger root degree, and its diagonal is 1 + (number of leaf children of
   the root of u). I also solve for beta by general Gaussian elimination, which does not rely on this structure.
6. **The `.ms` files are correct [X mod P].** This is the main computational check.
   - `effb.py` is my own implementation from the definitions. It has its own tree generation, its own cuts (as
     antichains of vertices), the product "chi first", and a general elimination of beta or g.
   - Tests of `effb.py` (`test_basic.py`, `test_basic.log`): tree counts T_n = 1, 1, 2, 4, 9, 20, 48, 115; e*e = e^2 on
     all trees of order <= 7; at Butcher's 1969 (5, 5) method all residuals vanish exactly for p = 5 and 9 of 11 are
     nonzero at order 6, in both forms. The eliminated beta on order 4 is 1/960, 1/480, -1/960, -1/480, as in
     `../NOTES.md`.
   - At stored methods, 60 digits (`test_methods_b.py`, `test_methods_b.log`): both the beta form and the g-form of
     `../NOTES2.md` 3.1 vanish to between 1e-59 and 1e-61 at four (6, 6) methods (p = 6), the three (7, 8) methods
     (p = 7, 49 residuals) and four linear (7, 7) methods (caterpillars, 33 residuals). With a_(s,2) perturbed by
     1e-3 the residuals are between 2e-5 and 3e-2.
   - Comparison with the files (`compare_ms_b.py`, `compare_ms_b.log`): at 2 random points mod P per file, the
     multiset of the file's equation values equals the multiset of my residuals, plus the D(1) components for d1.
     This holds for all six beta-eliminated files: `elim_s5_p6`, `elim_s6_p6`, `elim_s7_p7_lin`, `elim_s7_p7`,
     `elim_s7_p7_d1`, and `elim_s7_p7_d1_P65521` (P = 65521). The same comparison holds for the three beta-kept
     files `sys_s4_p5`, `sys_s5_p6` and `sys_s7_p7_d1` (`compare_sys_b.py`, `compare_sys_b.log`). Negative controls
     (`neg_test.py`, `neg_test.log`) give "not equal" for a wrong pairing: the d1 file without D(1), the general
     file as linear, and (6, 6) as (6, 5).
   - All coefficients lie in [0, P). There are no minus signs or parentheses, and P = 2147483629 < 2^31, so the
     msolve input caveats of CLAUDE.md do not apply.
7. **2.2 laptop msolve results reproduce.** Laptop msolve (Homebrew build) gives `[1]` for `sys_s4_p5.ms`,
   `sys_s5_p6.ms` and `elim_s5_p6.ms`, each in under 0.1 s (`rerun_out_*.txt`, `rerun_time_*.txt`). The item's own
   tests `test_gen.py` and `test_elim.py` pass when rerun (0 nonzero at p = 5, 0 beta mismatches).
8. **2.3 sizes** agree with the `.genlog` files (up to 7270 terms, 4.1 MB). I did not rerun the laptop runs that hit
   the 2.8 GB cap.
9. **Positive control (my addition).** Generated by the item's own `gen_elim.py`: (5, 5) beta-eliminated (14
   unknowns, 9 equations, so every component has dimension >= 5, and the system mod P contains Butcher's method).
   I added 5 random affine slices mod P (`add_slices.py`). msolve `-g 1` on the workstation (core 28, 8 GB cap):
   **no result**. The OOM killer stopped it at its 8 GB cap after 88 min of CPU time (systemd journal, 10:54
   +03), and the output file is empty. So even the smallest feasible case, after slicing to finitely many points,
   is out of reach of msolve `-g 1` in this formulation at 8 GB. This supports the notes' advice (and that of
   `FUTURE_TASKS.md`) to reformulate before rerunning the (7, 7) systems with more memory. Under CLAUDE.md the
   control belongs on the rerun list: (5, 5) beta-eliminated with 5 random slices, 8 GB, 88 min.

## C. Corrections

**1. Section 1.3 and the Summary: 41 of the 49 conditions through order 7 are linear in log alpha, not 32
[X mod P and over Q; N at stored methods].** Notation: g = Lie algebra of the Butcher group (functions on trees,
graded by order). X = log alpha. "." also denotes log e (the one-vertex tree). Effective order 7 means
X = exp(ad B)(.) through degree 7, with B in g of degree >= 2.

The linear conditions on X that effective order imposes are exactly the linear functionals that are constant on
this orbit, i.e. the annihilator of span{exp(ad B)(.) - (.)}. The abelian invariants (annihilator of [g, g]) are only
a subspace of it.

`lie_b.py` and `orbit_b.py` (logs `lie_b.log`, `orbit_b.log`) give the following. The bracket satisfies the Jacobi
identity on random elements. Through degree 7, dim [g, g]_n = 0, 0, 1, 2, 6, 12, 32, so the abelianization has
dimensions d_n = 1, 1, 1, 2, 3, 8, 16, sum 32. This agrees with 1 - 1/sum T_(n+1) x^n, so the notes' generator count
is now [X] through degree 7 and does not depend on the quoted freeness. But the orbit spans only 0, 0, 1, 2, 5, 10,
26 dimensions per degree, 44 in total. The stacked rank is 44, the same from 120 random B mod P and from 70 random
integer B over Q.

So 85 - 44 = **41** independent linear functionals of X are constant on the orbit:

| order n | conditions | linear in log alpha | abelian among them | nonlinear in log alpha |
|---|---|---|---|---|
| 1 | 1 | 1 | 1 | 0 |
| 2 | 1 | 1 | 1 | 0 |
| 3 | 1 | 1 | 1 | 0 |
| 4 | 2 | 2 | 2 | 0 |
| 5 | 5 | 4 | 3 | 1 |
| 6 | 11 | 10 | 8 | 1 |
| 7 | 28 | 22 | 16 | 6 |
| total | 49 | 41 | 32 | 8 |

Reason, at degree 5: the orbit reaches [B_4, .] (4 dimensions) and [B_2, [B_2, .]] (1 dimension). It does not reach
[[.], y] for y in g_3 outside ad_.(g_2), which [g, g]_5 contains. The extra 9 functionals are therefore not class
functions of the whole group. They are constant only on the conjugacy class of e, because log e = . is a single
generator.

Numerical confirmation: I computed log alpha with my own code (sum over monotone labelings; log e = . to 1e-55).
All 41 functionals hold at the three (7, 8) methods (largest defect 9.2e-57 at degree 7), at four (6, 6) methods
through degree 6, and at Butcher's method through degree 5. They fail when a coefficient is perturbed by 1e-3, and
they fail at the next degree for the (6, 6) and (5, 5) methods. This also does item 4 of Section 3 of the notes
("not done" there).

Suggested wording: "32 of the conditions are abelian invariants (linear in log alpha and constant on every
conjugacy class). In all, 41 of the 49 are linear in log alpha (1, 1, 1, 2, 4, 10, 22 at orders 1..7). Only 8 are
nonlinear (1, 1, 6 at orders 5, 6, 7)." The sentence "at orders 5, 6, 7 there are 2, 3, 12 non-abelian conditions"
is a correct count of non-abelian conditions, but 1, 2, 6 of these are still linear in log alpha. The [H] remark
"a proof might use the abelian invariants only (32 conditions, linear in log alpha)" should read 41 linear
conditions.

**2. Status paragraph at the top: `elim_s7_p7.ms` was also OOM-killed [checked in the systemd user journal on the
workstation].** All four scopes in the workstation folder `rk_eff7` end with "A process of this unit has been
killed by the OOM killer ... Failed with result 'oom-kill'":

| run | memory cap | ended |
|---|---|---|
| `elim_s7_p7_d1` | 32 GB | 04:14:12, after 9 min |
| `elim_s6_p6` | 16 GB | 04:18:29, after 14 min |
| `elim_s7_p7_lin` | 16 GB | 04:21:53, after 17 min |
| `elim_s7_p7` | 32 GB | 04:44:12, after 2353 s, 39 min CPU |

The caps are from `SUPERVISOR_STATE.md` and the folder's `run.sh`. The exit status 143 in all four logs is
systemd stopping the scope after the kill. It is not a separate cause. "ended with exit status 143 ... without
output" should read "killed by the OOM killer at its 32 GB cap after 39 min". The `FUTURE_TASKS.md` rerun table
lists only `elim_s7_p7_d1` and `elim_s6_p6`. Under CLAUDE.md, `elim_s7_p7` (32 GB, 39 min) and `elim_s7_p7_lin`
(16 GB, 17 min) belong there too.

**3. Section 2.3, table, column "expected".** "[1] if no D(1) method exists" and "[1] if S_eff(7) >= 8" reverse the
implication. A result of [1] modulo P would show that the system has no solution over the algebraic closure of
GF(P). If no real method exists, the system can still have complex solutions, or solutions modulo P, so a basis
other than [1] would not refute S_eff(7) >= 8. Suggested: "[1] would show, modulo P, that no D(1) method exists;
any other basis leaves the question open".

**4. Minor: labels.** In 1.2, "[P]" should be "[P, N]" (correction in B.2). In the Summary and 1.3, the generator
count can be relabeled [X] through order 7 (this check). Item 4 of Section 3 is done here.

## D. What to commit

The folder holds 15 MB, of which 14.9 MB are the nine `.ms` files. I regenerated them on the workstation with the
item's generators (sympy 1.12; the laptop files were presumably made with the laptop's sympy 1.14).
**All are byte-identical**. Each took at most 8 s and 240 MB (MD5):

| file | time | MD5 |
|---|---|---|
| `elim_s7_p7_d1.ms` | 7.9 s | b490331a69be643e446f5a9c963b1dee |
| `elim_s7_p7.ms` | 7.9 s | 12a9cce41d09060e4b93738b45d64c36 |
| `elim_s7_p7_lin.ms` | 4.4 s | 43fed651d430d842089f0fe357d65665 |
| `elim_s7_p7_d1_P65521.ms` | 7.9 s | f09c05a627ffaa5495193f750787a074 |
| `elim_s6_p6.ms` | 0.5 s | 210444cb42852af09bc7ab65ada67b16 |
| `sys_s7_p7_d1.ms` | 1.2 s | ba4f6e02106577641f349f72e71aa555 |

The workstation copies in `rk_eff7` have the same MD5. The small inputs `elim_s5_p6.ms`, `sys_s4_p5.ms` and
`sys_s5_p6.ms` (MD5 4756c2f0d339ba86c3f2423f4fa7bc9d, 31078255757cd1d1b52111c6025559ee,
a3b6317c7600db0ecc3f3a94e26deec5) are generated in under a second.

- **Commit** (about 40 KB): `NOTES.md` (after the corrections), `gen_ms.py`, `gen_elim.py`, `test_gen.py`,
  `test_elim.py`, `run_capped.py`, `cal.sh`, `cal2.sh`, the six `*.genlog` files, and the three `out_*.txt` msolve
  outputs.
- **Do not commit** the nine `*.ms` files. They are regenerated in seconds by `python3 gen_elim.py s p [d1] [lin]
  [P=...]` and `python3 gen_ms.py s p [d1]`. They need `../trees.py`, which is committed, and sympy. The MD5 sums
  above could be added to the notes so that a regenerated file can be checked.
- From this folder, commit `CHECK.md` and the scripts and logs: `effb.py`, `test_basic.py`, `test_methods_b.py`,
  `compare_ms_b.py`, `compare_sys_b.py`, `neg_test.py`, `pivot_b.py`, `lie_b.py`, `orbit_b.py`, `extra5_b.py`,
  `add_slices.py`, `*.log`, `rerun_*.txt` (all small).

## E. Files (this folder)

- `effb.py`: own trees, cuts, characters, and elimination of beta or g.
- `test_basic.py`, `test_methods_b.py`: tests of `effb.py`.
- `compare_ms_b.py`, `compare_sys_b.py`, `neg_test.py`: comparison with the `.ms` files.
- `pivot_b.py`: pivot structure of 2.1.
- `lie_b.py`, `orbit_b.py`, `extra5_b.py`: correction 1.
- `add_slices.py`: positive control.
- Logs `*.log`, and the laptop msolve reruns `rerun_out_*.txt` and `rerun_time_*.txt`.

Workstation folder of this check: `rk_chk_lower7_b` (`regen/lower7/regen_times.txt`, `log_elim_s5_p5_sl5.txt`, and
`pids.txt`).
