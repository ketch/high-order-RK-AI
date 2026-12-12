# Notes of check B: ChatGPT's exact tableaux near the archived order-28/88, 31/107 and 32/115 methods (2026-12-12)

Checker B (independent numerics), reporting to the realization supervisor. Verdicts and corrections: `CHECK.md`.
Labels: [X] exact computation (on the decimal strings), [N] numerical, [I] ball arithmetic (Arb), [Q] quoted, [H] heuristic.
No code in `cgpt/` was run or imported; `cgpt/certify-records-28-32/README.md` and the file headers were read for the claims only.

## Notation

p: claimed order; s: number of stages; A, b: the tableau, c = A1. For a rooted tree t with children u_1..u_m:
Phi(t) = prod_i (A Phi(u_i)) (entrywise; Phi(single vertex) = 1), gamma(t) = |t| prod_i gamma(u_i). Normalized defect
d(t) = gamma(t) b.Phi(t) - 1; order p holds iff d(t) = 0 for all t with |t| <= p. Bush tree of order p+1:
d = (p+1) b.c^p - 1 (componentwise power), the README's "next bush".
"new": the 150-digit exports in `search/solutions/`: `s88_p28_exactb28w_1.txt` (id b28w_1),
`s107_p31_exactj31P_94.txt` (j31P_94), `s115_p32_exactZ32s_120.txt` (Z32s_120), `s115_p32_exactZ32s_231.txt` (Z32s_231).
"old" (archived numerical tableaux): `realization/moderate/explicit13/methods/erk28_88_a.txt` (removed 2026-12-12; kept copy `search/solutions/s88_p28_exactb28w_1.txt`; see realization/cleanup/METHODS.md) (FINDINGS 156; 80 digits;
header names `b28w_1.json`), `realization/moderate/explicit13/methods/erk31_107_a.txt` (removed 2026-12-12; kept copy `search/solutions/s107_p31_exactj31P_94.txt`; see realization/cleanup/METHODS.md) (FINDINGS 162; 110 digits; header
`z94_0.json`, the README calls the root "j31P, line 94"), `search/solutions/s115_p32_exactZ32s_120.txt` and
`erk32_115_Z32s_231d.txt` (removed 2026-12-12; kept copy `search/solutions/s115_p32_exactZ32s_231.txt`; see realization/cleanup/METHODS.md) (FINDINGS 193; 110 digits). The md5 sums of the copies run on the workstation equal those of the
repository files.

## Programs (this folder)

- `compare_archive.py` (laptop, 1 s, run from the repository root): entrywise comparison new vs old in exact decimal
  arithmetic (500 digits), structure, supports above thresholds, signs, nodes, unused stages, sum(b) - 1, a_21, and the
  distance between the two order-32 exports. Log: `logs/compare_archive.log`.
- `own_trees.jl`: copy (unchanged) of `realization/checks/cgpt_exact33_34_b/own_trees.jl`, a checker's own program:
  Nemo/Arb balls at 1000 bits; all rooted trees through order NEX (counts asserted against OEIS A000081) and NSAMP
  uniformly random trees (Nijenhuis-Wilf RANRUT) plus bush and tall tree at every order 1..p+1; optional RELERR turns each
  listed entry x (listed zeros included) into the ball x +/- RELERR max(1,|x|).
- `forest_random.py`, `series_test_own.py`: copies of `realization/checks/tools/` (unchanged). `series_test_dps200_sys456.py`:
  the earlier checker's 200-digit variant of `series_test_own.py` (only changes: mp.dps 200, systems 4, 5, 6).
- `make_perturbed.py` (one entry + 1e-60, exact decimal arithmetic), `setup_ws.sh` (makes the negative controls),
  `runqueue.sh`, `launch.sh`, `queues/` (job lists), `summarize.py` (tables from `logs/`; output `logs/summary.txt`), `rk4.txt`.

Workstation runs: 16 GB resident cap each (systemd-run scope), single-threaded, 2026-12-12
07:05-07:21, folder `~/rk_chk_cgpt2832_b` (PIDs in its `pids.txt`). 41 jobs, all exited 0. Peak resident memory 4.7 GB
(own_trees through order 15). No job is still running.

Reproduce: copy the four new and four old files to `tab/new_<id>.txt`, `tab/old_<id>.txt` (and `rk4.txt` to `tab/`), the
programs to `code/`, the queues to `queues/`; run `code/setup_ws.sh`, then `launch.sh CORE queues/qCORE.txt` for the three
queues; copy `logs/` here and run `python3 summarize.py`.

## Results

### Structure and comparison with the archive [X on the decimal strings]

| id | s | explicit | max abs(new-old)/max(1,abs(old)) | README bound | entries abs >= 1e-40: same positions, signs | max abs(c_new - c_old) | sum(b)-1 new / old |
|---|---|---|---|---|---|---|---|
| b28w_1 | 88 | yes | 6.17e-68 at a(52,19) | < 1e-67 | yes (3487), no sign change | 2.6e-65 | 2.2e-141 / 2.4e-72 |
| j31P_94 | 107 | yes | 2.15e-67 at a(89,12) | < 1e-66 | yes (5159), no sign change | 2.7e-68 | 2.2e-142 / -9.1e-85 |
| Z32s_120 | 115 | yes | 2.01e-59 at a(114,63) | < 1e-58 | yes (5584), no sign change | 2.6e-63 | 1.7e-142 / 1.3e-85 |
| Z32s_231 | 115 | yes | 4.97e-46 at a(100,74) | < 1e-45 | yes (5584), no sign change | 3.2e-50 | -3.4e-141 / 3.2e-88 |

- New files list every strictly lower a_ij and every b_i (3828 + 88, 5671 + 107, 6555 + 115 lines); nothing on or above the
  diagonal; row 1 empty; no stage is unused (also with entries below 1e-100 set to zero). Max abs(a) = 1.26e15, 1.87e38,
  4.95e26, 6.40e27; max abs(b) = 2.83e9, 7.51e8, 2.62e8, 1.84e9. 150 significant digits in every nonzero entry. The archive
  lists only some zeros (3522, 5219, 5663, 5665 lines); every archived position is listed in the new file.
- Stage order: the same (the nodes agree to the differences above; c_s = 1). Nodes are not sorted in either file.
- Supports differ only in tiny entries: archive nonzero / new zero: 0, 14 (abs <= 1.1e-93), 26 (<= 1.2e-100), 27 (<= 3.1e-103);
  new nonzero / archive zero or unlisted: 12 (<= 7.9e-159), 5 (<= 2.5e-243), 99 (<= 1.6e-146), 98 (<= 4.0e-148).
  The same positions and signs also hold above 1e-20.
- New nonzero entries below 1e-100 (probably exact zeros printed from enclosures [H]): a 12, 5, 99, 99; b 29 (stages 8-37
  except 26; abs <= 2.3e-143), 35 (among stages 9-48; largest 6.2e-101), 40 and 38 (among stages 15-55; largest 3.2e-101,
  1.2e-101). Full lists: `logs/compare_archive.log`.
- The two order-32 exports are different tableaux: a_21 = 0.082735520935 and 0.089477530423; the sorted node lists differ by
  up to 0.45 and the sorted weight lists by up to 1.6e9, so they differ also up to a permutation of stages (for the exact
  tableaux too, given the stated errors 1e-88).

### Order conditions on the stored decimals [N; own-program numbers are ball enclosures, I]

| id | own: all trees 1..15 max abs d | own: random 1..p max abs d | own p+1 min abs d | bush d at p+1 (own, Arb) | README bush | forest 1..p / p+1 | series 200 digits 1..p / p+1 (min) |
|---|---|---|---|---|---|---|---|
| b28w_1 | 8.4e-136 | 1.4e-127 | 6.9e-14 | -1.070456804152e-12 | -1.07045680415e-12 | 3.4e-134 / 2.3 | 3.8e-135 / 0.22 |
| j31P_94 | 4.8e-117 | 6.6e-89 | 1.3e-11 | 7.070773728717e-11 | +7.07077372872e-11 | 4.3e-107 / 3.6e-9 | 1.2e-94 / 2.1e9 |
| Z32s_120 | 1.2e-116 | 6.0e-98 | 5.5e-14 | 1.607549868939e-13 | +1.60754986894e-13 | 3.9e-118 / 8.3e-16 | 2.8e-101 / 12 |
| Z32s_231 | 1.7e-119 | 1.7e-95 | 3.0e-15 | -1.437467046467e-14 | -1.43746704647e-14 | 6.3e-113 / 8.3e-15 | 9.8e-104 / 0.46 |

own: 1000 bits, all 87,811 trees of order 15 (and all lower orders), 200 random trees (seed 20261215; 202 distinct trees at
every order >= 13) plus bush and tall tree at every order 1..p+1; ball radii <= 5e-224, so the values are the defects of the
decimals. forest_random.py: seed 271828 (new), 200 digits, its own scaling (defect divided by the largest term). Series:
systems 4-6, relative errors of the Taylor coefficients; at order p+1 the relative error is 0.2 or larger, i.e. the order
fails. Every tested tree of order p+1 fails in every file (own min abs d >= 3.0e-15). The bush values agree with the
README's to all 12 printed digits.

### Archived tableaux, same programs [N, I]

| id | own: all trees 1..13 | own: random 1..p | own p+1 min | bush p+1 | forest 1..p / p+1 | series 200 1..p |
|---|---|---|---|---|---|---|
| b28w_1 | 7.8e-67 | 8.7e-58 | 6.9e-14 | -1.070456804152e-12 | 3.0e-64 / 2.3 | 2.2e-65 |
| j31P_94 | 3.4e-77 | 7.4e-48 | 1.3e-11 | 7.070773728717e-11 | 5.9e-67 / 3.6e-9 | 1.6e-54 |
| Z32s_120 | 4.0e-76 | 2.8e-57 | 5.5e-14 | 1.607549868939e-13 | 7.6e-80 / 8.3e-16 | 1.3e-60 |
| Z32s_231 | 7.6e-80 | 6.0e-57 | 3.0e-15 | -1.437467046467e-14 | 8.6e-77 / 8.3e-15 | 1.1e-61 |

The bush defects of old and new agree to 12 digits. Improvement new vs old in the largest defect through order p: own from
9e-58, 7e-48, 3e-57, 6e-57 to 1e-127, 7e-89, 6e-98, 2e-95; forest from 3e-64, 6e-67, 8e-80, 9e-77 to 3e-134, 4e-107, 4e-118,
6e-113; series from 2e-65, 2e-54, 1e-60, 1e-61 to 4e-135, 1e-94, 3e-101, 1e-103. Per order: `logs/summary.txt`.

### Stated export errors as balls [I, conditional on the stated bounds, Q]

Each listed entry x replaced by the ball x +/- E max(1,|x|), E = 1e-131 (order 28), 1e-88 (others) (file headers);
exhaustive through order 6, 200 random trees plus bush and tall at orders p-1, p, p+1 (seed 4244). At order p+1 all 202
tested trees per file have abs d >= 4.8e-14, 1.2e-11, 6.0e-14, 2.6e-15, and the bush enclosures are the values above to 12
digits. So if the stated bounds hold, the exact tableaux fail all these order-(p+1) conditions. For j31P_94 the margin is
small: without radii the smallest tested order-32 defect is 1.3e-11, with radii 1.2e-11 (the ball enclosures at orders 30-31
have widths up to 1e-9, because entries reach 1.9e38). At orders p-1 and p these enclosures contain zero and say nothing.

### Negative and positive controls [N, I]

Negative control: one entry of order one changed by exactly 1e-60: a(88,82) = 0.636 (b_88 = 3.8), a(82,79) = 0.793 (b_82 = 1.8),
a(104,68) = -0.659 (b_104 = 4.8), a(106,94) = -1.149 (b_106 = 8.0). Largest defect through order p:

| id | own random 1..p (first order with a jump) | own all trees 1..8 | forest | series 200 |
|---|---|---|---|---|
| b28w_1 | 8.7e-45 (order 2) | 2.1e-58 | 9.6e-56 | 2.5e-55 |
| j31P_94 | 2.1e-29 (order 2) | 1.3e-58 | 4.0e-49 | 1.2e-34 |
| Z32s_120 | 1.4e-30 (order 2) | 7.4e-57 | 1.2e-59 | 1.1e-40 |
| Z32s_231 | 4.4e-31 (order 2) | 3.4e-57 | 5.4e-56 | 1.2e-41 |

Every program detects the change by more than 40 orders of magnitude relative to the unperturbed values. Positive controls:
RK4 (orders 1-4 at 2e-188, every order-5 tree fails, min 4.2e-2), and the archived tableaux (order p at the archive's
accuracy, p+1 fails).

### Exact span-closure tool

`realization/checks/tools/spancheck/spancheck.py` needs an exact form of the tableau (rationals, a number field, or an
algebra with relations). None is available: the coefficients are specified implicitly as isolated real roots of systems
(interval-Newton boxes in `cgpt/certify-records-28-32/certificates/`) followed by rational formulas, and the exports are
decimal midpoints, which do not satisfy the conditions exactly. So the tool was not run (as instructed).

## What is not checked

The existence proofs (Krawczyk-type inclusions, predictor and correction constructions, Theorem E, the gauges) are not
checked here; check B is numerical. The statements "midpoint error < 1e-131 / 1e-88" in the headers are not proved here;
the observed defects of the decimals (1e-89 .. 1e-136) are consistent with them. The distances to the archive are computed
for the decimals; for the exact tableaux they follow from the stated midpoint errors [Q].
