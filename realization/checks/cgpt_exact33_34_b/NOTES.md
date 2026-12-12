# Notes of check B: ChatGPT's exact tableaux near the archived order-33/122 and order-34/131 methods (2026-12-12)

Checker B (independent numerics), reporting to the realization supervisor. Verdicts and corrections: `CHECK.md`.
Labels: [X] exact computation (on the decimal strings), [N] numerical, [I] ball arithmetic (Arb), [Q] quoted, [H] heuristic.
No code in `cgpt/` was run or imported; `cgpt/exact33-34/README.md` was read for the claims only.

## Notation

p: claimed order; s: number of stages; A, b: the tableau, c = A1. For a rooted tree t with children u_1..u_m:
Phi(t) = prod_i (A Phi(u_i)) (entrywise; Phi(single vertex) = 1), gamma(t) = |t| prod_i gamma(u_i). Normalized defect
d(t) = gamma(t) b.Phi(t) - 1; order p holds iff d(t) = 0 for all t with |t| <= p. Bush tree of order p+1:
d = (p+1) b.c^p - 1 (componentwise power), the "normalized next bush" of the README.
"new": the 150-digit exports `search/solutions/s122_p33_exactA33t_1.txt`, `..._exactA33t_2.txt`, `..._exactA33u_1.txt`,
`s131_p34_exactB34a_1.txt`, `s131_p34_exactB34a_59.txt`. "old" (archived): `realization/explicit33/methods/erk33_122_A33t_1d.txt` (removed 2026-12-12; kept copy `search/solutions/s122_p33_exactA33t_1.txt`; see realization/cleanup/METHODS.md),
`_A33t_2d.txt`, `_A33u_1d.txt` (FINDINGS 203) and `search/solutions/s131_p34_exactB34a_1.txt`, `_B34a_59d.txt`
(110 digits). The md5 sums of the copies run on the workstation equal those of the repository files.

## Programs (this folder)

- `compare_archive.py` (laptop, 1 s): entrywise comparison new vs old in exact decimal arithmetic (500 digits), structure,
  supports, nodes, sum(b) - 1, a_21. Log: `logs/compare_archive.log`.
- `own_trees.jl`: copy of `realization/checks/cgpt_orders33_37_b/own_trees.jl` (a checker's own program, unchanged): Nemo/Arb
  balls at 1000 bits; all rooted trees through order NEX (counts asserted against OEIS A000081) and NSAMP uniformly random
  trees (Nijenhuis-Wilf) plus bush and tall tree at every order 1..p+1; optional RELERR turns each listed entry x into the
  ball x +/- RELERR max(1,|x|).
- `forest_random.py`, `series_test_own.py`: copies of `realization/checks/tools/` (unchanged). `series_test_dps200_sys456.py`:
  copy of the earlier checker's 200-digit variant (only changes: mp.dps 200, systems 4, 5, 6).
- `make_perturbed.py` (one entry + 1e-60, exact decimal arithmetic), `setup_ws.sh` (makes the controls), `runqueue.sh`,
  `launch.sh`, `queues/` (job lists), `summarize.py` (tables below from `logs/`; output `logs/summary.txt`), `rk4.txt`.

Workstation runs: 16 GB resident cap each (systemd-run scope), single-threaded, 2026-12-12
05:01-05:32. Peak resident memory 4.7 GB (own_trees through order 15), 0.4 GB (forest). All 51 jobs exited 0.

Reproduce: copy the five new and five old files to `tab/new_<id>.txt`, `tab/old_<id>.txt`, run `code/setup_ws.sh`, then
`code/launch.sh CORE queues/qCORE.txt` for the three queues; copy `logs/` here and run `python3 summarize.py`.

## Results

### Structure and comparison with the archive [X on the decimal strings]

| id | s | explicit | max abs(new-old)/max(1,abs(old)) | README bound | entries with abs >= 1e-40: same positions, signs | max abs(c_new - c_old) | sum(b)-1 new / old |
|---|---|---|---|---|---|---|---|
| A33t_1 | 122 | yes | 6.83e-84 at a(99,69) | < 1e-83 | yes (6364), no sign change | 9.3e-69 | -1.1e-139 / 2.4e-86 |
| A33t_2 | 122 | yes | 1.94e-84 at a(73,42) | < 1e-83 | yes (6364), no sign change | 7.4e-69 | 8.3e-139 / -6.1e-86 |
| A33u_1 | 122 | yes | 1.29e-85 at a(114,66) | < 1e-84 | yes (6364), no sign change | 1.9e-71 | -3.1e-142 / -6.7e-86 |
| B34a_1 | 131 | yes | 1.87e-66 at a(61,22) | < 1e-65 | yes (7279), no sign change | 2.6e-47 | 2.6e-143 / 1.3e-86 |
| B34a_59 | 131 | yes | 1.87e-66 at a(61,22) | < 1e-65 | yes (7279), no sign change | 1.0e-48 | -7.3e-145 / -4.8e-86 |

- New files list every strictly lower entry and every b_i (7381 + 122, 8515 + 131 lines); no entry on or above the diagonal;
  row 1 empty; every stage's increment is used (also with entries below 1e-100 set to zero). Max abs(a) = 5.57e34, 5.47e34,
  1.40e34, 2.29e30, 9.00e28; max abs(b) = 2.71e11, 1.33e11, 1.79e8, 1.14e7, 2.00e5. All 150 significant digits.
- Stage order: same (nodes agree to the absolute differences above; c_s = 1). The absolute node differences at order 34
  (1e-47) are compatible with the relative bound 1e-66 because entries reach 2e30.
- Supports differ only in tiny entries: the archive has 31, 30, 32 (order 33) and 996, 992 (order 34) nonzero entries
  (abs <= 3.3e-90, resp. <= 1.3e-72) at positions that are exact zeros in the new files; the new files have 106-114 (order 33)
  and 2-3 (order 34) nonzero entries (abs <= 2.0e-173) at positions that are zero or unlisted in the archive.
- New files also contain tiny nonzero entries that are probably exact zeros printed from enclosures [H]: a entries below
  1e-100: 108, 116, 110, 4, 4 (abs <= 2.0e-173); b entries below 1e-100: 46 (order 33, stages 15-61 except 40; abs <= 6.9e-256),
  50 (order 34, stages 14, 20-69 except 48; abs <= 5.7e-251).
- Distinct members: a_21 = 0.101391375492, 0.101394470242, 0.102836433359, 0.480572317919, 0.478796895535 (README values agree
  to its 10 digits); smallest pairwise difference 3.1e-6 (A33t_1 vs A33t_2), far above the stated errors.

### Order conditions on the stored decimals [N; own-program numbers are ball enclosures, I]

| id | own: all trees 1..15 max abs d | own: random 1..p max abs d | own p+1 min abs d | bush d at p+1 (own, Arb) | README bush | forest 1..p / p+1 | series 200 digits 1..p / p+1 (min) |
|---|---|---|---|---|---|---|---|
| A33t_1 | 6.5e-120 | 1.8e-92 | 6.9e-15 | 4.654657921600e-13 | +4.65465792e-13 | 3.0e-110 / 3.7e-10 | 1.1e-98 / 81 |
| A33t_2 | 1.2e-119 | 1.4e-92 | 7.8e-15 | 4.624916135183e-13 | +4.62491614e-13 | 3.9e-110 / 9.0e-10 | 9.2e-99 / 79 |
| A33u_1 | 1.4e-119 | 3.6e-92 | 3.4e-15 | -1.027496343950e-13 | -1.02749634e-13 | 6.7e-111 / 1.8e-11 | 6.7e-99 / 39 |
| B34a_1 | 6.1e-120 | 2.0e-94 | 1.1e-17 | 1.433856717177e-16 | +1.43385672e-16 | 1.5e-115 / 8.0e-13 | 1.9e-103 / 3.0 |
| B34a_59 | 2.2e-118 | 4.3e-88 | 3.7e-16 | -9.138832616181e-16 | -9.13883262e-16 | 1.5e-113 / 1.3e-13 | 2.6e-97 / 7.8 |

own: 1000 bits, all 141,083 trees through order 15, 200 random trees (seed 20261213; 202 distinct trees at every order
>= 13) plus bush and tall tree at every order 1..p+1; ball radii <= 1e-232, so the values are the defects of the decimals.
forest_random.py: seed 31337 (new), 200 digits, its own scaling (defect divided by the largest term). Series: systems 4-6,
relative errors of the Taylor coefficients; at order p+1 the error is O(1) or larger relative, i.e. the order fails.
Every tested tree of order p+1 fails in every file.

### Archived 110-digit tableaux, same programs [N, I]

| id | own: all trees 1..13 | own: random 1..p | own p+1 min | bush p+1 | forest 1..p / p+1 | series 200 1..p |
|---|---|---|---|---|---|---|
| A33t_1 | 7.4e-81 | 3.3e-53 | 6.9e-15 | 4.654657921600e-13 | 1.0e-70 / 3.7e-10 | 6.2e-59 |
| A33t_2 | 1.9e-80 | 3.0e-53 | 7.8e-15 | 4.624916135183e-13 | 1.7e-70 / 9.0e-10 | 4.6e-59 |
| A33u_1 | 6.2e-81 | 1.0e-51 | 3.4e-15 | -1.027496343950e-13 | 2.4e-70 / 1.8e-11 | 1.8e-58 |
| B34a_1 | 1.6e-80 | 6.6e-27 | 1.1e-17 | 1.433856717177e-16 | 3.0e-49 / 8.0e-13 | 2.3e-36 |
| B34a_59 | 7.9e-79 | 2.2e-21 | 3.7e-16 | -9.138832616181e-16 | 1.5e-45 / 1.3e-13 | 9.3e-31 |

(own random: 200 trees per order, seed 20261213, exhaustive only through 13.) The bush defects of old and new agree to 12
digits. Improvement new vs old in the largest defect through order p: own normalized d from 1e-51..1e-53 to 1e-92 (order 33)
and from 7e-27 / 2e-21 to 2e-94 / 4e-88 (order 34); forest from 1e-70 to 1e-110 (order 33) and from 3e-49 / 1.5e-45 to
1.5e-115 / 1.5e-113 (order 34); series from 1e-58 to 1e-98 (order 33) and from 2e-36 / 9e-31 to 2e-103 / 3e-97 (order 34).
The archived order-34 defects in the forest scaling (3e-49, 1.5e-45) match the 1e-45..1e-49 quoted in the task and the
archive header (1.3e-48 and 3.2e-49 for B34a_1) [Q]. Per order (own, new/old): see `logs/summary.txt`.

### Stated export errors as balls [I, conditional on the stated bounds, Q]

Each listed entry x replaced by the ball x +/- E max(1,|x|), E = 1e-133, 1e-133, 1e-132, 1e-149, 1e-149 (headers of the
new files); exhaustive through order 6, 200 random trees plus bush and tall at orders p-1, p, p+1 (seed 4243). At order
p+1 all 202 tested trees have abs d >= 7.1e-15, 7.8e-15, 4.4e-16, 1.2e-16, 3.7e-16, and the bush enclosures are the
values above to 12 digits. So if the stated bounds hold, the exact tableaux fail all these order-(p+1) conditions, i.e.
have order exactly p given order p. (At orders p-1 and p the naive propagation of these radii gives enclosures of width
up to 2e-63 (order 33) and 8e-79 (order 34); these contain zero and say nothing.)

### Negative and positive controls [N, I]

Negative control: one entry of order one changed by exactly 1e-60 (a(100,75), a(100,75), a(101,71), a(94,77), a(99,77);
rows with abs(b_i) between 0.1 and 96). Largest defect through order p:

| id | own (first order above 1e-90) | own all trees 1..8 | forest | series 200 |
|---|---|---|---|---|
| A33t_1 | 6.8e-30 (order 2) | 4.6e-57 | 2.4e-46 | 2.0e-34 |
| A33t_2 | 7.9e-30 (order 2) | 5.7e-57 | 4.2e-47 | 2.4e-34 |
| A33u_1 | 2.1e-28 (order 2) | 6.5e-58 | 5.5e-46 | 7.3e-33 |
| B34a_1 | 3.7e-30 (order 2) | 1.3e-59 | 6.2e-51 | 1.2e-38 |
| B34a_59 | 4.7e-27 (order 2) | 1.2e-56 | 1.0e-52 | 2.2e-37 |

Every program detects the change by 50 or more orders of magnitude relative to the unperturbed values (1e-88..1e-120,
1e-110..1e-115, 1e-97..1e-103). Positive control: RK4 (orders 1-4 at 2e-188, every order-5 tree fails, min 4.2e-2); the
archived tableaux (order p at the archive's accuracy, p+1 fails) serve as a second positive control.

## What is not checked

The existence proofs (Krawczyk-type inclusions, the predictor and correction constructions, Theorem E, the opening over the
quadratic extension) are not checked here; check B is numerical. The statements "error vs new export < 1e-133" and "error
vs archive < 1e-83 / 1e-65" are compared with the decimals only: the observed defects (1e-88..1e-120) and the observed
new-vs-old differences (<= 6.8e-84, 1.9e-66) are consistent with them, but they are not proved here.
