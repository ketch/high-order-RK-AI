# Order 14, 24 stages: workstation runs of ChatGPT's round-6 computations for the ordinary II-beta / II-beta pair

Started 2026-12-12 (evening). Agent of the realization supervisor. Follows the round-5 runner
(`../order14_24_round5_runs/NOTES.md`) for setup and toolchain.

## Source and setup

- Source: `cgpt/order14-24/` (the user's folder; untracked in git). The round-6 II-beta files
  (`bb/round6/iib/`, `bb/round6/check.sh`) are dated 2026-12-12 17:12-17:35 (local time). Copied unchanged
  (without `__pycache__`) to the workstation under `~/rk_o14_round6_iib/src/order14-24/`; a SHA-256 manifest of
  all 305 files is `~/rk_o14_round6_iib/src/MANIFEST.sha256` (SHA-256 of the manifest:
  `a612a87361a27f4919ed5a7f361933aea44c911e2ae236bf75bfc8949ab05d72`). Selected files:
  - `bb/round6/iib/README.md` c37ec2979752f603b0d86f020e05853bb1a9efc75d41ad70cf823a75b66b30d9
  - `bb/round6/iib/run.sh` 663391e1ee9d0436cc3bc25cd14a43c2673fac3c22b3d84af88e1cec6727458c
  - `bb/round6/iib/sample.cpp` 550195256288492ed412374faefe6d0aa98a6a0fcf8e4c6d334fddd1ef7d200f
  - `bb/round6/iib/fit.py` 407e4e9bc866dbb719cb502ea85595a700c3f1d25e56188ecd648a0452003ec6
  - `bb/round6/iib/charfit.py` 5f256f9c9df0782a5953c185789c5510c9ed07fc3c7f44a8ad6299901744d62c
  - `bb/round6/iib/lift.py` fd1e8b6087480959a9154ed48611271b2ef749d5cd341d3e048d2649da9fcfab
  - `bb/round6/check.sh` 0b73ff9da7f5ec6ff298e6d30c12351e31abf6f9445a2ad2a50a17c9459fb350
- Nothing in `cgpt/` and nothing in the workstation copy was edited.
- Toolchain: as in round 5 (system gcc 13.3; FLINT 3.6.0, GMP from the msolve build environment, read-only;
  system Python 3 with SymPy 1.12, NumPy 1.26.4).
- Every job: `scripts/launch.sh` (`nohup setsid taskset`, one single-threaded process per core, `ulimit -v`
  32 GiB, `/usr/bin/time -v` for wall time and peak RSS). `scripts/batch.sh` splits a `sample` or `char` index
  range into disjoint subranges, one job each.

## Log

All runs on 2026-12-12 from 20:35 (workstation time), after the round-5 verification queue had ended. Prime
p = 1,000,003 unless stated otherwise. CPU times here are about 1.5-2.5 times ChatGPT's.

### Build and reproduction of ChatGPT's checks

- `sh check.sh WORK build`: 58 s, peak RSS 720 MiB. Its `degrees.py` output ends with "IIb graph bound
  9*G*H + 2*H**2 <= 87 trace bound 91350", the bound used in the README [Q, P there; not checked here].
- `sh iib/run.sh WORK quick`: 38 s, 141 MiB. Every line of `iib/checks.log` for the quick target is reproduced
  exactly (apart from CPU seconds): the two 612-sheet rows agree with the old round-5 line calculation at
  w = 3, 4 [M]; the search at 1009 reproduces `places.txt` (952 accepted fibres; `cmp` passed) and the three
  points (k = 28, 379, 444) lift and fail both assignments [X, computation modulo 1009; the lift to
  characteristic 0 is ChatGPT's argument, README "Finding and certifying simple zeros"]; `control.py`
  (planted three-point control: fit degrees 2/3, simple part 3, replay accepts, perturbed X rejected) and the
  `char` line at k = 28 mod 1009 (constant 0, linear 48) and the `charfit.py` synthetic control (zero and pole
  above 37 recovered; held-out perturbation rejected) all pass.
- `sh iib/run.sh WORK measure`: 80 s, 39 MiB; 3,129 accepted fibres (k = 1475 ramified), fitted degree pairs
  scale (352, 352), D (534, 534), z (1032, 1032), no verified fit at 1,548 for f, u, W, opposite plane:
  identical to `iib/checks.log` [M].

### Pilot 1: trace samples, fit, replay

- `sample 3 40003 1000003` in 24 disjoint ranges: 39,998 accepted fibres (skipped: k = 1475 ramified,
  k = 35605 nonunit); 912 CPU s in all, 38 s wall per job, about 7 MiB per job; 2.4 MB of samples. Every job
  exited 0.
- `fit 1000003` (8 s, 107 MiB): all four trace fits pass the held-out check (fitted on 39,950 points, checked
  on all 39,998) [M]. Degrees (numerator / denominator) as rational functions of k modulo p:
  Tr(1/tau) 14,168 / 14,166; Tr(X/tau) 14,452 / 14,450; Tr(D/tau) 14,656 / 14,654; Tr(c/tau) 13,974 / 13,973.
  Simple part of the Tr(1/tau) denominator: degree 13,909; shared simple part with the other three
  denominators: degree 13,829. One 40,000-sample batch sufficed; no second batch was needed.
- `replay 1000003` (32 s, 114 MiB): `[(13829, 'simple, both assignments fail the IIb opening')]`, i.e. the
  whole degree-13,829 layer passes `lift.py`'s check without a split [X, computation over F_p[k]/(h)]. By
  ChatGPT's argument (README, "Finding and certifying simple zeros", [P] there, not checked here) this gives
  13,829 distinct simple zeros of tau in characteristic 0, each excluded for both eigenline assignments.
  The interpolation only proposed h; the replay does not depend on it.

### Pilot 2: characteristic-polynomial samples and charfit

- `char 3 40003 1000003` in 23 disjoint ranges: the same 39,998 accepted fibres and the same two skips;
  1,009 CPU s in all, 44 s wall per job, about 8 MiB per job; 86 MB of samples. Every job exited 0.
- `charfit 1000003` (81 s, 335 MiB): "proposed max degree 14757 common denominator degree 14747; all 325
  coefficients agree at 39998 fibres" [M]. So modulo p the array A has bidegree (14,757, 324): the fitted
  degree of the zero divisor pi_*(tau)_0 is d_p = 14,757, far below the proved bound 91,350. Whether the
  characteristic-0 degree d equals d_p is not shown (reduction can lower the degree; README) [H].

### Controls at full size (ours)

- Negative controls (`scripts/negctl.sh`; one value of one sample line, or one coefficient of the proposed X,
  increased by 1 mod p, everything else unchanged): `fit` fails ("insufficient samples for 1 at 39950"),
  `charfit` fails ("more samples needed"), `replay` fails ("source equation fails"). All three rejected [X].
- Consistency of the two pilots (`scripts/cross_check.py`): on all 39,998 fibres, Norm(tau) from the trace
  samples equals the constant coefficient a_0 of the characteristic polynomial, and Tr(1/tau) a_0 + a_1 = 0
  (here a_j is the coefficient of Y^j in chi(Y) = prod_i (Y - tau_i)); and the fitted Tr(1/tau) equals
  -N_1/N_0 from the charfit array (N_j = row j of the array) at 200 random k [M]. 2 s.

### The zero section of the fitted array versus the replayed points

`scripts/zero_section.c` (FLINT; input from `scripts/zero_section.py`), under 1 s [M, all modulo p]:

- N_0 (the zero section A(k; 0, 1) in affine form) has degree 14,721, so 14,757 - 14,721 = 36 zeros lie over
  k = infinity. The pole section N_324 (= the common denominator) has degree 14,747: 10 poles over infinity.
- The replayed h divides N_0 exactly once (gcd(N_0/h, h) = 1) and is prime to N_324. So the 13,829 verified
  points account for 13,829 of the 14,757 zero contributions; **928 remain**: 36 over infinity and 892 in
  N_0/h.
- Factorization pattern of N_0/h (degree x multiplicity): one simple quadratic, and otherwise only repeated
  factors: 59x2, seven linear x2, 2x2 (twice), 4x2 (three times), 5x2 (three times), 7x2, 8x2, 13x2, 16x2
  (twice), 17x2, 22x2, three linear x3, 4x4, 2x4, 2x8, 1x9, three linear x16, two linear x32, 2x42, 1x104, 1x140.
- Small-height rational reconstructions of the low-degree factors [H; residues modulo one prime, so only the
  small values are meaningful]: k = 0 (multiplicity 140), k = 1 (104), k = 2 (9), k = 1/2 (16), k = 3/2 (32),
  k = 5/3 (32), 6k^2 - 15k + 10 (42), 18k^2 - 17k - 17 (8), and the simple quadratic 6k^2 - 7k - 6. Note that
  k = 0, 1/2 and 2 are among the "extreme factors" -(2k - 1)(3k^2 - 3k - 1), -5k^2(k - 2) that `degrees.py`
  prints for IIb.
- gcd(N_0, N_324) = k^28: over k = 0 both zeros and poles of tau occur (these cancel in the scalar norm).
- The simple quadratic factor is not in the denominator of the fitted Tr(1/tau) at all (neither in h nor in
  the omitted factor `other`), so its two zeros are invisible to the trace method; they need a separate check
  (e.g. a ramified fibre or a cancellation between sheets) [H].

### Second prime, p = 1,000,033 (ours; same scripts, same sizes)

Run as a check that the degrees are not artifacts of one prime (about 32 core-minutes in all).

- `sample` and `char` 3..40003: 39,998 accepted fibres each (skipped: k = 11132 ramified, k = 716 nonunit).
- `fit`: exactly the same degrees as at 1,000,003 (14,168/14,166, 14,452/14,450, 14,656/14,654, 13,974/13,973;
  simple part 13,909; shared simple part 13,829), all held-out checks pass [M].
- `replay`: `[(13829, 'simple, both assignments fail the IIb opening')]` [X modulo 1,000,033] (31 s, 114 MiB).
- `charfit`: max degree 14,757, common denominator degree 14,747, all 325 coefficients agree at 39,998 fibres
  [M] (81 s, 335 MiB).
- `cross_check.py`: 0 mismatches on 39,998 fibres, 0 failures at 200 random k [M].
- Zero section: again deg N_0 = 14,721 (36 zeros over infinity), deg N_324 = 14,747, h divides N_0 once and is
  prime to N_324, gcd(N_0, N_324) = k^28, deg N_0/h = 892 [M]. The squarefree structure of N_0/h is the same at
  both primes (sum of factor degrees for each multiplicity m, written m:degree): 1:2, 2:196, 3:3, 4:6, 8:2, 9:1,
  16:3, 32:2, 42:2, 104:1, 140:1 [M at two primes]. All nine low-degree factors named above occur at
  1,000,033 with the same multiplicities (k, k - 1, k - 2, 2k - 1, 2k - 3, 3k - 5, 6k^2 - 15k + 10,
  18k^2 - 17k - 17; and 6k^2 - 7k - 6, which splits into the two simple linear factors there) [M at two primes;
  so these rational identifications are now well supported, H].

## Summary

- All of ChatGPT's quick and measure checks reproduce [M/X as labeled above]; ChatGPT's controls pass, and our
  full-size negative controls are rejected [X].
- Pilot 1: the trace fits succeed with 40,000 base values (numerator + denominator degree 27,947-29,310 < 39,950); the
  replay certifies the whole shared simple layer of degree **13,829** in one piece, at two primes [X modulo
  each prime; characteristic-0 conclusion by ChatGPT's lifting argument, not checked here].
- Pilot 2: the characteristic array has base degree **d_p = 14,757** at both primes [M], far below the proved
  bound 91,350. If d = d_p in characteristic 0 [H], only **928** zero contributions of tau remain after the
  13,829 certified points: 36 over k = infinity, 2 simple (6k^2 - 7k - 6), and 890 in repeated factors
  (k = 0 with multiplicity 140, k = 1 with 104, two quadratic factors with 42 each, ...).
- Costs: each pilot is about 15-17 CPU minutes of sampling plus under 2 minutes for the fits and replay; peak
  memory 335 MiB (charfit). The 32 GiB cap was never approached.

## What remains (II-beta / II-beta)

1. **Characteristic-0 degree.** d_p = 14,757 at two primes does not prove d = 14,757; the README's criterion is
   to reconstruct the integer array (CRT over many primes plus rational reconstruction, as for I-alpha/Ib/IIa in
   round 5) and verify proportionality to the exact characteristic vector at more than 91,350 + d_* good
   rational base values, or another argument that the degree does not drop modulo p. With d = 14,757 the
   needed count is about 106,000 rational fibres; ChatGPT should say whether a cheaper route exists (e.g. a
   proved upper bound d <= 14,757 from the structure, which would make the two-prime agreement decisive).
   Whether the integer array is feasible depends on its height (unknown) [H].
2. **The 928 remaining contributions**: the 36 zeros over k = infinity, the two simple zeros over
   6k^2 - 7k - 6 (invisible to the traces), and the repeated factors (k = 0, 1, 2, 1/2, 3/2, 5/3, the two
   quadratics with multiplicity 42 and 8, and a degree-196 squarefree part of multiplicity 2, etc.) need local
   analysis: which are rank losses or inadmissible points, and whether any can carry an admissible opposite
   opening. Several (k = 0, 1/2, 2) are the "extreme factors" of `degrees.py`.
3. The upper count after subtracting the inadmissible contributions (README, end of "Reproduction").

## Files

- `scripts/`: `env.sh`, `launch.sh`, `batch.sh` (split a sample range over cores), `summarize_samples.sh`,
  `negctl.sh` (full-size negative controls), `cross_check.py` (pilot 1 vs pilot 2), `zero_section.c` and
  `zero_section.py` (zero and pole sections of the fitted array versus the replayed points).
- `results/run_logs.txt`: logs of build, quick, measure, fits, replays, charfits, negative controls, sample
  summaries and zero-section outputs at both primes.
- On the workstation only: `~/rk_o14_round6_iib/work/` (samples: `traces-P-*.txt` 2.4 MB and `char-P-*.txt`
  86 MB per prime; `points-P.json` (fitted h and coordinates); `char-P.npy` (19 MB, the fitted 325 x 14,758
  array modulo P)), `logs/`, `negctl-*/`, `src/` with `MANIFEST.sha256`.
