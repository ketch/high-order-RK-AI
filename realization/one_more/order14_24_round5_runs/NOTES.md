# Order 14, 24 stages: workstation runs of ChatGPT's round-5 computations for the open B-B pairs

Started 2026-12-11 (evening). Agent of the realization supervisor. All runs ended 2026-12-12 13:40-14:06
(workstation time); final status in the last section.

## Source and setup

- Source: `cgpt/order14-24/` (the user's folder; untracked in git, so no commit to cite). Files dated
  2026-12-11 21:24-22:06 (local time). Copied unchanged (without `__pycache__`) to the workstation under
  `~/rk_o14_round5_runs/src/order14-24/`; a SHA-256 manifest of all 272 files is
  `~/rk_o14_round5_runs/src/MANIFEST.sha256` (SHA-256 of the manifest:
  `30777eb0d6463ced19fbe2f5033258c48adb1d07518846edb80a52ca36ff76a2`). Selected files:
  - `round5.md` 81209c8eb9ff89731bcec5f3902d4f989563a490740476ec73d0cc0c4825be5f
  - `bb/round5/workstation.sh` e5053db8a3ded0241cd06ac49e33a3de2122c73db623a16f06bf0bef727abf1f
  - `bb/round5/reconstruct.py` 9225b58a383133944bf79159d1838852fef73967170cf9459e4d4c763f8d3c34
  - `bb/round5/exact.cpp` 2563775f1ed6fe2d20d16a8ece626fb9a87e6a68a729d261cff6f9b24b818e75
- Nothing in `cgpt/` was edited, and the copy on the workstation was not edited either. The driver is run as
  `sh workstation.sh ACTION WORK ...` with the environment in `~/rk_o14_round5_runs/env.sh`.
- Toolchain on the workstation: system gcc 13.3; FLINT 3.6.0, GMP and gmpxx from the existing msolve build
  environment (used read-only, found via `PKG_CONFIG_PATH`, run path set with `LD_RUN_PATH`); system Python 3
  with SymPy 1.12 and NumPy 1.26.4. msolve: the current-source build (commit f5216f9).
- Every job: `nohup setsid taskset -c CORE /usr/bin/time -v sh -c ...`, one per core, at most six at a time;
  the driver itself sets `ulimit -v` 30 GiB and one thread. Logs in `~/rk_o14_round5_runs/logs/`.

## Log

### 2026-12-11 22:14-22:25: preparation and controls

- `prepare`: 60 s, peak RSS 720 MiB; the work directory holds the executables and the integer source
  tables `Ia` (48 kB), `Ib` (0.99 MB), `IIa` (1.18 MB). Disk: 1.3 TB free on the workstation.
- **Positive control, I-alpha reconstruction** (`crt WORK Ia 300` from fresh prime caches): reconstructed at
  120 primes, numerators up to 1,621 bits, denominator scale 1,060 bits, as in `round5.log`. The uncompressed
  text has SHA-256 `e39d6929...a7e950`, equal to ChatGPT's archived `ia-inverse.txt.gz` decompressed [X].
  (The gzip files differ only in the gzip header.) 0.26 s per I-alpha prime here.
- **Negative control for `exact`**: with one coefficient of `U_0` increased by 1, `exact WORK/Ia corrupt 0 6`
  stops at once with `nonzero exact identity residual` (exit 134). So a wrong certificate is not accepted
  silently [X].
- **Independent rerun of the full I-alpha identity check** (`verify WORK Ia 0 1200`, our build): accepted 1,196
  fibres, skipped exactly 1/2, 3, 5/3, 11/7, total 21,528 geometric zeros > pole bound 20,898 [X] (8 min 13 s,
  13 MiB). This reproduces ChatGPT's round5-exact count; the pole bound itself is ChatGPT's [P] argument (round5.md,
  "A polynomial certificate"), not checked here.
- Ib and IIa prime shards: 6.7 s per usable prime here (ChatGPT measured 4.1 s); about 80-90 MiB each.
- **Reproduction of `residues` for Ib and IIa** (prime 1,000,003, a = 2..15001; 34 s, 110 MiB for both): output
  identical line by line to ChatGPT's `round5.log` (fitted degrees 2501/2409 for Ib, 2433/2341 for IIa; the
  same residue orbit degrees, all rejected on both assignments; the same reserved repeated factors and the
  same "zero scale or affine pivot denominator" factors of degrees 2 and 10) [M]. These are ChatGPT's modular
  checks rerun on our build, not a whole-pair result: repeated factors, the degree-2 and degree-10 factors with
  a zero denominator, critical fibres and bad reduction are not covered (round5.md says so).
- **II-beta line sampler control**: `iib-lines 3 5` at 1,000,003 reproduces ChatGPT's SHA-256
  `663202d2...49c598` [M]. At 1,000,000,007, lines w = 3..6 gave complete 612-coefficient rows. About 11 s per
  line here (147 MiB).

### 2026-12-11 22:27-22:40: prime shards, first CRT attempts, height probe

- (The laptop lost its connection to the workstation from about 22:31 to 22:37; the jobs were unaffected.)
- Prime shards (`primes`, disjoint index ranges): every prime > 10^9 so far was usable (no rejected prime among
  the first ~400 for Ib and ~300 for IIa).
- `crt WORK Ib 300` and `crt WORK IIa 200`: no reconstruction (RuntimeError "no reconstruction within the
  specified prime count"), each in about a minute.
- Height probe (`scripts/height_probe.py`, our script; read-only on the cache; same rational reconstruction
  as reconstruct.py, on about 100 random coefficient indices): Ia control: every sampled coefficient stable
  from about 110 primes (numerators up to ~1,600 bits, denominators ~1,050 bits), consistent with the actual
  reconstruction at 120. Ib with 396 primes: only 18 of 104 sampled coefficients stable, with
  numerator + denominator 6,600-9,800 bits (the two lowest coefficients of H: 3,270 + 3,298 bits, stable from
  230 primes); the rest need more than ~11,800 bits. IIa with 302 primes: 11 of 104 stable. [H] So the
  reconstruction needs well over 400 primes; ChatGPT's guess of 1,000-2,000 is plausible.
- Next: Ib shards up to prime index 1500, IIa up to 1000, queued; II-beta lines w = 3..369 at
  1,000,000,007 (about 16 s per line at these intercepts).

### 2026-12-11 22:50-23:40: the driver's `crt` fails for Ib; our CRT replacement

- Height probe with 918 Ib primes: all 104 sampled coefficients stable from at most 500 primes (individual
  numerators up to 7,426 bits, denominators up to 4,759 bits) [H]. IIa with 644 primes: all 104 stable from at
  most 530 primes (up to 7,899 / 5,480 bits) [H].
- **`crt WORK Ib 1300` (ChatGPT's driver) found no reconstruction within 1,300 primes** (40 min, 1.7 GB peak),
  although the probe shows the sampled coefficients determined from about 500 primes. Probable cause [H]:
  reconstruct.py takes the common denominator from 13 fixed indices
  (0, 1, 32, 130, 240, 420, 438, 440, 458, 650, 880, 1050, len-3). For Ia (dd = 439) several lie in the U rows;
  for Ib and IIa (dd = 2409, 2341) all but len-3 lie in H, and len-3 is a top coefficient of U_53, which is
  zero in our residues. If the U rows have denominator factors that H lacks, `z = den * res` is not small for
  the U entries and every checkpoint fails. (Confirmed below if the U rows enlarge the denominator.)
- Our replacement `scripts/crt_full.py` (same cache, same rational reconstruction, but the common denominator is
  accumulated over every coefficient; acceptance needs max|z| * den < M / 2^65 and agreement with 10 unused
  cached primes; output in the same gzip layout). Positive control on Ia (120 primes): output decompresses to
  SHA-256 `e39d6929...a7e950`, identical to ChatGPT's certificate [X]; there the U rows add 3 bits to the
  1,057-bit denominator of H.

### 2026-12-11 23:36-23:55: proposals for Ib and IIa; exact-fibre cost

- `crt_full.py` reconstructed both arrays at the first checkpoint, **600 primes** (4.7 min, 0.7 GB each):
  - Ib: common denominator 4,762 bits, max |numerator| 7,611 bits; agrees with 10 further primes (601-610)
    [M]. gzip 132 MB; uncompressed SHA-256 `4720eaeb4872ec49c6d98f373bbe577cbea267324a96d9cc653ee65a50d15af9`.
  - IIa: denominator 5,484 bits, max |numerator| 8,015 bits; agrees with primes 601-610 [M]. gzip 135 MB;
    uncompressed SHA-256 `258b52c5f2367f9daf761f016d9410d823af39d8f1cf54e7effa7d355399a5e0`.
  - These are **proposals** (CRT + 10 check primes), not certificates, until the exact identity holds on enough
    fibres. Files: `~/rk_o14_round5_runs/mine/{Ib,IIa}.identity.gz`, uncompressed copies in the work directory
    as `Ib.identity`, `IIa.identity` (where the driver's `verify` reads them).
- **Cause of the driver's `crt` failure, confirmed** [X]: in our Ib array the lcm of the entry denominators over
  the 13 fixed indices has 4,761 bits, over all of H also 4,761, over all entries 4,762 (IIa: 5,482 / 5,482 /
  5,484). The U rows carry a small extra denominator factor that the 13 indices miss, so the driver's
  `z = den * res` is never small for some U entries. (Fix for ChatGPT: accumulate the denominator over all
  entries, as `crt_full.py` does, or include U indices.)
- **Exact-fibre cost (pilot = the exact trace computation without the identity)**: Ib fibre indices 0-7:
  6 accepted (2/1 and 1/2 skipped) in 169 s, i.e. about 28 s per fibre; indices 3800-3803: 4 accepted in
  691 s, **173 s per fibre** (75 MB). With ~3,870 accepted fibres needed (pole bound 208,620 / 54 sheets, a
  [Q] figure from round5.md), and a cost rising from ~28 s to ~170 s across the range, full verification is
  [H] roughly 100 core-hours for Ib alone, and IIa is slower per fibre (ChatGPT: 15.4 s vs 8.7 s at a = -2).
  This does not fit the 16-hour, 6-core budget for both sources. Plan: run the Ib verification as a queue of
  disjoint 10-index ranges (`vqueue.sh`; each finished range is a separate file in `verify/`, so the work can be
  continued later from `verify/Ib.next`), and check the IIa proposal on a short range.

### 2026-12-12 01:07: first exact checks of the Ib proposal

- `verify` (ChatGPT's `exact`, with our `Ib.identity`) on fibre indices 0-180 (10-index ranges):
  **176 accepted fibres, all satisfy the exact identity tau*U = H*C_D over Q(C)** [X] (skipped by the guards:
  2/1, 1/2, 5/2, 7/4; no residual failure). 176 x 54 = 9,504 geometric zeros, against the
  (Corrected 2026-12-12 from the output files: this entry first said 177 accepted fibres and five skipped.)
  [Q] pole bound 208,620. This shows the proposal is right on these fibres, not that the identity holds.
- Cost per accepted fibre rises quickly with the fibre height: ~32 s (indices 0-10), ~41 s (10-20), ~75 s
  (100-110), ~91 s (170-180). [H] Extrapolated, the ~3,870 accepted fibres for Ib need of the order of
  150-250 core-hours, far beyond this run's budget (the 3800-3803 pilot, 173 s per fibre, is a lower guess).
- msolve trials started (Ib-Ib chart 0/0 first; one hour each; MemoryMax=30G, no ulimit -v).

### 2026-12-12 01:06-03:10: msolve trials; II-beta lines and first fit

- **msolve, direct pair systems** (driver `input`, prime 1,000,003, coefficients in [0, p) and no parentheses,
  checked; 105 variables, 78 equations; msolve f5216f9, `-t 1 --random-seed 131 -g 2`; MemoryMax=30G under a
  systemd scope, no `ulimit -v`; time limit 3,600 s): all three 1x1 charts were **killed at the 30 GB resident cap**
  (systemd 'oom-kill') before the time limit: Ib/Ib 0/0 after 2,381 s, Ib/IIa 0/0 after 2,077 s, IIa/IIa 0/0
  after 1,529 s [N]. No basis, no conclusion. Candidates for the high-memory list (FUTURE_TASKS.md).
- **II-beta lines** at p = 1,000,000,007, w = 3..1099 (22-26 s per line): all 1,097 lines
  gave complete 612-coefficient rows (none skipped) [M].
- `iib-fit --count 1024` on these 1,097 lines: **INCOMPLETE** ("proposed degrees disagree on the held-out
  fibres") [M]: at least one of the three projections has numerator degree + denominator degree above what
  1,024 points determine. So no degrees can be reported yet. Next: lines w = 1100..2104 for a fit with 2,048
  points (ChatGPT's suggested doubling).
- Positive control for the fitter (`controls/iib_fake_lines` on the workstation): 612 synthetic coordinates
  f_i(w)/g(w) mod 1,000,000,007 with deg f_i = 300, deg g = 280, on the same 1,097 abscissae: `iib-fit --count
  1024` returns degrees (300, 280) for all three projections [X]. So the INCOMPLETE result above reflects
  degrees of the true projections, not a defect of the fitter at this prime.

### 2026-12-12 03:10-07:00: II-beta lines to w = 2104; fits fail; more verification workers

- Lines w = 1100..2104 at 1,000,000,007: all 1,005 complete (none skipped); 2,102 lines in total [M].
- `iib-fit --count 2048` (2,102 lines, 54 holdouts): **INCOMPLETE** again [M].
- Each projection separately (`iib_fit_each.py` on the workstation, ChatGPT's `interpolation.fit`): the
  linear combination, X611, X610 and the constant coordinate X0 all fail at 512, 1,024, 1,536, 2,048 and 2,070
  points [M]. So for each of these coordinates, as a rational function of the intercept w, numerator degree +
  denominator degree is about 2,070 or more. [H] Completing the projection needs at least several thousand
  more lines per prime (about 25 s each here); ChatGPT's 100,000-line figure (six core-days per prime) may be
  realistic. Stopped here: the II-beta / II-beta interpolation is not feasible in this budget.
- Two more workers joined the Ib verification queue; a third runs IIa fibre indices 0-30 as an exact check of
  the IIa proposal. (`perf` is not permitted on the workstation, so no profile of `exact`.)
- **IIa proposal, exact check on fibre indices 0-30**: 26 accepted fibres (skipped 2/1, 1/2, 3/2, 5/3), all
  satisfy the exact identity [X] (1,404 geometric zeros, against the [Q] pole bound 204,948); 24-47 s per
  fibre at these heights, similar to Ib. That worker then joined the Ib queue.

### 2026-12-12 13:40-14:06: final state of the Ib verification (queue stopped at its deadline)

- The queue (six workers from 06:49) was stopped by `verify/STOP` at 13:40; each worker finished its current range
  (last at 14:06). No range failed (`verify/FAIL` absent), no partial range is left, every worker exited 0, peak
  RSS about 220 MiB per worker.
- **Ib, fibre indices 0-1789 (179 ranges): 1,786 accepted fibres, all satisfy the exact identity
  tau*U = H*C_D over Q(C)** [X]; skipped by the guards: 2/1, 1/2, 5/2, 7/4. 1,786 x 54 = 96,444 geometric zeros,
  against the [Q] pole bound 208,620, so **about 46% of the zeros needed**; the identity is not yet proved [H].
  63.4 core-hours in all.
- Cost per range of 10 fibres: 260-560 s (indices 0-50), 750-910 s (100-200), about 1,160-1,330 s (400-1,000),
  about 1,500 s (1,200-1,770), 1,636 s (1,780-1,790). Remaining for Ib: about 2,090 more accepted fibres (indices
  1,790 to about 3,880; continue from `verify/Ib.next` = 1790) at 165 s or more each, [H] about 100-120
  core-hours. IIa: 26 of about 3,796 fibres done (pole bound 204,948 / 54); [H] of the order of 150 core-hours.
- Outputs: `~/rk_o14_round5_runs/verify/{Ib,IIa}-LO-HI.out` (one file per range).

### 2026-12-12 14:13: verification resumed to completion (user's decision)

- 62 single-threaded workers (same `vqueue.sh`, 10-index ranges): Ib from index 1790 to 3880, IIa from index 30 to
  3810; each worker moves to the other source when its queue is exhausted. Needed: Ib 3,864 accepted fibres
  (3,864 x 54 = 208,656 > 208,620), IIa 3,796 (204,984 > 204,948), both [Q] pole bounds from round5.md. The
  index limits leave a margin of about ten fibres for guard skips; the totals are counted from the output files
  when the queues end.

### 2026-12-12 (evening): verification complete

- All 62 workers exited with status 0; no range failed (`verify/FAIL` absent), no partial range; the range files
  cover Ib fibre indices 0-3879 and IIa 0-3809 without gaps or overlaps. (The workstation could not be reached from
  the laptop between about 18:00 and 20:30; the jobs were unaffected.)
- **Ib: 3,876 accepted fibres, IIa: 3,806, all satisfy the exact identity tau*U = H*C_D over Q(C)** [X]. That is
  209,304 and 205,524 geometric zeros, above the round-5 pole bounds 208,620 and 204,948 [Q], and above ChatGPT's
  smaller round-6 bounds (`cgpt/order14-24/bb/round6/README.md`; under check). With those bounds the identities
  hold [P, X given Q]. 337 core-hours for both sources in all.

## Summary for the supervisor

- I-alpha: ChatGPT's certificate reproduced byte for byte and its 1,196-fibre exact check rerun [X].
- Ib and IIa: ChatGPT's `crt` cannot reconstruct the identities (cause found and confirmed: the common
  denominator is taken from 13 fixed indices that miss a factor of the U rows). Our `crt_full.py` reconstructed
  both at 600 primes [M]. Exact checks of these proposals: Ib on 3,876 fibres and IIa on 3,806, above the pole
  bounds of rounds 5 and 6; no failure [X].
- II-beta / II-beta interpolation: fits fail up to 2,070 points per coordinate [M]; not feasible in this budget.
- msolve on the direct pair systems: all three 1x1 charts killed at the 30 GB resident cap.

## What remains for each pair

All six pairs stay open; nothing here excludes a pair. Steps listed are those of ChatGPT's plan (round5.md,
"Systems and workstation runs") that are still undone.

- **I-beta / I-beta, I-beta / II-alpha, I-beta / II-beta** (I-beta source): (1) finish the exact identity check
  of the Ib inverse-trace proposal: about 2,090 more accepted fibres from index 1790 [H: 100-120 core-hours];
  (2) then, as ChatGPT notes, analyze the loci where C_D or the scale cofactor vanishes (intersect C with its
  partial and the scale cofactors, restore the original scale rows, guarded systems on the exceptional fibres);
  (3) exact or lifted treatment of the factors of H: ChatGPT's modular checks (rerun here, identical) reject the
  simple residue orbits on both assignments, but leave repeated factors (degrees/multiplicities (1,2), (2,2),
  (28,2)), a degree-2 and a degree-10 factor with a zero scale or affine-pivot denominator, critical fibres and
  bad reduction; (4) lift to characteristic 0 (unit at a simple place, as for I-alpha).
- **II-alpha / II-alpha, II-alpha / II-beta** (II-alpha source): the same four steps for IIa; the exact check
  has 26 of about 3,796 fibres [H: of the order of 150 core-hours]; the untested repeated factors are (1,2) three
  times, (1,4), (2,3), (6,2), plus the degree-2 and degree-10 zero-denominator factors.
- **II-beta / II-beta**: the inverse-trace interpolation on the first pivot has total degree above about 2,070 in
  the line intercept for every projection tried [M]; it needs many more lines (thousands to 100,000 per prime) or
  another method; the other three pivots and isolated boundary points still need the original equations
  (round5.md). The ordinary sections k = 2X+3, 2X+4, 2X+5 are excluded by ChatGPT [Q, rounds 4-5].
- **Direct elimination** (msolve on the 105-variable lifted pair systems) exceeded 30 GB on all three 1x1 charts
  within 40 minutes; it would need a much larger memory cap, and completion is unknown.

## Files

- In this folder: `scripts/` (our scripts: `crt_full.py`, `height_probe.py`, `iib_fit_each.py`, `vqueue.sh`,
  `msolve_trial.sh`, `launch.sh`, `env.sh`); `results/verify_Ib_0_1790.txt` and `results/verify_IIa_0_30.txt`
  (all exact-check outputs, one block per range); `results/run_logs.txt` (logs of the controls, CRT runs, pilots,
  fits and msolve trials).
- On the workstation only (large): `rk_o14_round5_runs/mine/{Ib,IIa}.identity.gz` (132 and 135 MB, the CRT
  proposals; SHA-256 of the uncompressed text above), `work/` (executables, source tables, uncompressed
  identities), `work/cache/` (residues for 1,330 Ib and 1,000 IIa primes), `iib/` (2,102 II-beta sample lines at
  1,000,000,007, about 15 MB), `msolve/` (inputs and logs), `verify/` (per-range outputs, `Ib.next` = 1790).
- How to continue the Ib check: remove `verify/STOP`, then start `vqueue.sh Ib 10 4200` workers (one per
  assigned core, through `launch.sh`); they claim ranges from `verify/Ib.next`. Sum `good` over all
  `verify/Ib-*.out` and stop once 54 x (accepted fibres) exceeds 208,620.

## Continuation (started by the supervisor, 2026-12-12 14:14)

- A second set of `vqueue.sh` workers continues both checks from the same counters (Ib from index 1790 up to
  3880, IIa from 30 up to 3810). Margins to watch: the pole bounds need at least 3,864 accepted Ib fibres
  (208,620 / 54 = 3,863.3) and 3,796 accepted IIa fibres (204,948 / 54 = 3,795.3). Index limits 3880 and 3810
  leave room for 16 and 14 skipped fibres in all; 4 Ib fibres (indices 0-1789) and 4 IIa fibres (indices 0-29)
  were skipped so far, so the limits may need raising if more small-height fibres fail the guards.
