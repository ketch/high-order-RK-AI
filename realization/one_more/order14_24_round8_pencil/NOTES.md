# Order 14, 24 stages, II-beta / II-beta: round-8 pencil, reproduction and height calibration

Started 2026-12-13. Agent of the realization supervisor. First step of ChatGPT's round-8 plan for the upper bound
(`cgpt/order14-24/bb/round8/pencil.md`, sections "Reproduction and resource estimates" and "Lifting and
calibration"). Setup and toolchain follow the round-5 and round-6 runners (`../order14_24_round5_runs/NOTES.md`,
`../order14_24_round6_runs/NOTES.md`). The full discovery batch was **not** started.

## Source and setup

- Source: `cgpt/order14-24/` (the user's folder; untracked in git). The round-8 files are dated 2026-12-13
  08:54-09:38 (local time). Copied unchanged (without `__pycache__`; there were none) to the workstation under
  `~/rk_o14_round8_pencil/src/order14-24/`; a SHA-256 manifest of all 333 files is
  `~/rk_o14_round8_pencil/src/MANIFEST.sha256` (SHA-256 of the manifest:
  `d11a4714ad4add7bc08e0c2c9aeb9f09fadf47ff0104e200f4a61e334c497f58`; the same manifest computed on the laptop copy
  has the same hash). Selected files:
  - `bb/round8/pencil.md` 92e0306b2300201d2cb7b184c15cdc1c020b636ab146d585b175f37a1a0aa7f2
  - `bb/round8/run_all.sh` 31a245bd17a83583fc6ebc93e3dbc78474b5284c19c6c8cfcea76de8286dbe69
  - `bb/round8/build.sh` cb2c0298597ea7c3d24f22b5460b0854e648f4ab272efa70ebd61e1991ad928a
  - `bb/round8/pencil.cpp` 626a8ca797e9cd506e844a347e1a82f5837689ea1573e957407232ed465ab170
  - `bb/round8/height.py` 3dce0b8994809098bfdfec5b0b8238bc818c8de18ce86228ed4bdca531d8b039
  - `bb/round8/lift.cpp` 2d119b9fbad53c542592948fda0684f3808983db249aae65178e76de27dfc9b2
  - `bb/round8/detprobe.cpp` 46020bfd37d674ab063487d8a2cd31e23ffd47a10de38e50c5bd43d29bb88654
  - `bb/round8/content.py` dbe365ce79907ddaf85b108dd9e3b877e4fa466f88c4511ca5c6190a0a9179a1
  - `bb/round8/checks.log` 73bb7e10757afab4e7d15ef344b0ba6664422054a6c1bc819d201687c56d640c
- Nothing in `cgpt/` and nothing in the workstation copy was edited.
- Toolchain: system gcc 13.3; FLINT 3.6.0 and GMP from the msolve build environment (read-only);
  a venv with Python 3.12.3, SymPy 1.14.0, NumPy 2.3.5 (the system SymPy 1.12 breaks some parent scripts).
  `scripts/env.sh` sets this up.
- Two builds of ChatGPT's code, both with `run_all.sh WORK build`:
  - **FLINT-only** (the default Linux path), in `work/`;
  - **CBLAS** (`CBLAS_FLAGS=-lblas`, i.e. the system OpenBLAS 0.3.26, one thread), in `work_cblas/`. ChatGPT's
    code uses BLAS only for dense products whose exact integer result stays below 2^53 (it checks
    r (p-1)^2 < 9e15 itself) and otherwise falls back to FLINT. It is about 4x faster than the FLINT-only build.
    [X] The two builds give byte-identical two-layer exports at 1,000,003 and 1,000,033, and byte-identical
    packed residues at the height prime 2,097,169 (see below). All height jobs used the CBLAS build.
- Every job: `scripts/launch.sh` (`nohup setsid taskset`, one single-threaded process per core, `ulimit -v`
  4 GiB, `/usr/bin/time -v`). Height jobs: `scripts/height_worker.sh`, one worker per core pulling primes from a
  list (claim by atomic `mkdir`), running `run_all.sh WORK height P` for each.

## Step 1: build, pencil, prime 1000033, content

All results agree with `bb/round8/checks.log` (logs in `results/run_logs.txt`).

- Build (FLINT-only): 16 s, peak RSS 191 MiB; Python/SymPy/NumPy and FLINT 3.6.0 versions printed as above.
- `pencil` target, two layers at 1,000,003 [M]: the degree histogram after every 5 samples is identical to
  `checks.log` line by line (apart from CPU seconds), ending with 112 samples,
  `53:31 54:293 58:293 59:31`, nullities 0, lower bound 17,465; "training controls pass, first relation rows on
  four held-out fibres: pass"; "canonical rows pass training controls". Export `rows` 77.6 MB.
- `pencil` target, three layers at 1,000,003 [M]: the lines from 145 to 163 samples are identical to
  `checks.log` (163 samples: `50:38 51:610 61:286 62:38`, lower bound 33,010; controls pass). Cost of the whole
  `pencil` target on the FLINT-only build: 488 s CPU, peak RSS 483 MiB (ChatGPT: about 8 + 22 s on the laptop
  with Accelerate).
- `prime 1000033` [M]: 112 samples, `53:31 54:293 58:293 59:31`, lower bound 17,465, both controls pass, as in
  `checks.log`. 98 s CPU (FLINT-only), peak RSS 211 MiB; 25 s with the CBLAS build.
- `content` at both primes, with the round-7 arrays `char-1000003.npy`, `char-1000033.npy` of the round-6 runner
  (read only) [M]: the output of `detprobe` at both primes (finite degree 2,352, infinity 356, and all 14
  squarefree groups with their monic polynomials modulo p) is identical to the 28 lines in `checks.log`, and
  `content.py` on the two outputs reproduces the table of proposed factors exactly (degree-13 and degree-51 groups
  unresolved; 40k^4 - 254k^3 + 627k^2 - 700k + 300 with exponent 4, ..., k with exponent 726). 18 s and 44 MiB per
  prime. These are ChatGPT's modular targets, not a proof of a common factor (pencil.md says so).
- Smoke test [M]: `height.py probe` on the first five height primes reproduces `checks.log` ("training primes 4
  bits 85 withheld 1", no nonzero probe, 6 of 24 consistent).

## Step 2: height calibration

`python3 height.py primes 1024` (the first 256 and 512 are prefixes of it; the sequence is deterministic,
2,097,169 to 2,111,873), one `height` job per prime, then `height.py probe` on the probe files in increasing prime
order (training on all but the last 8, 8 held out).

| Primes | Training primes | Training bits | Consistent probes (of 24) | Consistent nonzero probes |
|---:|---:|---:|---:|---:|
| 5 | 4 | 85 | 6 | 0 |
| 256 | 248 | 5,209 | 6 | 0 |
| 512 | 504 | 10,586 | 6 | 0 |
| 1,024 | 1,016 | 21,342 | 6 | 0 |
| primes 513-1,024 only | 504 | 10,588 | 6 | 0 |

- [M] **The probes have not stabilized by 1,024 primes.** As instructed, I stopped there. The 6 consistent probes
  are the same at every size: indices 0, 4, 8, 12, 16, 20, i.e. the entry (power k^1, column 1) of each of the six
  probed rows (0, 19, 30, 31, 160, 323); these residues are 0 at all 1,024 primes. The 18 other probes (all
  nonzero modulo the primes) have no consistent rational reconstruction at any size.
- [M] All 1,024 jobs passed ChatGPT's controls ("canonical rows pass training controls") and all 1,024 leading-
  position signatures (degree profile 53:31, 54:293 and the 324 pivot positions) agree. No prime was rejected.
- [H] What this says about the heights: `height.py` uses balanced rational reconstruction, which finds u/v
  whenever |u| and v are both below about sqrt(M/2), M the training modulus. So each of the 18 nonzero probes has
  a numerator or a denominator of **more than about 10,670 bits** (half of 21,342), provided no training prime is
  a bad reduction that the signature check misses. The disjoint run on primes 513-1,024 (no prime in common with
  the first 512) also fails, so a single bad prime among the first 256 does not explain the failure. Numerator +
  denominator could still be below 21,342 bits if they are very unbalanced (see the control with 2,000 + 15,000
  bits below). No estimate of the actual height is available; the only measured statement is this lower bound.
- [X] Positive and negative controls for the probe at full size (`scripts/synthetic_probe.py`: the real
  1,024 primes and signatures, the 24 residues replaced by those of 24 fixed random fractions): numerators and
  denominators of 7,000 bits are recovered exactly (24 of 24) from 1,024 primes and not from 512; 11,000 bits are
  not recovered from 1,024; 2,000-bit numerators over 15,000-bit denominators are not recovered from 1,024 (the
  balanced bound). So the probe behaves as expected at this size, and its failure on the real data is not a
  defect of the pipeline.
- Cost per prime (1,024 jobs, CBLAS build) [X, measured]: user time 25.2-28.4 s (median 26.7 s), wall time
  25.9-36.7 s (median 27.5 s), peak RSS 220-222 MiB. Total 7.6 core-hours; 19 workers did 1,024 primes in
  about 28 minutes of wall time. The FLINT-only build needs about 98 s per prime.
- Disk per prime: height mode keeps a 1.45 KB probe file; the temporary text export (77.6 MB) is deleted at the
  end of each job (at most 19 exist at once). Packed mode (`run_all.sh WORK packed P`, measured at 2,097,169):
  26 s user, 221 MiB, residue file **46,110,392 bytes** (11,527,272 residues of 4 bytes plus the header). `lift8
  control` passes ("common denominator 77 recovered, corrupted residue rejected"). [X] The FLINT-only build at
  the same prime (98.7 s, 210 MiB), packed with `lift8 pack`, gives a byte-identical residue file.

## CRT and reconstruction timing (for the lift estimate)

`scripts/bench_crt.cpp` times the per-coefficient work of `lift.cpp`'s row lift (FLINT `fmpz_multi_CRT_ui` with
the same comb setup, and `_fmpq_reconstruct_fmpz`) with n primes from the same sequence and random residues
[X, measured, one core]:

| n primes | modulus bits | CRT per coefficient | rational reconstruction per coefficient |
|---:|---:|---:|---:|
| 1,024 | 21,510 | 0.086 ms | 0.38 ms |
| 6,250 | 131,443 | 1.06 ms | 5.65 ms |
| 25,000 | 527,975 | 6.7 ms | 39.3 ms |

`lift.cpp` does two CRTs per coefficient (two passes) and a rational reconstruction only when the running common
denominator fails (an "extension"); with a common denominator per row these are rare, without one every
coefficient needs one.

## Estimate of the full discovery and lift

b = bits per numerator and per denominator (both below 2^b); training primes s = ceil((2b+1)/21) as in pencil.md,
plus 8 control primes. Measured inputs: 26.7 s per prime (CBLAS build), 46.1 MB of residues per prime, 19 cores,
the CRT timings above, 11,527,272 coefficients. [H] Interpolated CRT times for 1,569, 3,129 and 12,492 primes
(about 0.16, 0.41, 2.7 ms). Not included: exact verification on 446 rational fibres and the determinant / content
checks of pencil.md items 1-4 (not implemented; their cost is unknown), disk bandwidth, compression.

| b (bits) | Primes (incl. 8 control) | Discovery, core-hours (wall on 19 cores) | Residue disk | Lift, 2 CRTs per coefficient | Lift, worst case (reconstruct every coefficient) | Residue buffer per row job |
|---:|---:|---:|---:|---:|---:|---:|
| 16,384 | 1,569 | 11.6 (0.6 h) | 72 GB | about 1 core-hour | + about 2.4 | 0.22 GB |
| 32,768 | 3,129 | 23.2 (1.2 h) | 144 GB | about 2.6 | + about 8 | 0.45 GB |
| 65,536 | 6,250 | 46.4 (2.4 h) | 288 GB | 6.8 | + 18.1 | 0.89 GB |
| 131,072 | 12,492 | 92.6 (4.9 h) | 576 GB | about 17 | + about 60 | 1.8 GB |
| 262,144 | 24,975 | 185 (9.8 h) | 1,152 GB | 42.9 | + 126 | 3.6 GB (above the 4 GB cap with temporaries) |

[H] From the calibration only b > about 10,700 is known, so every row of the table is still possible. The
262,144-bit scenario would need almost all of the 1.3 TB now free on the shared disk.

## Recommendation

1. The calibration is the expensive part: each further prime costs the same 26.7 s as a discovery prime, and
   height mode throws the rows away. Doubling to 2,048 and 4,096 in height mode (7.6 and 15.2 more
   core-hours) and then rerunning all primes in packed mode would roughly double the total discovery cost.
   Better: continue the calibration in a combined mode that, from one `pencil2` run per prime, writes both the
   probe line (`height.py compact`) and the packed residues (`lift8 pack`) (a small wrapper of ours around
   ChatGPT's unchanged programs), and run `height.py probe` at 2,048, 4,096 and 6,250 primes. Then nothing is
   recomputed when the probes stabilize. This needs disk beyond 100 GB (2,048 primes: 94 GB; 6,250: 288 GB), so
   it needs the supervisor's approval. The 1,024 primes already run would have to be rerun in packed mode (7.6
   core-hours) or the combined run started from prime 1,025 and the first 1,024 packed later.
2. Stop and reconsider if the probes have not stabilized at 6,250 primes (b above about 65,000): the
   262,144-bit scenario does not fit the disk comfortably, and ChatGPT should then be asked for a lower-height
   normalization of the rows (e.g. a primitive integer basis or a different pivot choice) or a route that avoids
   lifting the full rows.
3. The row lift itself is cheap compared with discovery (under 10 core-hours at 65,536 bits if the common
   denominator works), but the exact checks of pencil.md items 1-4 are not implemented and are likely to dominate.

## Files

- `scripts/`: `env.sh` (environment), `launch.sh` (pinned, capped, detached jobs; PIDs in the workstation folder),
  `height_worker.sh` (queue worker for height jobs), `job_stats.py` (time and memory summary of the job logs),
  `synthetic_probe.py` (known-answer controls for `height.py probe`), `bench_crt.cpp` (CRT and reconstruction
  timing).
- `results/run_logs.txt`: build, pencil, prime, CBLAS cross-check, content and content.py outputs, all probe
  outputs, job statistics, packed-mode measurement, CRT timing, synthetic controls.
- On the workstation only (`~/rk_o14_round8_pencil/`, 0.6 GB): `src/` with `MANIFEST.sha256`; `work/`
  (FLINT-only build; `rows`, `rows-1000033`, `content1`, `content2`); `work_cblas/` (CBLAS build; the 1,024
  probe files `probe-P`; `residue-2097169`); `primes-1024`; `hlogs/` (one log per prime); `logs/`; `synth/`.

## 2026-12-13: ChatGPT's round-9 height test (supervisor run)

`cgpt/order14-24/bb/round9/height.py` (unchanged copy) on the 1,024 probe files of the calibration, 8 primes held out: the `control` target passes (asymmetric 2,000/15,000-bit fractions recovered, corruptions rejected). For all six probed rows, dividing by none or by any of the three nonzero probe entries reconstructs only the trivial ratio of the dividing entry to itself; no other ratio reconstructs [M]. So rescaling each row by one of its probe entries does not bring the heights within reach of 1,016 primes. Output: `results/round9_height_test.txt`.
