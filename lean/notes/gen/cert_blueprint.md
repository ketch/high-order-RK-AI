# Part cert (RKGen round 1, milestone M0): Lean certificates for the stored methods, p = 3..12

Status 2026-12-17: done. p = 3..12 proved in Lean, in the existential form and as `Ngen p ∈ RatStages p`.
Brief: `lean/notes/gen/brief_cert.md`. Labels: [P] proved in Lean (kernel-checked), [X] exact computation outside Lean,
[H] estimate.

## Method

For each order p, a stored rational method with `construction(p)` stages is checked by the span-closure certificate
checker of the attainment work (`RKShort/Attain`: `Cert`, `check`, `checkLower`, `ratArith`, `ratEval`, and the
soundness theorems `check_sound`, `checkLower_sound`). No bridge to a hand-written tableau is needed: the statement is
existential, and the witness is the evaluated certificate tableau `c.mat (ratEval K)`, `c.wts (ratEval K)` itself.

* `lean/notes/gen/small/gen_small.py P... [--write] [--maxrecdepth=N]` (imports `gen_cert.py` and `tabio.py` read-only):
  1. checks `EXPECTED` = (3, 5, 7, 11, 16, 19, 22, 28, 35, 39) for p = 3..12 against `construction(p)` of
     `figures/stage_bounds.py` (the function is taken from that file by `ast` and run alone);
  2. collects the candidates of order p in `realization/checks/cgpt_count_bound_{a,b}/methods/`
     (`*_tri_rational`, `*_trigen_rational`, `*_refined_eval_q`, `*_refined_generic_q`) and requires their stage
     count to be `EXPECTED[p]`;
  3. runs `spancheck.py FILE p` (must print "all ... hold", exit 0) and `spancheck.py FILE p+1` (must print "first
     failure at order p+1", exit 1) on every candidate;
  4. chooses the candidate with the fewest digits in its tableau, generates the certificate with both pivot rules of
     `gen_cert.generate`, keeps the one with fewer core rational operations, checks it with the Python mirror of
     `check` and with `check_lower`;
  5. with `--write`, writes `lean/RKGen/Small/CertP{p}.lean` (`gc_cert{p} : Cert ℚ`, kernel checks
     `gc_cert{p}_check`, `gc_cert{p}_lower` by `decide +kernel`; header with source file and md5). For p = 11, 12
     the files were written with `--maxrecdepth=100000` (`set_option maxRecDepth 100000 in` before the definition
     and the two checks): with the default limit, elaborating `gc_cert11` stopped with "maximum recursion depth has
     been reached".
* `lean/RKGen/Small/Main.lean`: `gc_of_cert` (a certificate passing both checks gives a method of order `c.p` with
  `c.s` stages over every field of characteristic 0); `small_p` for p = 3..12; `gc_ngen_of_table` (`Ngen p = s`
  from `ngenTable` via `Ngen_eq_table` of `RKGen/NgenTable.lean`); `small_p_ratStages : Ngen p ∈ RatStages p`.

Reproduce: `python3 lean/notes/gen/small/gen_small.py 3 4 5 6 7 8 9 10 11 12` (dry run, about 15 s on the laptop;
`--write` for p <= 10, `--write --maxrecdepth=100000` for p = 11, 12), then build `RKGen.Small.Main`.

## Spancheck results [X]

All 31 candidate files (11 in `_a`, 20 refined ones in `_b`; the `written_free` files of `_b` are not candidates)
satisfy all rooted-tree conditions through order p over Q and fail one of order p+1. Note: order 5 is in both
folders (`_b` has `s7_p5_refined_{eval,generic}_q.txt`).

## Chosen files, certificate sizes, costs

| p | s | file (methods/) | tableau digits | pivot | basis vectors | E / M checks | core ops | Lean file bytes |
|---|---|---|---|---|---|---|---|---|
| 3 | 3 | `_b`: s3_p3_refined_eval_q | 16 | first | 3 | 2 / 1 | 52 | 1,422 |
| 4 | 5 | `_a`: s5_p4_tri_rational | 161 | first | 6 | 4 / 3 | 164 | 2,151 |
| 5 | 7 | `_a`: s7_p5_tri_rational | 297 | first | 9 | 7 / 9 | 597 | 3,108 |
| 6 | 11 | `_a`: s11_p6_tri_rational | 1,675 | first | 14 | 12 / 20 | 1,974 | 7,322 |
| 7 | 16 | `_a`: s16_p7_tri_rational | 3,330 | small | 20 | 18 / 48 | 6,731 | 14,335 |
| 8 | 19 | `_a`: s19_p8_tri_rational | 7,924 | small | 24 | 23 / 85 | 10,909 | 24,811 |
| 9 | 22 | `_a`: s22_p9_tri_rational | 11,569 | small | 28 | 27 / 123 | 19,022 | 42,634 |
| 10 | 28 | `_a`: s28_p10_tri_rational | 29,623 | small | 35 | 34 / 186 | 40,118 | 96,764 |
| 11 | 35 | `_a`: s35_p11_tri_rational | 43,402 | small | 43 | 42 / 273 | 80,479 | 114,589 |
| 12 | 39 | `_a`: s39_p12_tri_rational | 73,297 | small | 48 | 47 / 383 | 87,776 | 202,122 |

Measured Lean runs (`lake build RKGen.Small.CertP{p}`, `/usr/bin/time -v`; the baseline of loading Mathlib is about
6.7 s and 6.9 GB):

| p | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | Main |
|---|---|---|---|---|---|---|---|---|---|---|---|
| user time (s) | 8.5 | 6.7 | 7.0 | 7.9 | 10.9 | 14.3 | 19.8 | 34.1 | 65.0 | 86.2 | 9.2 |
| peak RSS (GB) | 6.9 | 6.9 | 6.9 | 7.1 | 7.7 | 8.4 | 9.5 | 12.4 | 18.3 | 22.5 | 6.9 |

All runs went through the normal build (128 GB virtual cap); none came near 30 GB, so the 96 GB slot was not used
and `prodOK` was not split. The estimates made before the runs (from the slope between p = 6 and p = 8: 25 s / 10 GB,
40 s / 13 GB, 70 s / 18 GB, 75 s / 19 GB for p = 9..12) were close. Main (with all ten orders and the `RatStages`
corollaries, against the frozen `Spec.lean` and `NgenTable.lean`): 9.2 s. The plan's figure of about 3 M operations at
p = 12 is far above the generator's count (88 k with the "small" pivot rule).

## Results

* [P] `RKGen.Small.small_p` for p = 3..12: for every field `K` of characteristic 0 there are a strictly lower
  triangular `M : Matrix (Fin s) (Fin s) K` and `b` with `RK.MHasOrder M b p`, s = 3, 5, 7, 11, 16, 19, 22, 28, 35,
  39 respectively.
* [P] `RKGen.Small.small_p_ratStages : Ngen p ∈ RatStages p` for p = 3..12 (`RKGen/Spec.lean` as frozen 2026-12-17).
* `#print axioms` of all 20 theorems: `propext`, `Classical.choice`, `Quot.sound`.

## Open

Nothing for this part. `RKGen.lean` does not import `RKGen.Small.Main` (the supervisor's file).
