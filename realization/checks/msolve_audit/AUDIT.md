# Audit of msolve inputs with coefficients >= 2^31 over prime fields (2026-12-09)

Question: which project results could be wrong because msolve 0.11.0 misreads integer coefficients of
absolute value >= 2^31 in input files over a prime field (CLAUDE.md, "msolve caveats")? Scope: every
`*.ms` / `*.msolve` file in the repository (not `literature/`, tracked and untracked) and on the workstation
(home directory, except `envs`, `.juliaup`, `.julia`, `.lake` and this audit's own folder). Rerun: workstation
msolve built from current source (`~/rk_msolve/inst/bin/msolve`, now commit f5216f9), cores 26-27.

Labels as in the project: [M] modulo a prime, [X] exact over Q, [P] proved by hand.

## 1. Counts

| | laptop (repository) | workstation (home) |
|---|---|---|
| input files scanned (`*.ms`, `*.msolve`) | 381 (207 tracked by git) | 16272 |
| not msolve inputs of the project | 0 | 174 macOS `._*` resource-fork files; 6 msolve test-suite files with a non-numeric characteristic line (ZZ, GF(2^8), boolean); 1 test file with a 50000-digit coefficient (my parser's digit limit) |
| prime characteristic | 295 | 15871 |
| characteristic 0 (read correctly) | 86 | 219 |
| **affected** (prime, some \|coefficient\| >= 2^31) | **5** (none tracked by git) | **99** |

The laptop's 5 are a subset of the workstation's folders (copies). Affected inputs, by folder:

| folder (workstation `~/rk_*`; laptop copy under `realization/one_more/`) | affected files | largest \|coef\| | what they are |
|---|---|---|---|
| `rk_o14proof4/tmp` (not on laptop) | 82 | 2^34 | 66 `ss_S_S_*`, 10 `ss_S5s_S5s_*`, 1 `ss_S5s_none_1212`, 5 `aa_*` |
| `rk_o14proof` (laptop `order14_proof/tmp`) | 3 | 2^39 | `pr_S_D`, `q2_S_D`, `p_Ia_Ia` |
| `rk_o14branches` (laptop `order14_24_branches`) | 9 | 2^82 | 6 `s1*`/`crtC`/`dbg` (branch 1, already declared void), `Ibi_Ibi_none`(2), `IIai_IIai_none` |
| `rk_o14branches/b1/demo` (laptop only) | 2 | 2^72 | `demo_raw.ms`, `inf_XYc.ms`: deliberate demonstrations of the bug |
| `rk_construct19/ms` | 2 | 2^235 | `sys_p.ms`, `sys2_p.ms`: no output (stopped), not cited anywhere |
| `rk_msolve` | 3 | | msolve's own test inputs and `test_2_31/t.ms` (the bug test) |

No tracked `.ms` file (207) is affected; every prime-field input in `analysis/` (lower bound, moments, proof_check, sp912),
`realization/checks/` and the other workstation folders (`rk_proof`, `rk_moments`, `rk_lowerbound`, `rk_proofcheck`, `rk_o14proof2` ...
`rk_o14proof12` except the two above, `rk_one_more_o14`, ...) has all coefficients below 2^31. Generators that
reduce modulo the prime when writing (checked in the source): `realization/checks/order17_32a/equations17.py`
(P < 2^31), `order14_24_branches/b1/mk_ms.py`, `b1_msolve_worker.py`.

## 2. Affected inputs, the scripts, and the statements that use them

All affected statements are in notes that are **not committed** (`one_more/order14_proof*/`, `one_more/order14_24_branches/`;
`git ls-files` has none of them) and in no CHECK.md, FINDINGS.md, stage_bounds.md, README.md or proof. The committed
`realization/checks/order14_nonlinear/CHECK.md` quotes `order14_proof` only for hand-derived lemmas (Lemma 4), not for msolve results.

| inputs | writer script -> output | statement that uses it | label | used in a proof / committed? |
|---|---|---|---|---|
| `ss_S_S_*` (66 affected of 106 files), `ss_S5s_S5s_*` (10 affected of 11), P = 1073741789 (the other pairs have all coefficients < 2^31 or were decided without msolve, "EMPTY (constant)") | `ssall.py`, `ss5.py` (`ss.py`) -> `tmp/*.mo`, `logs/ss_S.txt`, `logs/ss_S5.txt` | `order14_proof4/NOTES.md` Section 3 (line 54): "all 120 unordered pairs of Schubert cells ... msolve modulo P ... So there is no pair S-S in characteristic 0"; also the table line 12 ("[X] + closed system empty modulo 1073741789") | [M] input to an [X] claim (emptiness of the closed system modulo P is used to conclude over Q) | proof step of an uncommitted, unchecked note |
| `ss_S5s_none_1212` | `ss5.py` / `msq.sh` -> `logs/msq.txt` | control (nonempty basis of 2277 elements) | [M] control | no |
| `aa_A1_fIa_F2_any_1073741827`, `aa_A1_fIa_F2_noK_1073741827` | `aagen.py` (via `batch.sh`) -> `tmp/*.mo`, `logs/batch.txt` lines 20, 23 | `order14_proof4/NOTES.md` line 74, "**Unexplained:** [N3] counts 42 solutions of A1 for Ia-F2. My system with K at the left end ... is empty modulo 1073741827" | [M] | note only; **wrong, see Section 3** |
| `aa_AB_fIa_F2_any_1073741827` | `aagen.py` | `logs/batch.txt` line 4 (A-B, Ia-F2, any right end: empty); NOTES line 60 says A-B over Q with Singular | [M] | no |
| `aa_A2_fIa_F2_any_1073741827`, `aa_A2b1_fIa_F2_any_1073741827` | `aagen.py` | `logs/batch.txt` lines 9, 27, 31 (killed/timeouts; 82-element basis) | no result / [M] | no statement in NOTES |
| `pr_S_D`, `q2_S_D` (P = 1073741827, 1073741789) | `extra_inputs.py`, `pairs.py` (`msolve_input`) -> `*.ms.out`, `logs/msolve.txt` | `order14_proof/NOTES.md` line 116: "The system S against D (`pr_S_D`) ... [1] modulo both primes too" | [M] ("consistent with the second line") | note only |
| `p_Ia_Ia` | `tmp/pIa.py` -> `logs/msolve.txt` | line 168: "p_Ia_Ia has no result: stopped" | none | no |
| `Ibi_Ibi_none`, `Ibi_Ibi_none_orderfl`, `IIai_IIai_none` | `bb/gen_bb2.py`, `bb/run_mod.py` | `order14_24_branches/NOTES.md` table rows "I-beta/I-beta, implicit identities: stopped (time)", "II-alpha/II-alpha, implicit identities: stopped (time)" | no result (stopped) | no; not rerun (item 4) |
| `s1_p1`, `s1_1073741789`, `s1_1130546093`, `s1A_1296907201`, `crtC_*`, `dbg` | `b1/gen_b1.py` | the old "degree 504 / b-eliminant of degree 84" results; `order14_24_branches/NOTES.md` lines 64-66 already declare them void | void | no |
| `demo_raw.ms`, `inf_XYc.ms` | `b1/msolve_bigint_demo.py` | demonstration of the bug | | no |

Inputs from runs whose files were deleted afterwards cannot be scanned. I found one script that deletes its msolve
inputs (`b1_msolve_worker.py`, reduced modulo p, fine) and one that writes inputs on the fly (`order17_32a/run_msolve.sh`, reduces modulo P < 2^31, fine).

## 3. Rerun with the fixed msolve (85 inputs: 81 same, 3 changed, `p_Ia_Ia` below)

Same command line as the original runs (`-g 2 -t 1`), single thread, 16 GB cap, 1800 s limit, cores 26 and 27 (`rerun.py`;
results `rerun_results_26.tsv`, `rerun_results_27.tsv`; input lists `list_A.txt`, `list_B.txt`). Comparison: class (empty / nonempty,
number of basis elements) and the complete text of the Groebner basis.

**Same result (old and new identical, including the complete basis): 81 inputs**: all 76 `ss_S_S_*` and `ss_S5s_S5s_*` (all [1]),
`ss_S5s_none_1212` (2277 elements, 604 s), `aa_AB_fIa_F2_any` ([1]), `aa_A2b1_fIa_F2_any` (82 elements), `pr_S_D` and `q2_S_D` ([1]). So the statements on `ss_*` (no pair S-S modulo P), `pr_S_D`, `q2_S_D` are confirmed
with correctly read coefficients.

**Changed: 3 inputs**

| input | old | new (fixed msolve) |
|---|---|---|
| `aa_A1_fIa_F2_any_1073741827` | [1] (empty), 26 s | nonempty, basis of 176 elements, 33 s; `-P 1`: zero-dimensional, **degree 42** (`par_A1_any_head.txt`) |
| `aa_A1_fIa_F2_noK_1073741827` | [1] (empty), 7 s | nonempty, basis of 119 elements, 8 s; `-P 1`: zero-dimensional, **degree 42** (`par_A1_noK_head.txt`) |
| `aa_A2_fIa_F2_any_1073741827` | no result (process killed at 442 s, exit 137) | [1] (empty), 299 s |

The first two explain the "Unexplained" paragraph (NOTES line 74): [N3] counted 42 solutions of A1 for Ia-F2, and msolve now gives
degree 42 for the system with K at the left end. Each of these two files contains two coefficients of absolute value >= 2^31. I checked the
mechanism: replacing those coefficients by their signed 32-bit truncation (`simtrunc.py`) and running the fixed msolve gives [1] again
for both files, as the old runs did, and leaves `aa_A2b1_fIa_F2_any` unchanged (82 elements, identical basis), as the old and new
runs do. So the old results are reproduced by the 32-bit truncation model. (The old binary `inst_v0.11.0` now segfaults on every input,
including the small test, so I could not run it.)

`p_Ia_Ia` (stopped originally; time of the original run unknown, so run with the 1800 s limit): still no result: the fixed msolve was stopped by the 1800 s limit (peak resident memory about 6.3 GB), as the original run was stopped. The tsv line says CHANGED only because the comparison script treats "no output" and "exit 124" as different labels; it is the same non-result.

## 4. Statements to correct or relabel

1. `one_more/order14_proof4/NOTES.md` line 74 ("Unexplained ... is empty modulo 1073741827"): wrong because of the msolve bug.
   Correct: A1 with K at the left end, Ia-F2, modulo 1073741827, is zero-dimensional of degree 42 (without K also 42), which agrees
   with [N3]. Remove "Unexplained" and the remark that the command was refused; check whether Sections 5 and 6 should say that
   A1 for Ia-F2 now has the 42 solutions of [N3] (line 74 itself says that the closed systems of Section 2 do not use K, so the tables of Section 1 are not affected).
2. `one_more/order14_24_branches/NOTES.md` lines 24-26, 49-72: the defect threshold is 2^31, not 2^63 (the file says
   "integers above 2^63 are misread"; values from 2^31 up are truncated to 32 bits, values >= 2^63 are also clamped). The statement
   "the B-B inputs have coefficients below 10^8" stays true (10^8 < 2^31). The rows "I-beta/I-beta, implicit identities (Ibi)" and
   "II-alpha/II-alpha, implicit identities" (inputs with coefficients up to 2.7e16 and 1.6e16, about 2^55 and 2^54) ran on misread inputs;
   they were "stopped", so no claim is wrong, but a rerun with the fixed msolve could finish.
3. `one_more/order14_proof4/NOTES.md` Section 3 (ss_*), `one_more/order14_proof/NOTES.md` lines 113-116 (`pr_S_D`), 168: no correction
   needed; add "rechecked 2026-12-09 with msolve from current source: same result" if desired.
4. CLAUDE.md "msolve caveats": add that after the rerun the only changed project result found is the A1 / Ia-F2 system of
   `order14_proof4` (no committed result is affected).

## 5. What I could not check

* Inputs that no longer exist (deleted temporary files, files overwritten later by reduced versions). Only the generators I read
  (`mk_ms.py`, `equations17.py`) are known to reduce modulo p; for other generators I rely on the scan of the files that remain
  (all other prime-field inputs on disk are below 2^31).
* Inputs outside `~` on the workstation, other users' folders, other machines; inputs not named `*.ms` / `*.msolve` (I grepped the
  scripts for `msolve ... -f` calls; all use `.ms` names or variables built from them).
* Whether the ss_*, pr_S_D results are the correct system: only that msolve now reads the same inputs correctly and returns the
  same answers. The old msolve binary could not be run for a direct comparison.
* Runs longer than 30 minutes: none in the lists (the longest, `ss_S5s_none_1212`, took 604 s now, 1291 s originally).
* The 3 `rk_o14branches` inputs `Ibi`/`IIai` and the `s1*` files were not rerun (no result depends on them).

## Files

`scan_ms.py` (scanner), `scan_laptop.tsv`, `scan_ws.tsv` (one line per input: path, characteristic, bytes, largest \|coefficient\|, bits, flag),
`run_scan.sh`, `ms_find.count`, `rerun.py`, `list_A.txt`, `list_B.txt`, `rerun_results_26.tsv`, `rerun_results_27.tsv`,
`simtrunc.py`, `par_A1_any_head.txt`, `par_A1_noK_head.txt`. Workstation: `~/msolve_audit/` (copies of inputs and outputs in `rerun/`, `par/`, `sim/`).
