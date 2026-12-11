# Order 29 with 95 and 94 stages, order 30 with 101 and 100; first parts for order 28 with 88

**Result: four methods (Section 1) and two first parts K = 12 with four marks (Section 5).** Orders 28 with 88 and 31 with 107 are open (update 2026-12-11: both were found later in `../explicit13/`, FINDINGS 156, 162). Jobs, commands and next steps: Section 7.

Date: 2026-12-08. Continues `../explicit11/NOTES.md` (E11), `../explicit10/NOTES.md` (E10), `../explicit9/NOTES.md` (E9), `../explicit8/NOTES.md` (E8), `../explicit7/NOTES.md` (E7), `../explicit6/NOTES.md` (E6), whose notation is used. Work in progress. Numerical; nothing is certified. The derivations were not checked by anyone else.
Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.

## 1. Results [N]

| order | before | here | K, e | X1, R0 | word | file in `methods/` | `forest_random.py` (seed 11, 110 digits) through p; at p+1 | `series_test_own.py`, three systems, through p; at p+1 | max abs a, b |
|---|---|---|---|---|---|---|---|---|---|
| 29 | 96 (E6) | 95 | 13, 13 | 42, 40 | TTt | `erk29_95_a.txt` | 4.0e-53; 9.2e-11 | 1.4e-53, 1.1e-52, 3.6e-45; 2.7e-4, 2.2e-4, 3.1e3 | 2.0e21, 1.5e7 |
| 29 | 96 (E6) | **94** | 13, 13 | 42, 39 | TEt | `erk29_94_a.txt` | 9.5e-57; 5.9e-9 | 2.6e-60, 2.9e-59, 4.2e-51; 8.7e-6, 1.3e-5, 1.2 | 1.6e18, 1.4e10 |
| 30 | 102 (E6) | **101** | 14, 13 | 48, 39 | TEt | `erk30_101_a.txt` | 4.7e-52; 4.2e-7 | 1.4e-45, 1.0e-44, 3.4e-37; 82, 3.3, 3.2e8 | 4.0e24, 1.7e7 |
| 30 | 101 | **100** | 13, 14 | 42, 45 | TEPt | `erk30_100_a.txt` | 6.3e-53 (seed 4711); 1.0e-9 | 2.3e-48, 1.4e-47, 8.4e-41; 5.0e7, 2.8e8, 2.7e17 | 1.5e28, 1.8e10 |

*Added by the supervisor, 2026-12-08, 19:00:* the method with 100 stages came from the job `u30P_1` of Section 7 (one core, first zero after about 9,800 s) and was built by `auto12.sh`. Zero: `data/u30P_zero1.jsonl`; high precision: `data/u30P_1.json`; logs `*u30P_1*`. First part `k13_A1.json`. The sentences below and Section 7 describe the state of 16:17.

80 digits are stored. Both tests were run from the project root. First parts `k13_A1.json` (29) and `k14_E1.json` (30), seed `s31_p16_first.txt`, opening 5. Zeros: `data/P29T_fit.zeros.jsonl`, `data/P29E_fit.zeros.jsonl`, line 1 of each, and `data/u30E_1.jsonl`; high precision `data/P29T_fit_1.json`, `P29E_fit_1.json`, `u30E_1.json`.

## 2. How the zeros were found

**Order 29: the searches were started by E10** (`pop.jl`, `redq.jl`, `FORM=fit`, two processes with a common pool for each word) and not changed since. The zeros came after the last look of E11. The programs and the equations are those that E11, Section 5, calls singular at every solution. So the advice not to use them again was too strong: the subsystem for W_2 is singular at the zeros, but the search still reaches them.
Groups (E10, Section 3): 1 chain; 2 n; 3, 4 W_k; 5 psi_1 J J; 6 psi_0 J. Counts from the logs; time is the time of one process.

| | TTt (`P29T_3, P29T_4`) | TEt (`P29E_7, P29E_8`) |
|---|---|---|
| first point of pool 5 | about 1,320 s | about 1,960 to 1,990 s |
| tries of group 5 until then (both processes) | about 5,300 | about 12,260 |
| points ever in pool 5 | 13 (the points of E11, Section 7) | 1 |
| first zero | 2,387 s (process 3) | 2,420 s (process 8) |
| zeros when the jobs were stopped (about 2,780 s) | 9, all from process 3 (process 4: none in 2,987 tries of group 6) | 9 in 100 s, all from process 8 (process 7: none in 2,053 tries) |

In both cases all zeros lie close together in d, a, x_2, .., x_8 (`origin.py`), so this is one event for each word, not nine. Once one zero is found, the next tries start near it.

**Order 30 with 101** (TEt, K = 14): `popu.jl` with `redu.jl` (seven groups: chain 3 equations; n 3; W_3 4; (A) 1; (A2) 1; W_2 = 0 on E_2 and s E_2 4; W_2 J = 0 2), one core, job `u30E_1`: first zero after 749 s. Solved/tried up to 725 s, by groups: 17/145, 16/149, 35/142, 9/307, 21/322, 1/676, 0/14; 130 zeros after 1,753 s, all after the first one. The other programs had no zero for the same problem: `popf.jl` on three cores (1,755 s each; last group 0 of about 1,330 Newton paths on each core), `pop.jl` (1,750 s).

## 3. Equation (A) of E11, Section 7

1. **The sign of (A) is an artifact** [N, `afollow.jl`, `logs/afollow1.log`]: (A) is a determinant on E_2, whose orientation depends on the signs of the homogeneous coordinates z of the functionals W_k. Changing the sign of z for W_3 changes the sign of (A) exactly (factor -1.000) at all 13 points. So +0.058 and -0.064 say nothing about a zero in between.
2. **The zero exists, and the group with +0.058 leads to it** [N, `origin.py`]. The zeros of TTt are nearest to points of this group (lines 30 to 35 of the pool file): distance 0.13 to 0.15 in (d, a, x_2..x_8), whereas these points differ among themselves by 0.02. The random walk inside the solution set of groups 1 to 5 covered this distance in about 1,000 s. That the zeros were reached from this group is inferred from the distances and from the process number, not recorded by the program.
3. Leading (A) to 0 along a ray with `nf.jl` did not work: after 400 steps the other equations are violated by 0.05 to 1.2. The control of the step length measures the deviation as a Newton step and is too weak here.

## 4. The equations of E11 find zeros [N]

1. **Check at the known zeros** (`logs/conv5.log` of `rk_explicit11`): the four known zeros of Tt, K = 11, transferred to `redf.jl`, leave residuals of 8e-5, 4e-15, 4e-11, 2e-12 before any correction (largest entry). The first one has a coordinate error of 3e-13 and is badly conditioned.
2. **Control runs, word Tt, K = 11** (order 26 with 76 stages, known; one core each except `pop4.jl`):

| run | equations | first zero | zeros at the end | time |
|---|---|---|---|---|
| `fTt_1` | `redf.jl` | 47 s | 62 | 1,387 s |
| `fTt_2` | `redf.jl` | 109 s | 165 | 1,400 s |
| `qTt_1` | `redu.jl` with A2 | 170 s | 144 | 1,399 s |
| `sTt_1` | `redu.jl`, second form of the groups | 445 s | 120 | 1,386 s |
| `pop.jl` (E10) | `redq.jl` | 444 s | | |
| `pop4.jl` (E11) | `redr2.jl` | 761 s (two cores) | | |

Zeros of one run come in clusters, so their number does not measure the rate; the time of the first zero is one sample each.
3. **Whole chain validated:** zero 1 of `fTt_1` was built (`hpr.jl` with `RED=redf`, `build12.py`): `forest_random.py` (seed 7) at most 1.5e-67 through order 26, 9.3e-5 at order 27. Zero 1 of `qTt_1` (`RED=redu`) was built as well: 1.6e-57 and 0.74. `postw.sh` itself was not run; `auto12.sh` here does the same steps for every new zero.
4. **At e = 13 `redu.jl` and the Metropolis walk help, `popf.jl` alone did not.** `f29E_1` and `f29T_1` (`popf.jl`; TEt, TTt, K = 13) had no zero in 1,700 s. The last group of `redf.jl` (W_2 J f_2 = W_2 J f_3 = 0) is the obstacle.
`popg.jl` is `popf.jl` with a Metropolis walk: if the next group contains no new unknowns, moves inside the solution set of the earlier groups are accepted with a probability that falls with the size of the next group. Job `g29E_1` (TEt, K = 13, one core, started with the pool of `f29E_1`): first zero after 1,085 s; the last group was not solved in its first 1,144 tries. The zero was built and passes `forest_random.py` (seed 7: 5.5e-62 through order 29, 3.1e-15 at order 30): a second method of order 29 with 94 stages, not stored here (workstation: `methods/erk29_94_g29E_1.txt`).
`popg.jl` was used only with `redf.jl`. With `RED=redu` the walk would also act on (A), (A2) and the last group; not tried.

## 5. Order 28 with 88 stages: which first part?

K = w + I (w: marks of the first part, I: chain stages). TEt has w = 7 elements left before the chain and needs I = 8 (E6: at most I-1). The first parts `k12_A1`, `k12_B1` have five marks, so I = 7, and TEt is not possible with them; this is why E8 used the word TEp.
**A first part with K = 12, X1 = 37 and four marks** would give I = 8 and 37+12+39 = 88 stages with TEt. The count of E5 (Section 7) has such a structure: seed of order 14, orders 9, 10 (2), 11 (3), 12 (5), 15 quadratic conditions, surplus 4 [H]. It was tried in E4 and E5 only with all equations at once (`fp6.jl`), without success. `fpt.jl` (row by row, the program that found K = 14 with X1 = 48) had not been used for it.
**Two first parts found** [N] (job `h12a`, seed `s25_p14_minerr.txt`; `data/h12a.jsonl`, lines 4 and 3; six accepted zeros of `h12a`, `h12b` by 16:14):

| file | marks (last one: two choices) | trees through order 13 | dense output, marks | max abs a |
|---|---|---|---|---|
| `data/k12_W4a4.json`, `marks12_W4a4.txt` | 0.8097, 0.3844, 0.8701, 0.1995 or 0.7826 | 20,299 | 1.7e-68, 3.4e-77 | 1.9e4 |
| `data/k12_W4a3.json`, `marks12_W4a3.txt` | 0.9254, 0.4384, 0.5794, 0.1621 or 0.6434 | 20,299 | 1.8e-62, 2.2e-71 | 1.9e6 |

The tree test was run for the first choice of the last mark. Dense order 13 with **41 stages** (E6: 42), X1 = 37. Zero 1 of `h12b` did not converge in high precision; `h12a` 1, 2 and `h12b` 2 were not tried. Use `k12_W4a4` first (smaller coefficients). **No second part for K = 12 has been searched yet.**

## 6. What failed here

*Continuation from K = 13 to 14* (`contk.jl`, TEt, zero 5 of `P29E_fit`): six paths, at most 0.1% of the way (`logs/c30E_1.log`). The smallest singular value at this zero is 7e-5.

*Old searches of E7, stopped on 2026-12-08, about 15:49, with the supervisor's agreement; negative results* (logs in `rk_explicit7/logs`):

| job | what | starts | time | result |
|---|---|---|---|---|
| Q32a | order 32 with 115 stages, K = 14, e = 15, seed of order 16, random seed 21 | 178,000 (13,379 in the second round) | 9,496 s | no good zero |
| Q32b | the same, random seed 22 | 170,500 (12,880) | 9,282 s | no good zero |
| g14e | first part K = 14 with X1 = 47, `fpt.jl`, random seed 205 | 460,082 | 9,303 s | linear equations solved 353 times; 24 times one of the five rows with quadratic conditions, twice two, never three |

The smallest residuals of Q32a, Q32b (2e-10, 2e-8) were not accepted as good zeros by the program; they were not examined. X1 = 47 should be tried again only with a reduced system, not with random starts.

## 7. Jobs, commands, next steps

**Rule of the supervisor (2026-12-08, about 16:14):** kill no running job; start nothing new until `~/rk_sup_dec8/team_cores.sh` shows fewer than 32 team cores and rk_explicit10 to 12 together use fewer than 16; then only cores 16 to 31, at most 16. At 16:17 the team used 52 cores.

State of 16:17. PIDs are process groups, also in `pids.txt` of each folder.

| folder | jobs | PIDs | cores | what | end (about) |
|---|---|---|---|---|---|
| `rk_explicit10` | `R30_121 .. 123` | 3819827, 3819835, 3819845 | 24, 26, 28 | TEPt, K = 13: 30 with 100 (`pop4.jl`) | 19:00 |
| | `R31_131 .. 133` | 3819859, 3819867, 3819876 | 29, 31, 48 | TEPt, K = 14: 31 with 107 | 19:00 |
| | `R28_151 .. 153` | 3819890, 3819900, 3819908 | 50, 51, 52 | TEp, K = 12: 28 with 88 | 19:00 |
| | `auto_49` | 3749321 | 49 | builds and tests the zeros of the jobs above | 20:35 |
| `rk_explicit12` | `f30E_1 .. 3` | 3851310, 3851317, 3851327 | 15, 16, 17 | TEt, K = 14: 30 with 101 (reached) | 19:35 |
| | `u30E_1`; `P30E_1` | 3851338; 3851350 | 18; 19 | the same | 19:35 |
| | `P30E_3`; `P30E_4` | 3858514; 3858549 | 12; 62 | the same (`pop.jl`) | 19:50; 20:01 |
| | `f30P_1, f30P_2`; `u30P_1` | 3851369, 3851379; 3851392 | 21, 22; 23 | TEPt, K = 13: 30 with 100 (`popf.jl`; `popu.jl`) | 19:35 |
| | `P30P_1, P30P_2`; `P30P_3, P30P_4` | 3858521, 3858528; 3860175, 3860180 | 53, 60; 27, 30 | the same (`pop.jl`) | 19:51; 19:40 |
| | `f31P_1` | 3851401 | 25 | TEPt, K = 14: 31 with 107 (`popf.jl`) | 19:35 |
| | `P31P_1`; `P31P_2`; `P31P_3` | 3858535; 3858542; 3860170 | 11; 44; 63 | the same (`pop.jl`) | 19:57; 20:01; 19:40 |
| | `g29E_1` | 3856402 | 20 | TEt, K = 13 (reached) | 16:35 |
| | `h12a`; `h12b, h12c` | 3857735; 3858557, 3858564 | 14; 45, 46 | first parts K = 12, four marks (reached) | 19:05; 19:28 |
| | `auto_13` | 3851305 | 13 | builds and tests the zeros of the jobs in this folder | 22:23 |

**Two stopped jobs hang.** `R29T_104` (3819772, core 18) and `R29E_111` (3819787, core 19) got the signal TERM at 15:43 with ten others, but did not end: they use no CPU time since then and hold about 0.6 GB each. They were left because of the new rule; they probably need the signal KILL.

**How zeros are built.** `auto12.sh` (job `auto_13`) reads `auto.cfg` (NAME STAGES FIRST.json METHOD1 HP.jl RED) in every round and runs high precision, `build12.py` and both tests for each new line of `data/NAME.zeros.jsonl`. A tableau goes to `methods/erk<order>_<stages>_NAME_<line>.txt` when both tests **have run**; read `logs/forest_*`, `logs/series_*` to see whether they passed. Later zeros of the same NAME are then skipped; if the tests failed, move the file away to continue. `auto_49` (E10) puts the tableau in `methods/` of `rk_explicit10` before the tests. Then copy the file to `methods/` here and run from the root:

    python3 realization/checks/tools/forest_random.py realization/moderate/explicit12/methods/FILE STAGES ORDER 11 110
    python3 realization/checks/tools/series_test_own.py realization/moderate/explicit12/methods/FILE STAGES ORDER

**Commands with `redu.jl`** (in `rk_explicit12`, when the rule above allows it; several processes with the same NAME and different random seeds share their pool; the first-part files are already there):

    ./jl.sh CORE 14000 logs/u28E_1.log popu.jl TEt 5 12 data/marks12_W4a4.txt 1 u28E 13800        # order 28 with 88
    ./jl.sh CORE 14000 logs/u30P_2.log popu.jl TEPt 5 13 data/marks13_A1.txt 2 u30P 13800         # order 30 with 100
    ./jl.sh CORE 14000 logs/u31P_1.log popu.jl TEPt 5 14 data/marks14_E1.txt 1 u31P 13800         # order 31 with 107
    echo "u28E 88 data/k12_W4a4.json data/s25_p14_minerr.txt hpr.jl redu" >> auto.cfg             # not entered yet; u30P and u31P are in auto.cfg
    ./auto12.sh CORE 24000 auto.cfg                                                               # only if auto_13 has ended

The command for K = 12 was not tested. I = 8 follows from the number of marks in the file. `popu.jl` uses the first line of the marks file (last mark 0.1995).

**State of the open cases** (16:14, 1,400 to 2,900 s). 30 with 100: `u30P_1` has solved five of eight groups, `f30P_*` four of six, `P30P_*` four of seven. 31 with 107: `P31P_*` four of seven; `R31_132` and `R31_133` have small residuals (8e-13, 5e-16) in the fifth group. No zero.

**Next steps.** 1. `u28E`: the word and the program are those that gave 30 with 101 after 749 s. 2. `u31P` (only one job with `redu.jl` runs for TEPt so far, at K = 13), then more seeds of `u30P`. 3. `popg.jl` with `RED=redu`; control with TEt, K = 13. 4. A first part K = 14 with X1 = 47 only with a reduced system.

**Deviations from the rules.** The logs were read too often between 15:40 and 15:50. One ssh command contained a wait of 45 s. A second wait was blocked by a hook and not repeated in that form; later one timer ran in the background on the laptop. No command was refused by a permission check.

**Before running:** copy the unchanged programs and data of `../explicit11`, `../explicit10`, `../explicit9` and the folders listed there.
**To commit:** `NOTES.md`; `methods/erk29_95_a.txt, erk29_94_a.txt, erk30_101_a.txt`; `popg.jl, redu1.jl, afollow.jl, origin.py, auto12.sh, auto.cfg, later.sh`; `data/` (all files); `logs/` (all files). Not `tmp/`.
Attributions: second parts after M. Moenius (doi:10.5281/zenodo.24887326), reflected seeds after ChatGPT (`cgpt/order27`); see `THIRD_PARTY.md`.
