# DIRK methods of order 18 with 32 stages, all rooted trees

Date: 2026-12-08. **Methods were found (numerical). No existence certificate, no peer review, not formalized.** The supervisor repeated the two all-trees tests for `first` and `second` with other seeds.

**Result [N].** *`methods/s32_p18_small.txt`, `s32_p18_first.txt`, `s32_p18_second.txt` are real DIRK tableaux (A lower triangular, c = A1, 32 stages, 109 digits) of classical order 18.* D. K. Zhang states 34 stages [Q]; the lower bound is 30 [Q, `../lower/NOTES.md`]. So the minimum is 30, 31 or 32 (the upper bound rests on numerical evidence).

**Credit.** Structure, Lemma 1, programs and the search that found the methods are the work of the preceding agent in `../order18/` (O18 = `../order18/NOTES.md`). Its jobs `pipe2` and `pipe4` finished a few minutes after its last note, which therefore still says that no method was built. Done here: tests, rank computation, storage, these notes.

Labels: [P] proved by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] count or conjecture. Notation: O18.

## 1. Tests (`logs/tests.log`)

| | small | first | second |
|---|---|---|---|
| `forest_random.py`, seeds 1 and 7, orders 1..18 (largest relative defect) | 4.4e-101 | 9.1e-101 | 1.6e-100 |
| the same at order 19 (must fail) | 7.0e-6, 1.8e-6 | 1.5e-5, 2.3e-6 | 1.5e-5, 9.8e-7 |
| `series_test_own.py`, three systems, orders 1..18 | 7.7e-91 | 9.6e-90 | 2.0e-89 |
| max abs a, max abs b | 9.3e4, 12 | 1.2e8, 26.3 | 1.3e8, 26.6 |
| smallest nonzero abs b | 3.3e-9 | 5.5e-14 (b_25) | 4.9e-14 (b_25) |
| smallest node distance | 8.6e-4 | 6.3e-4 | 6.2e-4 |

`first` with a_25,17 changed by 1e-40: relative defects 3e-54 at order 2, growing to 1e-45 at order 16 (small because b_25 = 5.5e-14). The test sees the change.
`structure.py` (from the files alone): d_1..d_9 = 0,0,1,2,3,5,7,10,13; dh_1..dh_9 = 0,0,1,2,3,5,7,9,12; b = 0 on Z = {2,..,10}; F_3..F_7 supported on Z; F_8 has one live defect; m^2 in F_6; bA = b(1-C); (T): relative sums at most 1e-98. So all hypotheses of Lemma 1 of O18 hold numerically.
Not done: enumeration of all trees.

## 2. Structure
Type S of O18, Sections 1 to 5: left part 14 stages (orders 2,3,4,5,5,6,6,7,7 with weight 0; then live: 7,8,8,8), five middle stages (pattern X: implicit, implicit, explicit, implicit, explicit), 13 right stages. (M) holds by structure (`leftT.jl`). Four tree equations (T).
**Rank [N]** (`rank32.jl`, 520 bits, `logs/rank32.log`, for `first`): 32 unknowns; the linear part (36 numbers) has rank 27 (pivots 1.2e-4, then 1.8e-110); with (T) (40 numbers) rank 31 (8.6e-6, then 2.4e-112). So near `first` there is a one-parameter family, and k_3, k_4 of the left end are free as well: three parameters, as counted in O18.

## 3. How they were found (jobs of the preceding agent)
1. `pipe2`: `j7s.jl` joined zeros of the linear live system with left ends of `leftT.jl`: 349 paths, 3 arrivals (`logs/joint_zeros_p2.txt`, with the earlier one).
2. `m3.jl` (walk in the 5-parameter family, preconditioned Newton's method for (T)): two solutions in 236 runs, about 150 s (`logs/solutions_p2.txt`): `first`, `second`.
3. `pipe4`: `m4.jl` (the same with free choice of k_3', k_4'): two solutions in 133 runs, about 255 s (`logs/solutions_p4.txt`). The first is `small`; the second (max abs a 4.6e7) was built but not stored.
Before, with one joint zero only, 94 runs of `m3.jl` gave nothing. **More joint zeros were the decisive step.** The joint zeros are similar to each other, and all solutions have nearly the same nodes x_1..x_4.

## 4. Commands

    julia build32T.jl logs/solutions_p4.txt 1 NEWFILE 520        (small; solutions_p2.txt line 1: first, line 2: second; under 2 minutes; needs JULIA_PROJECT with ForwardDiff)
    julia rank32.jl methods/s32_p18_first.par
    python3 ../../checks/tools/forest_random.py methods/s32_p18_small.txt 32 18
    python3 ../../checks/tools/series_test_own.py methods/s32_p18_small.txt 32 18
    python3 structure.py methods/s32_p18_small.txt 9;   python3 check_words.py methods/s32_p18_small.txt 32 18

Search: programs in `tmp/` (copies from `../order18/tmp/`); chain and inputs: O18, Section 8. `pools/pool*.txt` and the intermediate files `tmp/wk3.txt`, `w2*.txt`, `y1a.txt`, `sol4.txt` are on the workstation only (folder `rk_dirk18`).

## 5. Files to commit
From this folder: `NOTES.md`, `*.jl`, `*.py`, `start14.txt`, `methods/`, `logs/`, `tmp/*.jl`, `tmp/*.sh`. Not the rest of `tmp/`.
From `../order18/` (needed: proof of Lemma 1, structure, derivations, the complete chain of search programs): the list at the end of O18.

## 6. Jobs and refused commands
`pipe2` and `pipe4` ended by themselves. `pipe3` was stopped here by its PIDs. No command was refused.
33 stages: not searched, no longer of interest.
One stop command on the workstation contained `sleep 2`, which the supervisor's instructions exclude; it was reported and not repeated.
