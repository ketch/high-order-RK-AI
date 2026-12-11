# Order 23 with 60 stages; residuals in double-double; work on orders 28 to 32

Date: 2026-12-08. Continues `../explicit8/NOTES.md` (E8), `../explicit7/NOTES.md` (E7), `../explicit6/NOTES.md` (E6), whose notation is used. Work in progress. Numerical; nothing is certified. The derivations were not checked by anyone else.

**Note 2026-12-11:** the stage counts here are those of 2026-12-08; current best methods: `../../../README.md`. "Work in progress" and the jobs described here as running are the state of 2026-12-08; the last note of this series is `../explicit32/NOTES.md` (2026-12-10).

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.

## 1. Results [N]

| order | before | here | K, e | X1, R0 | file in `methods/` | `forest_random.py` (seed 8, 110 digits) through p; at p+1 | `series_test_own.py`, three systems, through p; at p+1 | max abs a, b |
|---|---|---|---|---|---|---|---|---|
| 23 | 61 (E6) | **60** | 10, 10 | 26, 24 | `erk23_60_a.txt` | 7.1e-59; 2.1e-6 | 3.1e-65, 9.0e-66, 9.0e-60; 1.8e-7, 2.2e-8, 7.3e-3 | 9.5e14, 1.3e5 |

80 digits are stored. First part `k10_B2q.json` (E6), seed `s19_p12_smallcoef.txt`, opening 5. Zero: `data/g23_1.jsonl` (line 41 of the first 85 zeros of `rs7.jl`, random seeds 1 and 2), high precision `data/g23_1.json` (rank 7 of 7 equations).
Control: the pipeline C26a of E8 (word Tt, order 26 with 76 stages) gave a second method after 180 starts, 480 s; 6.5e-66 through order 26, 0.65 at order 27 (`forest_random.py`); max abs a 1.1e13. So the solver of E8, Section 6, is validated for the word Tt.

## 2. Order 23 with 60 stages: seven equations (`red7.jl`, `rs7.jl`, `hp7.jl`, `post7.sh`)

Orders 8, 9 (3) after the 15 stages of the opening, five top stages W_4..W_0, e = K = 10, w = 5, I = 6. F = <Ju, Jb>, JF = J(F), G = U(9) without the element c (E7, Section 2).

**The earlier program `red.jl` (E7) was wrong** [N].  It computes n from (z-r)n = W_3 by solving a 4 x 4 system, A(s .) - r A on R. By E8, Section 4 (line H = 10) this pencil is singular for every r: a functional of order 10 exists for every node. So the result was governed by rounding errors, as in the first version of `red11.jl`; the remark in E7 that `red.jl` does not use the singular inverse is not correct. The more than 51,000 starts of `rs.jl` (`a1`, `a2`) say nothing. `red7.jl` avoids the singular system: h is found first, and then t, r and k follow from three equations on G modulo JF (item 6).

**Derivation** [P, short], repeated from E7, Section 3, with y_2 as an unknown. T(k) = <psi_0, .., psi_(k-1), psi_1 J, .., psi_k J>.
1. psi_4 and psi_5 J are dependent on the two polynomials of sP_9 killed by T(4) (the element left for the chain).
2. JG does not depend on c, so W_3 is the element of T(3) that kills JG (five conditions, six coefficients).
3. After the top triple U(9) = JF + <h>. W_2 in T(2) kills J(JF) and (s-y_2)JF, that is J^2 F and J(s-y_2)F: the functionals in T(2) that kill J^2 F have dimension 2, and a 2 x 2 determinant has to vanish (one equation; quadratic in y_2).
4. f0 in F with W_2(J f0) = 0. J f0 stays in U(9) after W_2, so psi_1 J(J J f0) = 0.
5. h is taken modulo JF so that W_2(h) = 0, and then modulo J f0. It is in U(9) after the opening (dimension 8). W_3, W_3 s, W_3 J, W_2, W_2 s, W_2 J kill h; this determines h. Two equations are left: psi_1 J(J h) = 0, and psi_1 J, psi_1 J s are dependent on <J f0, h> (the last element f_1 of U(9) is killed by both).
6. n is in T(4) and kills J(G + <h>); these functionals are <W_3, n'>. n(h) = n(sh) = 0 gives n'(h) = n'(sh) = 0. Then n = n' + t W_3, (z-r)n = k W_3 on G modulo JF: three linear equations for t, r, k - rt. c is h modulo G.

So there are **seven equations for d, a, x_2..x_6, y_2** (eight unknowns). All are written as angles (normalized functionals and polynomials).
**Residuals in double-double** (`dd.jl`). In double precision the residuals of `red7.jl` have errors up to 3e-7 at random points (against 300 bits), in double-double 1e-22 or less, and the time is only 2.4 times larger (0.6 ms against 0.25 ms; Jacobian 0.5 ms), because most of the time is memory management. `lmd` takes the residuals from double-double and the derivatives from double precision.
**Search** [N]. `rs7.jl`, opening 5: 90 zeros in 11,699 starts, 240 s; all openings: 21 in 10,465 (openings 2 and 4 once each among the first 85 zeros). The test with free marks (`FM=1`, 12 unknowns) gave 85 zeros in 140 s before that.
**Two kinds of zeros** (`z7.jl`, `logs/z23_1b.log`). In about half of the zeros the nodes y_1 and y_0 of W_1 and W_0 are equal, for every x_1. They belong to a separate component; the one that was built is not admissible (the multiplication row of W_0 does not vanish at W_1). The other zeros have y_0 different from y_1. The first of these that was tried gave the method.

## 3. Changes of the general program for the words of E8, Section 6

**Programs.** `redk.jl`, `rsk.jl` (E8): all in double precision. `rsd.jl`: residuals in double-double. `redp.jl`, `rsp.jl`: angles instead of functionals with leading coefficient 1 (below). `redq.jl`, `rsq.jl`: the same equations, split into chain, free levels and top stages, with a Jacobian that uses the parts separately. `redl.jl`, `rsl.jl`: the coordinates of W_k are unknowns; damped Newton iteration `nle`. All have the same zeros; the output files have the unknowns of `redk.jl`, so that `hpk.jl` and `build12.py` can be used.
**Equations.** For W_k: X = the functionals in T(k) that kill J U (dimension k-1), U = U(e-1) before W_k. W_k = z.X with a unit vector z; equations z.X((s-y_k) .) = 0 on U, divided by the norm of X, X s on U. `redp.jl`, `redq.jl`: z is the vector for which this is smallest (three equations). `redl.jl`: z is unknown for k >= 3 (k+1 equations, k-1 homogeneous unknowns). The chain equation is divided by the norm of psi_(k+1) J on the polynomials killed by T(m).
**Rounding** (`tacc.jl`, TTt): the residuals have errors of 1e-9 to 3e-4 in double precision, and the derivatives up to 1.5%. They come from the orthonormal bases of the T(k) and from the free levels, not from the top stages (E8 says the opposite for `redh.jl`). In `cpl` the first entry x + |x| of a reflection was computed with cancellation; this is corrected in `redl.jl`.
**Damped Newton iteration** `nle` (least-norm steps, natural monotonicity test, invariant under linear transformations of the equations): **no improvement.** For the word t, K = 11, the factors stay near 1e-3 (`pth.jl`): the residuals are smooth, but along the Newton step they are linear only over distances of about 1e-3 of the step, also after all sign changes of the bases had been removed (`sold`). The reason is probably the elimination: the kernels of functionals that are small on U change fast.
**Independent or all equations.** E8, Section 2, replaced the 2 dim U values of each W_k by the three independent ones, because the rotation of the space of these values "acts like an additional damping". The programs that found the methods of orders 26 to 30 (E6, E7) used all values. So this damping may be useful. `FORM` in `redq.jl`: `proj` (three independent equations), `tls` (all k+1 values of z.X), `fit` (all 2(k+1) values, as in E7).
**All equations at once, many starts** [N]. `redq.jl` needs 1.5 ms (Tt) and 2.7 ms (TTt) for a Jacobian instead of 4.3 and 10 ms (`redk.jl`, `redp.jl`, measured with `tp.jl`, `td.jl`, `tacc.jl` on a loaded machine), a residual in double-double 0.7 ms. `rsq.jl` makes about 10 to 20 starts per second. Word t, K = 11 (order 25 with 71 stages; a known case): one zero after 145 to 600 starts, about 60 s, for all three forms of the equations (`logs/r1, r2, r3, r10.log`). The search by groups with the same program is not better. Computing only the chain in double-double for the Jacobian is too slow (9.5 ms).
`redl.jl` is badly scaled at some zeros of `redq.jl` (functionals W_k with large coefficients: singular values up to 3e6); high precision therefore uses `redq.jl` with `FORM=fit` (`hpl.jl`).
*Not evaluated yet:* Broyden updates (`BROY` in `dd.jl`; the number of starts per second did not change) and n and W' of the top triple together (`TRI=1`); see the test jobs in Section 5.
**Word Tt, K = 11** (known case): no zero with `rsq.jl`, all equations at once, in about 3,000 starts (210 s) for each of the three forms. So `rsq.jl` is validated only for the word t. The search by groups in double precision (`rsk.jl`, E8) found a zero for Tt in 480 s.

## 4. Continuation from one first part to another (suggested by the supervisor; `contk.jl`)

*Idea.* Same I: the marks move on a line to the new ones; an additional mark (K+1) comes from infinity (a/m from 1e-7 to its value). Least-norm Newton steps, random moves inside the solution set that improve the condition.
*So far no path was completed, and the test is not conclusive:*
1. Tt, K = 11 to 12, from the method C26a_1 (order 26), three versions of the equations: the best path in the output that was read reached 6% of the way, most stopped at once. This zero is a bad starting point: the chain equation was not normalized in `redk.jl`, and at the zero psi_6 J nearly vanishes on the polynomials killed by T(5), so the normalized equation has a singular value of 2e6 to 6e6.
2. t, K = 11 to 12, from a zero of `rsq.jl`, with `redl.jl`: no step; least singular value 5e-10 (bad scaling of `redl.jl`, Section 3).
3. The same with `redq.jl`, `FORM=fit`, and the known rank: running (`logs/ct3.log, ct4.log`), no result yet. A line "REACHED" is a success.
If (3) works, repeat it for Tt from a new zero of `rsq.jl`, then use it for TEPt, K = 13 to 14 (orders 30 and 31), as soon as one zero exists; there I = 8 for both. If (3) fails, drop the idea.

## 5. State, jobs, commands

**Jobs on the workstation,** folder `rk_explicit9`; the PIDs are process groups, also in `pids.txt`; one core each, 3 GB cap. Started 2026-12-08, 14:41 to 14:44. The searches end after 20,000 s (about 20:15 to 20:17), the pipelines after 23,000 s at the latest (about 21:07). All equations at once, opening 5 (`piped.sh`: search, high precision, tableau, both tests; next random seed if a step fails).

| tags | PIDs | cores | word, K | order, stages |
|---|---|---|---|---|
| H29a, b, c | 3695086, 3695092, 3695096 | 9, 10, 11 | TTt, 13 | 29 with 95 |
| I29a, b | 3702041, 3702046 | 18, 19 | TTt, 13 | 29 with 95 |
| H29d, e, f | 3696609, 3696614, 3696620 | 12, 13, 14 | TEt, 13 | 29 with 94 |
| I29c | 3702051 | 20 | TEt, 13 | 29 with 94 |
| H30a, b | 3696626, 3696632 | 15, 25 | TEPt, 13 | 30 with 100 |
| I30a, b | 3702057, 3702063 | 29, 31 | TTTt, 13 | 30 with 101 |
| I31a | 3702069 | 50 | TEPt, 14 | 31 with 107 |
| I28a | 3702080 | 52 | TEp, 12 | 28 with 88 |

First state (150 s): 1,100 to 1,400 starts each for TTt, no zero, smallest residual 9e-6.
Tests that end by themselves before 15:15: r4, r5, r6 (3693067, 3693074, 3693080; cores 21, 22, 24; word Tt, FORM = fit, tls, proj), s3, s4 (3694307, 3694315; cores 53, 60; Tt with TRI=1), u1, u2, u3 (3698088, 3698094, 3698099; cores 26, 28, 51; t with Broyden updates), u4 (3698107; core 23; Tt, Broyden), y25 (3700638; core 8; see below), ct3, ct4 (3700643, 3700648; cores 16, 17; Section 4). x25a and n4 (3664031, 3685283) share core 52 with I28a until about 14:50.
Free cores afterwards: 8, 16, 17, 21 to 24, 26, 28, 48, 49, 51, 53, 60.

**High precision for `rsq.jl` (`hpl.jl`) is not validated completely.** For the first zero of word t it converged (1.2e-70, 4.7e-123; rank 11 as counted), and then stopped because the variable name DD was used twice. This was corrected at 14:45, after the last look; the job y25 reads the corrected file for its next zeros (`logs/y25_?.hp0.log, .build.log, series_*, forest_*`; order 25 with 71 stages, a known case). **Look at y25 first.** If a pipeline found a zero but a later step failed, the zero is still in `data/TAG_k.jsonl`: use `postl.sh`.

The scripts `runH.sh`, `runI.sh` and the commands in `pids.txt` give all parameters (FORM, RR). Still running from E7: Q32a, Q32b (cores 63, 27), g14e (core 30). All pipelines C of E8 were stopped (about 2,000 s; no zero except the control).

`./look9.sh H I` (on the workstation, in the folder) shows all pipelines. A method is `methods/erk<order>_<stages>_<tag>_<k>.txt` there.

    ./jl.sh CORE 4000 logs/a.log rs7.jl 5 marks.txt 2 data/a.jsonl 3600;  ./jl.sh CORE 600 logs/z.log z7.jl data/a.jsonl;  ./post7.sh CORE a "1 2 3"       # order 23; choose lines with y_0 different from y_1
    FORM=fit RR=1.2 ./piped.sh CORE TAG TTt 5 13 data/marks13_A1.txt 1 95 data/k13_A1.json data/s31_p16_first.txt 20000
    RR=1.2 ./postl.sh CORE TAG "1 2" STAGES data/FIRST.json data/SEED.txt      # zeros of rsq.jl in data/TAG.jsonl; RR as in the search

After a success: copy `methods/erk<order>_<stages>_TAG_k.txt` to `methods/erk<order>_<stages>_a.txt` here, with `data/TAG_k.jsonl, TAG_k.json` and the logs; then from the root

    python3 realization/checks/tools/forest_random.py realization/moderate/explicit9/methods/FILE STAGES ORDER 7 110
    python3 realization/checks/tools/series_test_own.py realization/moderate/explicit9/methods/FILE STAGES ORDER

**Next steps.** 1. y25, then the pipelines H, I. 2. The test runs for Tt: if `rsq.jl` finds no zero there in 600 s, compare it with `rsk.jl` on the same word before drawing conclusions from failures for e >= 13; `GR=1,2,3,4,5,6 TRY=10` gives the search by groups. 3. Section 4, item 3. 4. Use the free cores for the variant that is best for Tt. 5. A reduction by hand as in Section 2 for e = 11, 12 (there F is fixed, here it depends on the free stages; not done). 6. Not programmed: order 32 with 113, order 29 with 93 (E8, Section 8).

**Before running:** copy the unchanged programs and data of `../explicit8`, `../explicit7`, `../explicit6`, `../explicit5` (lists there) and `openings.json` from `../explicit20to22/data`.

**To commit:** `NOTES.md`; `methods/erk23_60_a.txt`; programs `red7.jl, rs7.jl, hp7.jl, z7.jl, t7.jl, post7.sh` (order 23), `dd.jl, redq.jl, rsq.jl, hpl.jl, piped.sh, postl.sh, runH.sh, runI.sh, look9.sh, contk.jl, tq.jl, tacc.jl, dg.jl`, `game.jl, red.jl` (changed copies: the interval RR of the basis); `data/g23_1.jsonl, g23_1.json, z23_1.jsonl`; `logs/`. May be left out (no result or replaced): `redp.jl, rsp.jl, rsd.jl, redl.jl, rsl.jl, td.jl, tp.jl, tl.jl, tn.jl, tnl.jl, tacl.jl, tz.jl, pth.jl, runD.sh, runF.sh, ll.sh, hpk.jl`. Not `tmp/`, the other files of `data/` and the copies of unchanged programs.
Attributions: second parts after M. Moenius (doi:10.5281/zenodo.24887326), reflected seeds after ChatGPT (`cgpt/order27`); see `THIRD_PARTY.md`. The control of `nle` follows P. Deuflhard, Newton Methods for Nonlinear Problems (Springer, 2004); written from memory, the book was not consulted.
**Compute rules not kept:** several times two short jobs ran on the same core for up to a minute or two (cores 50, 52, 53).
