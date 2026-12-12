# Orders 24 and 31 with 65 and 109 stages; reduced equations for second parts that start with the openings of `../explicit20to22`

Date: 2026-12-08. Continues `../explicit6/NOTES.md` (E6), whose notation is used. Work in progress. Numerical; nothing is certified here. The existence of the method of order 24 with 65 stages was proved later (`../../checks/orders24_25_exact/`). The derivations were not checked by anyone else.

**Current status (2026-12-12):** the stage counts here are those of 2026-12-08; current best methods: `../../../README.md`. "Work in progress" and the jobs described here as running are the state of 2026-12-08. The series continues to `../explicit32/NOTES.md` (2026-12-10) and then `../../diag32/`, `../../explicit33/` and `../../explicit34/` (2026-12-11/12; FINDINGS 193, 203, 219).

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.

## 1. Results [N]

| order | before | here | K, e | X1, R0 | file | `forest_random.py` through p; at p+1 | `series_test_own.py` through p; at p+1 |
|---|---|---|---|---|---|---|---|
| 24 | 66 (E5) | **65** | 10, 11 | 26, 29 | `methods/erk24_65_a.txt` (removed 2026-12-12; kept copy `search/solutions/s65_p24_cgpt.txt`; see realization/cleanup/METHODS.md) | 1.7e-63; 0.33 (seed 7, 110 digits) | 5.1e-64; 6.1e-7, 7.4e-7, 620 |
| 31 | 113 (ChatGPT, `cgpt/order31`) | **110** | 14, 14 | 49, 47 | `methods/erk31_110_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 9.7e-50; 2.0e-10 (seed 7, 110 digits); 4.1e-49; 2.0e-10 (default seed) | 4.8e-37; 0.002, 0.045, 4.9e5 |
| 31 | 113 | **109** | 14, 14 | 48, 47 | `methods/erk31_109_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 7.4e-55 at order 31; 3.5e-11 at 32 (seed 7, 110 digits); largest 3.2e-54; 3.2e-11 (default seed) | 1.5e-35; 1.2, 0.059, 2.4e8 |

max abs a, b: 9.1e12, 2.6e5 (order 24); 1.2e20, 1.8e9 (110 stages); 1.5e22, 2.4e9 (109). At order 31 the large coefficients cost 25 to 45 of the 80 stored digits.
110 stages: first part `k14_D1`, job `P31a` of E6 (`sp11.jl`, start 15,453, 584 s). 109 stages: first part `k14_E1`, job `Q31b` (`sp11.jl`, random seed 22, start 1,913, 79 s).

**First part K = 14 with X1 = 49 confirmed:** all 141,083 trees through order 15; largest defect of the dense output 1.07e-59 (`k14_D1`) and 7.64e-61 (`k14_D4`), at the marks 7.6e-70 and 1.8e-70 (`logs/k14_D?.tree.log`).
**X1 = 48** (`k14_E1`, seed of order 16 with 31 stages; `fpt.jl` with random seed 102, start 297): all 141,083 trees, largest defect 1.12e-54 (dense output), 5.5e-69 (marks). The program ends with an AssertionError because its threshold is 1e-55; with max abs a = 7.7e8 this is taken as rounding (`logs/k14_E1.tree.log`).

## 2. Triples of stages at a change of level [P, short argument; not checked by anyone else]

Let g be the last stage of order H-1, W and W' the next two stages (order H), with nodes y_g, y, y'. Before g: F = U(H-2), S = U(H-1), Z = U(H). Let dim F >= 2, and let the three nodes be distinct.
**Claim.** WJ = 0 and W'J = 0 on all of S, and g = W(s-y) on S up to a factor and earlier rows.
*Proof for W* (as in E6, Section 5, there with dim F = 1). On S, WJ = k g and W(s-y) = l g. For f in F: g(Jf) = 0, g(sf) = y_g g(f), and sJf = J(sf) + J^2 f gives (y-y_g) k g(f) = 0. g does not vanish on F, so k = 0.
*Proof for W'.* On S, W'J = k W + k' g and W'(s-y') = l W + l' g, with g = W(s-y). The same identity gives k W((s-y')f) + k' (y_g-y') W((s-y)f) = 0 for all f in F. If W and Ws are independent on F, then k (y'-y) = 0, so k = 0, and then k' = 0. QED
(W and Ws dependent on F would leave an element of F after W; this case was not examined. For y' = y_g there is a second solution, with k' not 0. A least-squares iteration on the original equations can converge to it. It needs one more condition from the repeated node.)

**Consequences.** Let A be the functionals on Z that kill JS, and R = S/JF. W, W' are in A; for n in A write zn for the functional n(s .) on R. JF is killed by n and zn for every n in A.
From (z-y')W' in <W, zW> follows W = (z-y')n and W' = (z-r)n for one n in A with zn in A. So after the three stages
**U(H-2) = 0, U(H-1) = the elements of S killed by n, zn, z^2 n, U(H) = the elements of Z killed by n, zn.**
Only n is visible. One parameter (y') is hidden. The nodes satisfy (z-y_g)(z-y)(z-y')n = 0 on F: two linear conditions on the coefficients of a cubic, if dim F = 2. The cubic must have three real zeros; this has to be checked for each solution.

*First triple of the openings* (orders 8, 9, 9; F = <u, b>, S = U(8), dim R = 3): U(8) = <Ju, Jb> for all nodes, and U(9) = G + <c>, G = <Ju, Jb, J^2 u, sJu, J^2 b>, with c in U(9)/G free: two visible parameters.
[N] `tmp/t2.jl`: two random choices of the nodes for each of the six openings; dimensions 0, 2, 6; U(8) contains <Ju, Jb> and U(9) contains G up to 1e-9 to 1e-5 in double precision.

**The second triple is special** [P; N: exactly singular in 300 bits, `chkn.jl`]. S = S6 = G + <c>, dim A = 4, dim R = 4. The classes of u, b, su span U(9)/G, so c can be taken as a combination of them, and then Jc is in S6 as well. So A, as functionals on R, has rank 3 only: one functional n0 in A vanishes on S6. Therefore n has to satisfy one linear condition (zn in A), and zn is determined only up to a multiple of n0. Both together give three visible parameters, as counted.
**Mistake in the first version of `red11.jl` and `red12.jl`:** they solved the singular 4 x 4 system for zn. The result was governed by rounding errors (zn = a large multiple of n0); this was the unexplained zero singular value. The 3,000 starts of `rs11.jl` (`b24a`) are worthless. Corrected in `pair` (`red11.jl`). `red.jl` (order 23) does not use this inverse.
**Accuracy.** The bases of the openings were computed in double precision with errors up to 1e-7; now they are computed with 300 bits and rounded (`openingr`). The runs `a1`, `a2` (Section 3) used the old bases. Their small residuals (2e-10 to 5e-9) may be zeros that could not reach the threshold 1e-10; they were not stored.

*Top level.* If W, W' are the first two top stages W_(m), W_(m-1), m = nW-1, the conditions are n in T(m) and (z-r)n in T(m-1), T(k) = <psi_0, .., psi_(k-1), psi_1 J, .., psi_k J>. The node x_1 does not occur in any equation.

## 3. Order 23 with 60 stages

`red.jl`, `rs.jl`: unknowns d, a, x_2..x_6, c (two parameters), r, y_2: 11. Independent equations [H]: 10 (psi_5 J on the last element 1; W_3 1; n in T(4) 2; W_2 3; psi_1 J J 2; psi_0 J 1). With the hidden parameters y_18, y_3, x_1 this agrees with the surplus 4 of E6. The search of E6 had 16 unknowns and 12 equations.
State: more than 51,000 starts (`a1`: opening 5, 28,500 so far; `a2`: all openings, stopped at about 23,000), no residual below 1e-10. `a1` has several between 2e-10 and 6e-9; they were not examined and may be singular or inadmissible points. The solver could not be validated on a known solution, because none exists for this structure.

**Further elimination** [P, short; not implemented]. JG does not depend on c, so W_3 in T(3) is determined by the chain alone. W_2 in T(2) has to kill J^2 F and J(s-y_2)F, F = <Ju, Jb>, which are fixed spaces: y_2 is a zero of a quadratic polynomial that depends only on the chain, and so is W_2.
Let W_2(J f0) = 0, f0 in F. Then psi_1(J^3 f0) = 0 is a second condition on the chain alone. The remaining element h of U(9) satisfies linear conditions (W_3, W_3 s, W_3 J, W_2, W_2 s, W_2 J, psi_1 J^2, and one from psi_1 J, psi_1 J s on J f0): two equations for its existence. Then n in T(4) kills J(G + <h>), and n(h) = n(sh) = 0: two equations; r follows from a linear system.
Total: six equations in d, a, x_2..x_6.
**This program was not written:** the command that contained it was refused by the permission check (Section 7).

## 4. e = 11 with 29 stages before the chain: order 24 with 65, order 25 with 71 stages [H]

Orders 8, 9 (3), 10 (4), six top stages, w = 5. Three triples: (16', 17', 18'), (19', 20', 21'), (23', W_5, W_4); 22' is a single stage with two parameters.
`red11.jl`, `rs11.jl`: 17 unknowns for K = 10 (d, a, x_2..x_6; 2 for c; 3 for the second n; 2 for 22'; r, y_3, y_2), 11 independent equations, so a surplus of 6, and 10 with the four hidden parameters, as in E6. The first search was wrong (Section 2).
**After the correction** (`rsx.jl 11`): three zeros for K = 10, all with opening 5: start 1,325 of `s24b` (64 s), start 285 of `s24c` (more patience), one in about 5,400 starts of `s24a`. The first one has rank 11, as counted, all nodes of the triples real, least distance of the nodes 0.014, and gave the method of Section 1. The other two were not built.
K = 11 (order 25 with 71): **one candidate,** `s25c` line 2 (opening 5, start 1,271, residual 9e-13, rank 11, all sizes normal); high precision, build and tests are running (`postx.sh`, tag `s25c_2`). Line 1 of `s25c` is a false zero (norm of W_2: 7e7; Section 5). None in about 16,000 starts of `s25a`, `s25b`.

## 5. e = 12 with 34 stages before the chain [H]: orders 26, 27, 28 with 76, 83, 89 stages

Orders 8, 9 (3), 10 (4), 11 (5), six top stages, w = 6: 15+13+6 = 34, one less than with the seed of order 12. For e = 13 the same pattern gives 41, no gain.
*Structure* (`red12.jl`): triples (16', 17', 18'), (19', 20', 21'), (23', 24', 25'), (28', W_5, W_4); single stages 22' (2 parameters), 26' (1), 27' (2).
In the third triple A has dimension 4 and R dimension 5, and zn in A is one condition: n has two visible parameters. In the fourth one A and R have dimension 5; W_4 in T(4) is determined by J U(11) = 0 (7 conditions, 8 coefficients), n follows from (z-r)n = W_4, and n in T(5) gives two equations.

| | number |
|---|---|
| visible parameters of the free stages | 2+3+2+2+1+2 = 12 |
| d, a, x_2..x_I | 8 (K = 11, 12), 9 (K = 13) |
| r, y_3, y_2 | 3 |
| equations: n in T(5); psi_6 J on the last element; W_3; W_2; psi_1 J J; psi_0 J | 2+1+3+3+2+1 = 12 |

So the visible surplus is 11 for K = 11, and 16 with the four hidden nodes and x_1, the same as from u_H - 2u_(H-1) + u_(H-2).
*Checks* [N, 300 bits, `chkr.jl`, openings 5 and 2, one random point each]: the derivative of U(10), U(11) before 28' has rank 12 (17 unknowns, 5 of them scalings), and rank 7 after 22'; zn = n(s.) and the inclusions JF, sF, F in S hold to 1e-84; A on R has full rank in the third and the fourth triple. The rank 12 of the equations can only be checked at a solution. No forced repeated node was seen, but only a build decides.
*False zeros.* The first searches gave two zeros for K = 11 in which W_2 has the norm 4e10 and 4e8 on U(11): its coefficients grow without bound, and the residual was divided by this norm. Now the factor is sqrt(1/norm^2 + 1) (`dn` in `red11.jl`). In high precision the first one converges only linearly (residual 4e-51 after 117 steps), so it is a degenerate point. About 25,000 starts with the old factor gave nothing else.

## 6. Order 24 with 64 stages (e = 11, orders 8, 9 (2), 10 (4), six top stages): what is known

1. *The first stage of order 10 has a free node* [N, `chk64c.jl`, `shift.py`, opening 5 (and 2 in `chk64c.jl`)]. The count u_10 - 2u_9 + u_8 = 0 is too small: J U(9) + (s-y) U(9) has dimension 9 for every y. The functional is f'(0) + y k n0, with n0 of Section 2 and a constant k. It leaves U(8) = F = <Ju, Jb> and cuts U(9) to G = F + JF + sF; the dimensions u_8, u_9, u_10 are 2, 5, 9 [N].
2. *No free row of order 10* [N]. U(8), U(9) are now J applied to U(7), U(8) after the opening, and one functional on U(10) vanishes on G + JG + sG (dimension 8). But the combination of existing rows with this functional does not have order 10: relative defect 0.003 on 200 random words. (With a free row four stages would be enough for each further level.)
3. *The next stage of order 10.* For a general node only the functional of item 2 is left, which does not cut U(9). Another one exists only for special nodes. They are 0, p and w, the zeros of g, for all six openings [N, 120 digits, `special.py`], and p and w are nodes of 12' to 15'.

So this sequence needs a repeated node p or w, with at least one more equation (the row of multiplication has to vanish at the earlier stages with this node), or another order of the stages. Not examined further. An order 9 stage after item 1 gives the orders of the 65-stage method again.

## 7. State and commands

**Refused by the permission check** (2026-12-08): one command that wrote `red7.jl` and `rs7.jl` (Section 3), copied the folder to the workstation and ran a test of 20 s there in the foreground on an occupied core. Reported to the supervisor; not repeated in any form.
Compute rules not kept: two short tests (`tmp/t1.jl`, `tmp/t2.jl`) ran in the foreground of ssh, the second one on the core of the running job `a1`.

**Jobs on the workstation,** folder `rk_explicit7`, PIDs (process groups) in `pids.txt`, all with time limits:

| log | what |
|---|---|
| `logs/t26a, t26b, t26c, t26d.log` | order 26 with 76; 14,000 s |
| `logs/t27a .. t27d.log` | order 27 with 83 |
| `logs/t28a .. t28d.log` | order 28 with 89 |
| `logs/s25a, s25c, t25d.log` | order 25 with 71; the first two with the old factor |
| `logs/s25c_2.hp0.log, s25c_2.build.log, series_erk25_71_s25c_2.log, forest_erk25_71_s25c_2.log` | **order 25 with 71: candidate;** the method would be `methods/erk25_71_s25c_2.txt` there |
| `logs/s26a_1.*, s26a_2.*` | `postx.sh` for the two doubtful zeros of order 26 |
| `logs/Q32a, Q32b.search.log`, then `.hp0`, `.build`, `series_*`, `forest_*` | order 32 with 115; 20,000 s |
| `logs/g14e.log` | K = 14 with X1 = 47; 19,000 s |
| `logs/a1.log` | order 23 with 60, `rs.jl` with the old bases; 3,600 s |
| `logs/g14b.log` there | more first parts with X1 = 48 |

A line "zero t ..." in `t*.log` is a candidate (line N of `data/TAG.jsonl`). Continue with, for example,

    ./postx.sh CORE t26a "1 2 3" 76 data/k11_C1b.json ../../../search/solutions/s19_p12_realization_smallcoef.txt
    ./postx.sh CORE t27a "1 2 3" 83 data/k12_B1.json ../../../search/solutions/s25_p14_realization_minerr.txt
    ./postx.sh CORE t28a "1 2 3" 89 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt
    ./postx.sh CORE t25d "1 2 3" 71 data/k11_C1b.json ../../../search/solutions/s19_p12_realization_smallcoef.txt

`postx.sh`: high precision and the nodes of the triples (`hpx.jl`, the hidden node of each triple is chosen for real and well separated nodes), tableau (`build12.py`), both tests. For zeros of `rs.jl` (order 23) this step is not written.

    GEO=0 R1=3e-3 julia sp11.jl 16 14 14 10,11,11,12,12,12,13,13,13,13 5 data/marks14_E1.txt 100000000 21 out.jsonl 20000      # order 31 with 109
    julia rs.jl 5 10 marks.txt 1 out.jsonl 3600;  julia rsx.jl 11 all 10 marks.txt 2 out.jsonl 7000      # order 24: data/s24b.jsonl

Programs not listed below are unchanged copies from E6.
**To commit:** `NOTES.md`, `search/solutions/s65_p24_cgpt.txt, erk31_109_a.txt, erk31_110_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), programs `red.jl, rs.jl, red11.jl, red12.jl, rsx.jl, hpx.jl, postx.sh, chk.jl, chkn.jl, chkr.jl, chk64c.jl, shift.py, special.py`, `data/P31a.*, Q31b.*, k14_E1.json, g14a_1.jsonl, marks14_E1.txt, marks12_B1.txt, s24b.jsonl, s24b_1.json`, `logs/` (all files). Not `rs11.jl, chk64b.jl, free10.py` (replaced by `rsx.jl, chk64c.jl, shift.py`), `tmp/`, `__pycache__/`.
Attributions: second parts after M. Moenius (doi:10.5281/zenodo.24887326), reflected seeds after ChatGPT (`cgpt/order27`); see `THIRD_PARTY.md`.
