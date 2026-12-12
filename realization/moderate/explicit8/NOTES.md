# Orders 25 to 28 with 71, 76, 83, 89 stages; one reduced system for all e >= 11; order 24 with 64 stages

Date: 2026-12-08. Continues `../explicit7/NOTES.md` (E7) and `../explicit6/NOTES.md` (E6), whose notation is used. Work in progress. Numerical; nothing is certified here. The existence of the methods with 71, 76 and 83 stages was proved later (`../../checks/orders24_25_exact/`, `../../checks/orders26_27_exact/`). The derivations were not checked by anyone else.

**Current status (2026-12-12):** the stage counts here are those of 2026-12-08; current best methods: `../../../README.md`. "Work in progress" and the jobs described here as running are the state of 2026-12-08. The series continues to `../explicit32/NOTES.md` (2026-12-10) and then `../../diag32/`, `../../explicit33/` and `../../explicit34/` (2026-12-11/12; FINDINGS 193, 203, 219).

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.

## 1. Results [N]

| order | before | here | K, e | X1, R0 | file in `methods/` | `forest_random.py` (seed 7, 110 digits) through p; at p+1 | `series_test_own.py`, three systems, through p; at p+1 | max abs a, b |
|---|---|---|---|---|---|---|---|---|
| 25 | 72 (E6) | **71** | 11, 11 | 31, 29 | `search/solutions/s71_p25_cgpt.txt` | 1.6e-55; 1.1e-7 | 1.1e-61, 2.7e-60, 8.3e-55; 1.9e-6, 4.9e-6, 4.1e-3 | 1.7e20, 1.8e3 |
| 26 | 77 (E6) | **76** | 11, 12 | 31, 34 | `search/solutions/s76_p26_cgpt.txt` | 7.2e-55; 17 | 4.0e-58, 2.4e-57, 8.6e-52; 4.4e4, 4.6e6, 2.4e12 | 1.0e19, 1.0e6 |
| 27 | 84 (E6) | **83** | 12, 12 | 37, 34 | `search/solutions/s83_p27_cgpt.txt` | 9.5e-56; 1.1e-8 | 5.3e-60, 9.4e-60, 3.2e-54; 7.8e-8, 1.2e-7, 1.3e-4 | 1.6e17, 1.3e7 |
| 28 | 90 (E6) | **89** | 13, 12 | 42, 34 | `erk28_89_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 2.8e-50; 1.9e-8 | 2.7e-53, 3.0e-51, 5.6e-44; 1.9e-2, 1.7e-2, 1.9e4 | 3.8e25, 1.0e6 |

80 digits are stored. The programs are those of E7 (`rsx.jl`, `hpx.jl`, `build12.py`, `postx.sh`), all with opening 5. First parts and seeds as in E7, Section 7.

| method | search (E7) | start | zero, high precision |
|---|---|---|---|
| `erk25_71_a` | `s25c`, random seed 4 | 1,271 | `data/s25c.jsonl` line 2, `s25c_2.json` |
| `erk26_76_a` | `t26c`, seed 13 | 576 | `data/t26c.jsonl` line 1, `t26c_1.json` |
| `erk27_83_a` | `t27d`, seed 14 | 488 | `data/t27d.jsonl` line 1, `t27d_1.json` |
| `erk28_89_a` | `t28b`, seed 12 | 1,123 | `data/t28b.jsonl` line 1, `t28b_1.json` |

All four zeros have the counted rank (11 for e = 11, 12 for e = 12) and converge quadratically in high precision. So the correction of the factor in E7, Section 5 (functionals whose coefficients grow without bound are no zeros) was enough; the earlier false zeros did not return in these runs.

## 2. One program for all e >= 11 with a tight top level (`redh.jl`, `rsh.jl`, `hph.jl`; replaced by Section 6, except for `L1=1`)

**Sequence.** Every level ends when one element is left in U(H-2), so that the last stage of order H-1 and the first two of order H form a triple (E7, Section 2; before the last stage of order H-1 the space U(H-2) has dimension 2):
8, 9 (3), 10 (4), 11 (5), 12 (5), 13 (6), 14 (6), ..., and nW = floor((e+1)/2) top stages.

| e | R0 | nW, w | surplus | visible unknowns | independent equations | homogeneous groups in `redh.jl` |
|---|---|---|---|---|---|---|
| 11 | 29 | 6, 5 | 10 | 17 (K = 10) | 11 | 3, 4, 2, 1 |
| 12 | 34 | 6, 6 | 16 | 23 (K = 11) | 12 | 3, 4, 2, 3, 1, 2, 1 |
| 13 | **40** | 7, 6 | 27 | 35 (K = 13) | 14 | 3, 4, 2, 3, 1, 2, 5, 2, 3, 2 |
| 14 | **46** | 7, 7 | 36 | 44 (K = 13) | 15 | 3, 4, 2, 3, 1, 2, 5, 2, 3, 4, 1, 2, 3, 2 |
| 15 | 53 | 8, 7 | 51 | 60 (K = 14) | 17 | 3, 4, 2, 3, 1, 2, 5, 2, 3, 4, 1, 2, 3, 6, 2, 3, 4, 3 |

The counts [H] agree: visible unknowns - equations = surplus - (number of triples) - 1 (x_1); `count13.py`, `logs/count13.log`.
E7, Section 5, says that for e = 13 the same pattern gives 41, no gain. **This is wrong;** it gives 40.

*A triple between free levels* (orders H-1, H, H): F = U(H-2) (dimension 2), S = U(H-1), Z = U(H), A = the functionals on Z that kill JS, R = S/JF; dim A = u_H - u_(H-1), dim R = u_(H-1) - 2. n and zn are in A. If dim R = dim A, n is free in A; if dim R = dim A + 1, this is one linear condition. After it: U(H-1) = JF + the elements of R killed by n, zn, z^2 n; U(H) = Z cut by n, zn.
*Top triple* (m = nW-1): W' in T(m-1) kills JS (2(m-1) - dim S homogeneous parameters), (z-r)n = W', n in T(m): two equations in all. For even e one more: psi_(m+1) J on the last element of U(e). W_(m-2), ..., W_2: three equations each; psi_1 J J: two; psi_0 J: one.

**Independent equations only** (`fitn`). The W_k are fitted to 2 dim U conditions, of which three are independent. The first versions used all 2 dim U remaining values; the rotation of the three-dimensional space of these values then enters the Jacobian and acts like an additional damping, and the rank off the solution set is much larger (33 at e = 13). Now the three coordinates are used: 14, 15, 17 equations for e = 13, 14, 15.
**Accuracy** (`th.jl`, `prec.jl`, comparison with 300 bits) [N]. Derivatives are correct. In double precision the residual has relative errors of 1e-8 to 1e-5 at typical points for e = 13, 14, and up to 0.3 where one of the functionals W_k is nearly 0 on U(e-1) (sizes 1e-8). The digits are lost in the top stages, one after the other; the psi_k and the free stages are accurate.
**Speed.** Complements by Householder reflections with a fixed sign, tridiagonal products: one Jacobian 0.8 ms at e = 11 (before 7 ms), 3.5 ms at e = 13 (before 7.6 ms).

## 3. Order 24 with 64 stages: the sequence 8, 9, 9, 10, 10 is impossible for the six openings [N] (`rep64.py`, `rep64b.py`, `logs/rep64b.log`)

E7, Section 6: after 8, 9, 9, 10 a second stage of order 10 that cuts U(9) exists only for the nodes p, w of 12' to 15' (or 0). With such a node its multiplication row has to vanish at the two earlier stages with this node.
1. The rows of order >= 9 leave two entries at these stages that cannot be removed. There are two new functionals. The first one does not cut U(9); its entries are A v with a fixed vector v (A depends on the nodes of 16' to 19'). So one equation is left: the component of the entries of the second functional outside v has to be 0.
2. **This component is a constant that is not 0.** Scaled by the value of the functional on a fixed element, it agrees to 15 digits for two random choices of the nodes of 16' to 19' and of the hidden parameters, for p and for w, and for both orders of the nodes of 12' to 15', in all six openings. (With p and w exchanged one choice each was computed; the value is not 0 either.)

So no choice of the parameters helps, and every sequence that begins with 8, 9, 9, 10, 10 is excluded, also for larger e. A stage of order 9 after the first one of order 10 gives the orders of the method with 65 stages again. With the first parts and openings used here, order 24 with 64 stages would need another opening or X1(10) = 25.
Not covered: nodes of 16' to 19' that coincide with p or w.

## 4. A level may begin with two elements left in U(H-2), if H >= 12 [N] (`eig12.jl`, `lev12.py`)

Before the last stage of order H-1 in a triple: F = U(H-2) (dimension 2), S = U(H-1), Z = U(H), A = the functionals on Z that kill JS, R = S/JF. Instead of this last stage take a stage of order H at once. It needs n in A with n((s-y) .) = 0 on R: a pencil with dim A rows and dim R columns. (For JF the condition holds because (s-y)Jf = J((s-y)f) + J^2 f.)

| H | state before | dim A, dim R | nodes y for which n exists |
|---|---|---|---|
| 10 | 8, 9 (2) | 4, 4, but A on R has rank 3 (E7) | every y (no cut of U(9)); 0, p, w: impossible (Section 3) |
| 11 | .., 10 (3) | 4, 5 | none in general |
| **12** | .., 11 (4) | 5, 5 | 0, the node of the last stage of order 11, and **three new ones** |
| 13 | .., 11 (4), 12 (5) | 6, 5 | every y |
| 14 | .., 13 (5) | 6, 6 | 0, the last node, and four new ones (computed for the sequence with 11 (5); not built) |

**The three stages of order 12 exist.** `lev12.py` builds the 15 stages of an opening, then orders 8, 9 (3), 10 (4), 11 (4) with random nodes and functionals, three stages of order 12 with the three new nodes, and two more with free nodes, with all rows in 110 digits. All multiplication conditions can be satisfied, and the rows of orders 8 to 12 hold on random words to 1e-95 or better (opening 5, three choices of the parameters). The dimensions are U(10) = 0, U(11) = 4, U(12) = 9 after the three stages, with one stage less than in Section 2.
The three nodes have to be real; this is an open condition, not an equation.
*Negative:* with 12 (4) (three elements left in U(11)) level 13 has the special nodes 0, two old ones and only two new ones, but four stages would be needed.
E7, Section 2 and E6 always used triples or exactly one element; `count12.py` of E6 counts such stages with 0 parameters without saying whether the nodes are new.

## 5. Counts for all orders, and one element left in U(e-1) [H] (`count13.py`, `logs/count13.log`; `L1=1` in `redh.jl`)

With X1 = 26, 31, 37, 42, 48 (K = 10..14), I = 6, 7, 7, 8, 8. Allowed at the beginning of a level: at least one parameter; or none, with one element left in U(H-2) (triple), or with two elements and 12 <= H < e (Section 4). The word describes the levels from 10 on (Section 6).

| order | stages | known | K, e, R0 | orders after 10 (4) | word | left in U(e-1) | visible surplus |
|---|---|---|---|---|---|---|---|
| 29 | 95 | 96 | 13, 13, 40 | 11 (5), 12 (5), 13 (7) | TTt | 0 | 21 |
| 29 | **94** | 96 | 13, 13, 39 | 11 (4), 12 (6), 13 (6) | TEt | 0 | 13 |
| 30 | **100** | 102 | 13, 14, 45 | 11 (4), 12 (5), 13 (6), 14 (7) | TEPt | 0 | 22 |
| 31 | **107** | 109 | 14, 14, 45 | the same | TEPt | 0 | 22 |
| 32 | **114** | 116 was searched in E6, no method | 14, 15, 52 | 11 (4), 12 (5), 13 (6), 14 (6), 15 (8) | TEPTt | 0 | 36 |
| 32 | 113 | | 14, 15, 51 | 11 (4), 12 (5), 13 (5), 14 (6), 15 (8) | not programmed | 0 | 26 |
| 28 | **88** | 89 | 12, 13, 39 | 11 (4), 12 (5), 13 (7) | TEp | 0 | 13 |
| 29 | 93 | 96 | 13, 13, 38 | 11 (4), 12 (5), 13 (6) | not programmed | 1 | 2 |
| 28 | 88 | 89 | 13, 12, 33 | 11 (5), 12 (5) | | 1 | 0 |
| 25 | 70 | 71 | 11, 11, 28 | 11 (5) | | 1 | -3 |

*One element f left* (l = 1; orders 8, 9 (3), 10 (4), 11 (5), 12 (5), 13 (6) for e = 13). The identities of `../explicit5/NOTES.md`, Section 6, were derived again and hold here: W_1 = psi_1 J, W_2 = psi_2 J + a psi_1 J with a (x_2 - y_1) = 1 (y_1: node of W_1), if y_0 differs from x_1 and x_2.
Let G be the two elements left after W_1. Then psi_1(s J .) = 0 on G, and x_1 is an eigenvalue: psi_1(s f) = x_1 psi_1(f), psi_1(s^2 f) = x_1 psi_1(s f) for an f in G. So x_1 is not free any more, and the eigenvalue has to be real. W' = psi_(m-1) J + ... has to kill JS: one equation for e = 13.

K = 11, e = 13 (order 27 with 81) is not possible: Theorem E needs e <= K+1, and this range is sharp [Q, `../../nonlinear/build/NOTES.md`].

## 6. General program (`redk.jl`, `rsk.jl`, `hpk.jl`, `postk.sh`, `pipek.sh`)

**Words.** The levels from 10 on are given by a word; between the letters there are free stages until dim U(H-1) = 2. T: triple. E: three stages with the special nodes of Section 4. P: two elements left, dim A = dim R + 1, three stages with free nodes. t: triple at the beginning of the top level. p: top level that begins with two elements left.
"t", "Tt": e = 11, 12 (E7). "TTt", "TTTt": Section 2. "TEt": e = 13 with 39 stages, six top stages. "TEPt": e = 14 with 45. "TEPTt": e = 15 with 52. "TEp": e = 13 with 39, seven top stages, w = 6 (needed for K = 12, I = 7).

*Letter E* [P, short]. The functionals of the three new nodes span the complement of the right eigenvectors M0 u, (M1 - y M0)u = 0, for y = 0 and y = the last node. So the span is a smooth function of the parameters, also when two of the nodes are complex. No parameters.
*Letter P* [P, short]. As in E7, Section 2, all three functionals are in A for the original S, so they are n(y_1), n(y_2), n(y_3), n(y) the unique element of A with n((s-y) .) = 0 on R.
*Letter p* [P, short]. The first three top stages span a space N in A that is invariant under multiplication by s on R. W_(m-2) in T(m-2) and A is unique for e = 13. N = <W, zW, z^2 W>; zW and z^2 W are determined up to multiples of the functional in A that vanishes on R (two unknowns). Equations: invariance (2), dim (N and T(m-1)) = 2 (3 equations, one unknown), N in T(m) (1).
*Letter t with dim A = dim R + 1:* (z-r)n = W' has a one-parameter family of solutions.

| word | visible unknowns | independent equations, by groups | K |
|---|---|---|---|
| TEt | 28 | 15 = 3 (chain) + 3 (n) + 3 (W_3) + 3 (W_2) + 2 + 1 | 13 |
| TEPt | 37 | 15 = 1 + 2 + 3 + 3 + 3 + 2 + 1 | 13, 14 |
| TEPTt | 53 | 17 = 2 + 3 + 3 + 3 + 3 + 2 + 1 | 14 |
| TEp | 28 | 15 = 6 + 3 + 3 + 2 + 1 | 12 |

[N, `tk.jl`, `logs/tk1?.log, tp1?.log`: ranks, derivatives against 300 bits, invariance of the spans to 1e-85.] All agree with the counts.

**Group by group** (`rsk.jl`). A group of equations has a meaning only if the earlier ones hold (the space U(e-1) after W_4 is needed for W_3, and so on). So the groups are solved one after the other. If a group fails, the point is moved at random inside the solution set of the earlier groups, and the group is tried again.
*Validation:* order 25 with 71 (word t, K = 11): zeros after 78 starts (89 s; first version with a joint last group) and after 113 starts (113 s). The second one was built by the new chain of programs and passes `series_test_own.py` (largest defect 6.9e-51 through order 25; not stored, max abs a 2.0e23). The old solver (all equations at once, `rsx.jl`) needed 1,271 starts (282 s) and 383 starts (65 s) for its two zeros, and found none in about 16,000 starts of other runs.
*Thresholds.* With RA = 1e-8 several groups stopped at 1e-8 to 1e-6, probably because of rounding. With RA = 1e-6 alone the control "Tt", K = 11 (order 26 with 76) gave a zero after 3 starts, but **it was false:** residual 6e-8, singular values from 5e4 to 1e-9, no convergence in high precision. Now a group counts as solved if the residual is below RA = 1e-6 and the remaining Newton step is shorter than 1e-3 (`isz`). With this rule no search has been evaluated yet. The word Tt has not been validated with the new solver; the words with E, P, p have no known solution.
**What failed** for e >= 13 with the equations all at once (`rsh.jl`, words TTt, TTTt): several thousand starts, residuals stop at 1e-4 to 1e-2.

## 7. No gain for the first parts [P, short argument; counts H, `count5t.py`, `logs/count5t.log`]

If a level of a first part may begin with one element left in U(H-2) (triple), the count gives X1(13) = 41 (orders 10, 11, 12 (3), 13 (4) after the seed of order 16), X1(12) = 36 and X1(14) = 46, 47. **These structures do not exist.**
After a seed every element of S = U(H-1) vanishes at 0 and 1, so f'(0) and f'(1) kill JS and belong to A. On R, multiplication by s maps f'(0) to 0 and f'(1) to f'(1). In all these sequences the triple comes directly after one stage of each lower order: dim S = 5, dim Z = 7, so dim A = 2 and A = <f'(0), f'(1)>. This space is invariant, so n, zn, z^2 n span only two dimensions instead of three, and the nodes are 0 and 1.
In the same way a level that begins with two elements left after a seed has at most dim A - 3 new nodes (without 0, 1 and the last node): 1 instead of 3 for the orders 9, 10 (2), 11 (2), 12 (2), 13 after the seed of order 15. For the openings of the second part the node 1 is missing, and dim A is 5 or 6.
(`count5t.py` needs `count5.py` of `../explicit5` in the same folder.)

## 8. State, jobs, commands

**Not found yet:** orders 28 to 32 with 88, 94 (95), 100 (101), 107, 114 stages. Order 24 with 64: excluded for this construction (Section 3). Order 23 with 60: on hold, nothing was done; the job `a1` of E7 was left to its time limit.

**Jobs on the workstation,** folder `rk_explicit8`, PIDs (process groups) in `pids.txt`, one core each, 3 GB cap, search limit 20,000 s, started 2026-12-08 about 14:00 (`runsk3.sh`):

| tags | word, K | order, stages |
|---|---|---|
| C29a..f | TEt, 13 | 29 with 94 |
| C30a..d | TEPt, 13 | 30 with 100 |
| C31a..c | TEPt, 14 | 31 with 107 |
| C32a, b | TEPTt, 14 | 32 with 114 |
| C28a..d | TEp, 12 | 28 with 88 |
| C26a | Tt, 11 | control: 26 with 76 |

Taken over from E7, folder `rk_explicit7`: Q32a, Q32b (order 32 with 115, seeds), g14e (K = 14 with X1 = 47), a1 (see above); folder `rk_explicit6`: g14b. All other jobs of E7 were stopped after orders 25 to 28 had been found.

`./look8.sh C` (on the workstation, in the folder) shows for all pipelines: starts, groups solved, tries, zeros, high precision, build, tests. A method is `methods/erk<order>_<stages>_<tag>_<k>.txt` there. After a success: copy it to `methods/erk<order>_<stages>_a.txt` here with `data/<tag>_<k>.jsonl, .json` and the logs, then `./take8.sh erk29_94_a 94 29` (both tests from the root).

    TRY=10 STEP=.3 ./pipek.sh CORE TAG TEt 5 13 data/marks13_A1.txt 1 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000     # search, high precision, build, tests; next random seed if a step fails
    julia rsk.jl TEt 5 13 data/marks13_A1.txt 1 out.jsonl 3600;  julia hpk.jl out.jsonl 1 out.json data/k13_A1.json 0;  python3 build12.py out.json data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt method.txt 0
    julia tk.jl TEPt 13 data/marks13_A1.txt;  julia eig12.jl 13 data/marks13_A1.txt 14;  python3 lev12.py 5 1;  python3 rep64b.py;  python3 count13.py

**Next steps.** 1. Read the pipelines. If a group is never solved, look at that group: W_2 (the fourth group for TEt) was the bottleneck so far. 2. If the special words give nothing, the words TTt (order 29 with 95), TTTt (30 with 101, 31 with 108) run with the same programs. 3. Order 32 with 113: letter E at level 14, where three of four new nodes have to be chosen (not programmed). 4. l = 1 with 11 (4): order 29 with 93 (visible surplus 2). 5. `lev12.py` was run only for opening 5; `eig12.jl` for openings 5 and 2.

**Mistakes and deviations.** The first version of the group solver (tags q*) used all equations in every group because of a scope error; its logs were not used. Two processes were started for a few seconds on cores where another job of mine was running.

**Before running:** copy the unchanged programs and data from `../explicit7`, `../explicit6`, `../explicit5` (lists there), and `openings.json` from `../explicit20to22/data`.
**To commit:** `NOTES.md`; `search/solutions/s71_p25_cgpt.txt, search/solutions/s76_p26_cgpt.txt, search/solutions/s83_p27_cgpt.txt, erk28_89_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md); programs `redk.jl, rsk.jl, hpk.jl, postk.sh, pipek.sh, runsk3.sh, look8.sh, tk.jl, redh.jl, rsh.jl, hph.jl, th.jl, prec.jl, eig12.jl, lev12.py, rep64.py, rep64b.py, count13.py, count5t.py, take8.sh, jl.sh, seq.sh` (the last two with smaller memory caps); `data/s25c.jsonl, s25c_2.json, t26c.jsonl, t26c_1.json, t27d.jsonl, t27d_1.json, t28b.jsonl, t28b_1.json, A25a_1.jsonl`; `logs/` (all files). Not `tmp/`, `data/openings.json`, and the copies of unchanged programs.
Attributions: second parts after M. Moenius (doi:10.5281/zenodo.24887326), reflected seeds after ChatGPT (`cgpt/order27`); see `THIRD_PARTY.md`.
