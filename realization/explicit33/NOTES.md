# Order 33 with 122 stages (and 123) [N]

Date: 2026-12-11. One agent, reporting to the realization supervisor. Not checked by anyone else.
Labels: [P] proved; [N] numerical; [H] heuristic count; [Q] quoted (file, section).
Notation as in `../recipe_enum/NOTES.md` (R) and `../moderate/explicit5/NOTES.md` (E5): order p = K + e + 3, total = X1 + K +
R0; K: front of the first part (dense order K+1); e: front of the second part; X1: stages of the first part before its
w1 marks; I = K - w1: chain length; R0: stages of the second part before the chain. u_j = dim U(j). "Tight": as many stages
of order K (the stages T_6, .., T_1 of `fp6.jl`) as u_(K-1) before them; "loose": one more stage of order K-1 before them.
L = U(K-1) just before the T stages. z: the scaling of a stage's row in `fp6.jl`'s `rows` (last entry of the row; the
new stage is the row divided by z); "relative z" = |z| / |row|.

## 0. The current bound

`stage_bounds.md` and `README.md` (both read 2026-12-11) list no method of order 33: their tables end at order 32 (118
stages, and 115 in `../diag32/NOTES.md`). I did not find the value 186 in either file or in FINDINGS. The only stated
upper bound that covers order 33 is the general formula (2/3)p^(3/2) + 4p of FINDINGS 55, about 258 at p = 33. So I
cannot confirm "186"; whatever its source, 122 is far below it.

## 1. Result: methods of order 33 with 122 stages [N] (the recipe target)

Recipe (R Sec. 9.5 item 2(a)): 122 = 61 + 16 + 45. First part with K = 16 built on the 39-stage order-18 seed `s39_p18`
with the **tight** top level (free stages of orders 11, 12 (2), 13 (3), 14 (4), 15 (5), then T_6..T_1; X1 = 61, w1 = 7
marks, I = 9; Section 2); second part TEPt (e = 14, R0 = 45), the word and program of the 115-stage order-32 method
(`../diag32/NOTES.md`).

| file (`methods/`) | first part | zero | `forest_random.py`, through order 33 / at 34 | `series_test_own.py` (160 digits), systems 1-3, through 33 / at 34 | max a, max b |
|---|---|---|---|---|---|
| `erk33_122_A33t_1d.txt` (removed 2026-12-12; kept copy `search/solutions/s122_p33_exactA33t_1.txt`; see realization/cleanup/METHODS.md) | `k16T1` | A33t line 1 | 7.7e-70 / 1.4e-9 (seed 4711, 140 digits); 8.0e-71 / 2.4e-10 (seed 23, 150 digits) | 1.2e-60, 1.0e-60, 4.6e-54 / 6.5, 5.2, 6.8e3 | 5.6e34, 2.7e11 |
| `search/solutions/s122_p33_exactA33t_2.txt` | `k16T1` | A33t line 2 | 3.3e-70 / 3.4e-10 (seed 4711); 9.0e-71 / 3.4e-10 (seed 23) | 9.1e-61, 6.8e-61, 4.7e-54 / 6.4, 5.1, 6.8e3 | 5.5e34, 1.3e11 |
| `search/solutions/s122_p33_exactA33u_1.txt` | `k16T2` | A33u line 1 | 9.6e-72 / 3.1e-11 (seed 4711); 4.2e-71 / 5.1e-12 (seed 23) | 4.0e-61, 1.2e-60, 6.9e-54 / 3.4, 0.97, 1.0e5 | 1.4e34, 1.8e8 |

(With 100 digits, the default of `series_test_own.py`: through 33 at most 3.6e-45, 4.8e-45, 5.3e-45; at 34 the same values
as above.) The third method uses a second tight first part `k16T2` (another point of the same family of first parts,
Section 5), so its second part solves a different problem; it is the most independent of the three. The first two zeros are 0.045 apart in the 56 unknowns, and all 12 zeros of the search A33t lie within 0.13 of zero 1:
they are points of one positive-dimensional family for these marks, so the two files are not independent problems. At all three
zeros the 20 equations of `redup.jl` are independent (smallest singular value 2e-5 to 4e-5) and Newton's method in high
precision converges quadratically (residuals 1e-11 to 1e-12, 2e-53 to 2e-56, 9e-94 to 4e-99 at iterations 1, 5, 9). That an exact method
exists near these decimals is not proved, the same status as the methods of orders 28-32.

*First part `k16T1`* (`data/k16T1.json`, marks `data/marks_k16T1.txt`: 0.1585, 0.8427, 0.5736, 0.2373, 0.5939, 0.1835,
last mark 0.9049): 68 stages (61 + 7 marks), largest coefficient 1.2e10 (`fbuild.py`). Found by `popfp16.jl` and refined by
`fp6hpz.jl` to 4.5e-122 (Section 2). Tree test (all rooted trees through order 17, `fbuild_lm.py`): Section 5.

*Second part*: `INIT=data/Z32s.zeros.jsonl,data/A33a.zeros.jsonl popup2.jl TEPt 5 16 data/marks_k16T1.txt SEED A33t LIMIT`
(442 starting points: the zeros of the order-32 search Z32s and of the 123-stage search A33a below). Five processes; the
first zeros after about 19 minutes, 12 zeros when the search was stopped after about 30 minutes. Then `postR.sh A33t LINE data/k16T1.json
search/solutions/s39_p18_realization_first.txt 122 33`, and the second set of tests (forest seed 23 with 150 digits, series with 160 digits).

## 1b. Methods of order 33 with 123 stages [N] (found first)

Recipe: 123 = 62 + 16 + 45. First part with K = 16 built on the 39-stage order-18 seed `s39_p18` with the **loose** top
level (free stages of orders 11, 12 (2), 13 (3), 14 (4), 15 (6), then T_6..T_1; X1 = 62, w1 = 7 marks, I = 9); second
part TEPt (e = 14, R0 = 45), the word and program of the 115-stage order-32 method (`../diag32/NOTES.md`).

| file (`methods/`) | first part | zero | `forest_random.py`, through order 33 / at 34 | `series_test_own.py` (160 digits), systems 1-3, through 33 / at 34 | max a, max b |
|---|---|---|---|---|---|
| `erk33_123_A33a_35d.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | `k16La` | A33a line 35 | 1.8e-68 / 1.9e-13 (seed 4711, 140 digits); 7.7e-70 / 2.0e-13 (seed 23, 150 digits) | 2.6e-54, 2.4e-53, 3.0e-46 / 1.5e4, 9.0e3, 1.0e8 | 1.5e36, 1.0e10 |
| `erk33_123_A33a_70d.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | `k16La` | A33a line 70 | 3.2e-68 / 1.2e-13 (seed 4711); 1.2e-66 / 1.2e-13 (seed 23) | 5.7e-51, 3.7e-50, 4.9e-44 / 1.5e5, 1.1e5, 2.8e8 | 3.5e37, 4.4e8 |

Both tableaux have 110 digits (`build12d.py`), layout "a i j value", "b i value", with a header giving the source, the
high-precision residuals and these tests. The tests are the project's `realization/checks/tools/forest_random.py` and
`series_test_own.py` (the copies used on the workstation are identical to the repository files). With the default 100
digits the series test gives 1e-38 to 6e-35 through order 33 (`logs/series_*`): the coefficients of size 1e36 use up the
digits, so I also ran it with 160 digits (`series_test_dps.py` = `series_test_own.py` with the precision set by `DPS`).
All defects through order 33 are 1e-44 or smaller; order 34 fails clearly in both tests (the forest defect 1e-13 at order 34
is 55 orders of magnitude above those through 33, as for the order-32 methods, `../moderate/explicit32/NOTES.md` Sec. 4).

The two zeros are at distance 0.13 in the 56 unknowns; all 211 zeros of the search lie in one single-linkage cluster
(distance 0.2), so they are points of one positive-dimensional family for these marks, not independent problems. At both
zeros the 20 equations of `redup.jl` are independent and Newton's method in high precision converges quadratically
(residuals 1e-13, 1e-59 to 5e-61, 7e-104 to 5e-106 at iterations 1, 5, 9). That an exact method exists near these decimals
is not proved, the same status as the methods of orders 28-32.

*First part `k16La`* (`data/k16La.json`, marks `data/marks_k16La.txt`: 0.5115, 0.3306, 0.7705, 0.2345, 0.1046, 0.0580,
last mark 0.9124): the loose structure has **no equations at all** (`fpt.jl`: 53 unknowns, 0 linear equations, no
quadratic conditions, since v = 9 and 2v = 18 > K), so every random start is a first part. 16,177 points in 100 s
(`L62a`); `sel.py` chose line 6111 (marks at least 0.047 apart, nodes 0.0044 apart, one last mark, row sizes 3e6).
Largest coefficient of the first part 4.5e11. Tree test (all rooted trees through order 17): Section 5. (`fbuild.py`
was stopped by the 16 GB cap after 81 minutes; `fbuild_lm.py` needs about a third of the memory.)

*Second part*: `INIT=data/Z32s.zeros.jsonl popup2.jl TEPt 5 16 data/marks_k16La.txt SEED A33a LIMIT` (the 231 zeros of the
order-32 search Z32s as starting points; same unknowns, I = 9). Three processes, three more after
about 13 minutes; the first zero came between 394 and 454 s after the start (logs of c23 and c20), 70 zeros after about
16 minutes, 211 when the search was stopped (about 40 minutes). Then
`postR.sh A33a LINE data/k16La.json search/solutions/s39_p18_realization_first.txt 123 33` (hpr.jl, `build12d.py`, both tests). Line 1 failed in
`hpr.jl` (SingularException in `eig!` after the Newton step had converged to 1e-98; not examined).

## 2. The tight first part K = 16, X1 = 61 (for 122 stages) [N]

**Summary.** The tight first part exists numerically, but every zero found has rows with a very small scaling z (relative
1e-13 to 1e-10), so the accepted-point filters of `fpt.jl` and `popfp.jl` (relative z > 1e-9) reject all of them. One such zero, refined in high precision, is a regular zero of the 11 independent equations, and
z stays at its double-precision value there (it does not tend to 0): `data/k16T1.json`. The searches that led to it are
below; the first round (before the high-precision check) had classified these zeros as degenerate, which was wrong for
type (b) below.

The recipe of R Sec. 9.5 item 2(a) needs the tight structure (orders 11, 12 (2), 13 (3), 14 (4), 15 (5), then T_6..T_1;
47 unknowns). `fpt.jl` reports 41 linear equations; as for K = 15 (R Sec. 9.4: 29 reported, rank 9), only 2 per T stage
are independent (the program counts the 2k residuals of the least-squares elimination of T_k, of rank 2), and 1 for
T_1: **11 independent equations in 47 unknowns** [P, short: T_k has 2k-1 coefficients and must vanish on the 2k-dimensional
space J L_k + (t - y_k) L_k; confirmed numerically by the rank 9 for K = 15 and the group ranks 2, 4, 6, 8, 10, 11 printed
by `popfp16.jl`].

What was tried (one core each unless stated; all with the same equations and programs that work for K = 15):

| run | program | result for K = 16 tight | positive control |
|---|---|---|---|
| R Sec. 9.4 and the logs `s39k16*` of `~/rk_recipes` | `fpt.jl`, random starts | linear part solved 7 times in about 224,000 starts, all degenerate (marks within 3e-3 of 0 or 1, e.g. x = 0.0027, 0.9992, 0.0032, 1.0007, ...) | K = 15 tight: 28 linear solutions and 17 accepted points in 36,528 starts (R Sec. 9.4) |
| T61a | `fpt.jl` | 0 in 10,234 starts (300 s) | |
| tfix16_La | `tfix.jl` (new): marks fixed at those of `k16La`, LM on the other 41 unknowns | 0 zeros in 5,929 starts (1,323 s), best residual 6.6e-5 | K = 15 tight with the marks of `k15_s39_1` fixed: zero at start 582 (60 s), rank 9 |
| tfrom_a | `tfrom.jl` (new): starts from the 16,177 loose points, the extra stage dropped | no zero (stopped after about 1,000 s) | |
| pf16 (3 processes) | `popfp16.jl` (`popfp.jl` of `../moderate/explicit14`, here without quadratic groups): groups T_6, .., T_1 solved one after the other with pools | all six groups solved after about 190 s; 48 zeros stored (`data/pf16.all.jsonl` on the workstation), none accepted: at every one, stage 14 (the fourth free stage of order 15), stage 17 (T_5) and stage 19 (T_3) have relative scaling |z|/|row| of 1e-13 to 1e-8 (`diagz2.jl`), row sizes 1e8 to 1e10, while the marks are well separated (about 0.16, 0.85, 0.58, 0.22, 0.59, 0.21) | K = 15 tight: 8 accepted zeros in 120 s |
| pf16x (2 processes) | the same with random marks in [-0.6, 1.6] (`popfp16x.jl`) | 7 zeros, all with relative z of 1e-16 (marks -0.11, 0.38, 1.82, 0.90, -0.76, -0.07) | |
| pf16z | `popfp16z.jl`: points with a row of relative z below 1e-8 rejected | no zero; the last group (T_1) 0 of 453 tries after 780 s, best 3e-8 (stopped after about 40 minutes) | |
| refinement | `fp6hpz.jl` (= `fp6hp.jl` that prints z at the refined point) on line 1 of `pf16.all.jsonl` | **converges**: rank 11 of 41 (singular values 3.2 .. 2.0e-3, next 9.3e-9), residual 2e-8, 6e-29, 5e-48, .., 4.5e-122 at iterations 1, 5, 9, .., 25; at the refined point the relative z of stages 14, 17, 19 are 8.6e-13, 9.4e-13, 5.6e-11 (absolute -6.5e-4, 5.9e-4, 0.59), the same as in double precision. Marks 0.1585, 0.8427, 0.5736, 0.2373, 0.5939, 0.1835, last mark 0.9049 (`data/k16T1.json`, `data/marks_k16T1.txt`) | |

Also: K = 14 from the order-16 seed with the tight top level (the analogous extremal case w = (K-2)/2 = K - q/2 with five T
stages; linear part only) has regular zeros: `fpt.jl` found 24 linear solutions in 30,273 starts, 5 accepted, and one of
them (`data/ctlq16K14.jsonl` line 2 on the workstation) refines with `fp6hp.jl` to 1.5e-125 (rank 9 of 29, singular values
4.0 to 9.5e-3, next 1e-9).

A second comparison with six T stages (nT = 6, r = K - q/2 = 7) in a non-extremal case: K = 17 from the 47-stage order-20
seed (`s20_47_a`, q = 20; w = 7 < 7.5; orders 12, 13 (2), 14 (3), 15 (4), 16 (5), then T_6..T_1; linear part only;
`data/pr_s47_p20_cb.txt` holds the nodes and weights of its 30 live stages, exact for degree 19, with random profile
columns that are not used since v = 20). `popfp16.jl` (2 processes, pool pf17): 248 zeros within about 20 minutes, 50 accepted
(smallest relative z between 1e-9 and 1e-8); line 8 of `data/pf17.jsonl` refines to 2.4e-110, rank 11 (singular values 2.9 .. 3.3e-2, next
5.8e-9), smallest relative z 9e-9 (stage 13) at the refined point. So small z is typical of these tight top levels with six
T stages: K = 17 has z near 1e-8, K = 16 near 1e-12.

**Diagnosis [N; P for (a)].** Two kinds of points were found: (a) marks of T_1..T_4 at 0 or 1 (`fpt.jl`), where I_x and E_x
vanish on the seed space {f in P_16 : f(0) = f(1) = 0, int f = int t f = 0}, so that T_1..T_4 vanish identically [P, short]:
these are spurious; (b) well-separated marks with a few rows of tiny relative z (`popfp16.jl`). Type (b) is a regular zero
with z small but not zero, as the high-precision refinement shows [N]. The small z did not make the tableau large: the
first part `k16T1` has largest coefficient 1.2e10, less than the loose first part `k16La` (4.5e11; both from `fbuild.py`).
The earlier failures (R Sec. 9.4,
`../moderate/explicit32/NOTES.md` Sec. 6) used `fpt.jl`, whose filter z > 1e-9 rejects such points and whose random
starts mostly ran into type (a).

## 3. Other recipes considered

- 121 = `k15_s39_1` + TEPEt (R Sec. 9.5 item 2(b)): TEPEt (e = 15) has never been built; the searches V32e1-4 (8 cores,
  5 hours) and X33e1 never got past group 3-4 of 8 (`../moderate/explicit32/NOTES.md` Sec. 5). Not run here.
- 120 (l2 = 1 at e = 15): no program.
- So 122 is the best count reached with programmed recipes; 121 and 120 need second parts that do not exist yet.

## 4. Files

| file | what |
|---|---|
| `methods/erk33_122_A33t_1d.txt` (removed 2026-12-12; kept copy `search/solutions/s122_p33_exactA33t_1.txt`; see realization/cleanup/METHODS.md), `erk33_122_A33t_2d.txt` (removed 2026-12-12; kept copy `search/solutions/s122_p33_exactA33t_2.txt`; see realization/cleanup/METHODS.md) | the two 122-stage tableaux (110 digits) |
| `methods/erk33_123_A33a_35d.txt`, `erk33_123_A33a_70d.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | the two 123-stage tableaux (110 digits) |
| `data/k16T1.json`, `data/marks_k16T1.txt`, `data/pf16_all_line1.jsonl` | tight first part (high precision), its marks, the `popfp16.jl` point |
| `data/A33t_1.json`, `data/A33t_2.json`, `data/A33t.zeros_final.jsonl` | second-part zeros for `k16T1` in high precision; all 12 zeros of A33t |
| `search/solutions/s122_p33_exactA33u_1.txt`; `data/k16T2.json`, `data/marks_k16T2.txt`, `data/pf16_all_line30.jsonl`; `data/A33u_1.json`, `data/A33u.zeros_final.jsonl` | the third 122-stage tableau; the second tight first part; its second-part zero in high precision and all 31 zeros of A33u |
| `follow_u.sh` | waits for zeros of A33u, stops the search, builds and tests the tableau |
| `data/k16La.json`, `data/marks_k16La.txt`, `data/L62a_6111.jsonl` | first part (high precision), its marks, the `fpt.jl` point |
| `data/A33a_35.json`, `data/A33a_70.json` | second-part zeros in high precision (`hpr.jl`) |
| `data/A33a.zeros_final.jsonl` | all 211 zeros of the second-part search A33a |
| `data/pr_s47_p20_cb.txt`, `data/pf17_8z.json` | nodes and weights of `s20_47_a` (control K = 17); the refined K = 17 control point |
| `tfix.jl` | first part with fixed marks (linear part) |
| `tfrom.jl` | tight first part from loose points |
| `popfp16.jl`, `popfp16x.jl`, `popfp16z.jl` | `popfp.jl` of `rk_explicit14` without quadratic groups; with wide random marks; with small-z rows rejected. All write every zero to `data/NAME.all.jsonl` |
| `diagz.jl`, `diagz2.jl` | rows of all stages of a first-part point (order, node, z); stages with small relative z for every point of a file |
| `fp6hpz.jl` | `fp6hp.jl` that also prints z of every row at the refined point |
| `fp6x.jl` | `fp6.jl` with the range of the random marks set by XA, XB (used by `popfp16x.jl`) |
| `fbuild_lm.py` | `fbuild.py` with a tree test that does not store the vectors of the highest order (`fbuild.py` ran out of 16 GB at order 17) |
| `sel.py`, `clus.py` | choice of first-part points from an `fpt.jl` log; clusters of zeros |
| `series_test_dps.py` | `series_test_own.py` with the precision set by `DPS` |
| `jr.sh`, `rs.sh` | detached Julia / shell jobs on one core with a 16 GB cap (workstation) |
| `logs/` | copies of the workstation logs |

Workstation folder `rk_explicit33/w` (a copy of `rk_recipes/w` without its logs; programs `fpt.jl`, `fp6hp.jl`,
`popup2.jl`, `hpr.jl`, `postR.sh`, `build12d.py`, `fbuild.py` unchanged). Commands (in `rk_explicit33/w`):

    ./jr.sh 18 7200 logs/pf16_a.log popfp16.jl 18 16 11,12,12,13,13,13,14,14,14,14,15,15,15,15,15 6 data/pr_s39_p18_first.txt 9 4 42 pf16 7100
    ./jr.sh 16 1200 logs/pf16_hpz1.log fp6hpz.jl data/pf16.all.jsonl 1 data/pf16_1z.json      # then cp to data/k16T1.json
    python3 -B mkmarks.py data/marks_k16T1.txt data/k16T1.json:0
    python3 -B fbuild_lm.py data/k16T1.json ../../search/solutions/s39_p18_realization_first.txt 0
    INIT=data/Z32s.zeros.jsonl,data/A33a.zeros.jsonl ./jr.sh CORE 30000 logs/A33t_cCORE.log popup2.jl TEPt 5 16 data/marks_k16T1.txt CORE A33t 29500
    ./postR.sh A33t 1 data/k16T1.json ../../search/solutions/s39_p18_realization_first.txt 122 33
    ./jr.sh 14 1800 logs/L62a.log fpt.jl 18 16 11,12,12,13,13,13,14,14,14,14,15,15,15,15,15,15 6 data/pr_s39_p18_first.txt 9 4 1001 data/L62a.jsonl 1700 10
    python3 sel.py logs/L62a.log 20
    ./after_first.sh data/L62a.jsonl 6111 k16La ../../search/solutions/s39_p18_realization_first.txt
    python3 -B fbuild.py data/k16La.json ../../search/solutions/s39_p18_realization_first.txt 0
    INIT=data/Z32s.zeros.jsonl ./jr.sh CORE 30000 logs/A33a_cCORE.log popup2.jl TEPt 5 16 data/marks_k16La.txt CORE A33a 29500
    ./postR.sh A33a 35 data/k16La.json ../../search/solutions/s39_p18_realization_first.txt 123 33
    python3 -B tools/forest_random.py tmp/erk33_123_A33a_35d.txt 123 34 23 150
    DPS=160 python3 -B tools/series_test_dps.py tmp/erk33_123_A33a_35d.txt 123 34

Attributions: second parts after M. Moenius (doi:10.5281/zenodo.24887326), as in the earlier notes; the seed of order 18
is `search/solutions/s39_p18_realization_first.txt`.

## 5. Tree tests of the first parts, second tight first part, jobs (state at the end of this run)

Tree tests with `fbuild_lm.py` (all rooted trees; dense-output defect, defect at the marks) [N]:

| first part | through order 15 | through order 16 (376,464 trees) | through order 17 |
|---|---|---|---|
| `k16T1` (tight, X1 = 61; used for the 122-stage methods) | 2.1e-83, 1.0e-95 | 4.6e-83, 2.2e-95 | **9.8e-83, 4.8e-95** (1,011,311 trees) |
| `k16La` (loose, X1 = 62; used for the 123-stage methods) | 1.3e-83, 7.6e-95 | 2.8e-83, 1.7e-94 | **5.6e-83, 3.3e-94** |
| `k16T2` (tight, second point) | 3.5e-83, 3.0e-95 | 7.5e-83, 6.6e-95 | running (Jobs below) |

Order 17 is the last order to check for a first part of dense order 17; `fbuild_lm.py` ends with an assertion against the
threshold `TOL()` of `parts.py`.

*Second tight first part `k16T2`* (`data/k16T2.json`, marks 0.1729, 0.8340, 0.6104, 0.2442, 0.5345, 0.1464, last 0.9156;
largest coefficient 9.9e9): line 30 of `pf16.all.jsonl` (`data/pf16_all_line30.jsonl`), refined by `fp6hpz.jl` to
6.6e-121 (rank 11; smallest relative z 1.7e-10 (stage 14), 3.6e-9 (stage 4), 7.6e-9 (stage 19)). Second-part search A33u
(`popup2.jl`, INIT = the A33t and Z32s zeros): first zeros after about 52 minutes; `follow_u.sh`
then stopped the search (31 zeros, `data/A33u.zeros_final.jsonl`), built the tableau from zero 1 (`postR.sh A33u 1
data/k16T2.json ...`) and ran the second test set: `search/solutions/s122_p33_exactA33u_1.txt` (Section 1).

**Jobs.** Running at the end of this run (workstation folder `rk_explicit33/w`, PIDs in `rk_explicit33/pids.txt`):
the tree test of `k16T2` through order 17 (`fbuild_lm.py`, started 16:35 workstation time; it reached order 16 at
about 17:12 and should end between about 18:15 and 18:30; result in `logs/k16T2.tree.log`, line "TEST first part"). Everything else has
ended or was stopped by its recorded PID.

## 6. Consequences and open points

- **Order 33 with 122 stages [N]**, the count of R Sec. 9.3 and 9.5 item 2(a). Three tableaux, two different first parts.
  Before: no method of order 33 in this project. The two-part count of R now matches the constructed methods at orders
  20-33.
- **The K = 16 first part from s39_p18 exists numerically** (R Sec. 9.5 called it "the open step"). It is also the first
  part of the recipes of R Sec. 9.3 for order 34 (127 = 61 + 16 + 50, l2 = 1 at e = 15), 35 (135, TEPEPt) and 36 (142).
  Those second parts have no program yet (R Sec. 9.3).
- The filter z > 1e-9 of `fpt.jl` and `popfp.jl` is too strict for top levels with six T stages; the zeros of K = 16 have
  relative z near 1e-12 and still give a first part with coefficients of size 1e10. The earlier K = 16 attempt with the
  36-stage order-17 seed (`../moderate/explicit32/NOTES.md` Sec. 6) is a different system (with quadratic conditions)
  whose points did not converge in `fp6hp.jl`; this result does not contradict it, and I did not re-examine it.
- Not done: two independent checks of the 122-stage tableaux; existence of exact methods near them; fewer stages at order
  33 (121 with TEPEt and 120 with l2 = 1 at e = 15 need second parts that have never been built).
- **To commit (my suggestion):** `NOTES.md`, `methods/` (five tableaux), `data/`, `logs/` (the 8.6 MB log `L62a.log`
  is not copied; its head and the selection are in `logs/L62a_head_and_selection.txt`), and the programs `tfix.jl`,
  `tfrom.jl`, `popfp16.jl`, `popfp16x.jl`, `popfp16z.jl`, `fp6x.jl`, `fp6hpz.jl`, `diagz.jl`, `diagz2.jl`,
  `fbuild_lm.py`, `sel.py`, `clus.py`, `series_test_dps.py`, `follow_u.sh`, `jr.sh`, `rs.sh`.

