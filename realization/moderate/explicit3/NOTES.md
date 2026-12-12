# Explicit methods of orders 21 to 26 with 54, 58, 62, 67, 74, 79 stages

Date: 2026-12-08. The supervisor tested the methods of orders 21 to 24 with two separate programs (FINDINGS 90). Orders 25 and 26 were tested only by me. Nothing is certified; not peer reviewed.

**Current status (2026-12-12):** the stage counts here are those of 2026-12-08; current best methods: `../../../README.md`.

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.
BUILD = `../../nonlinear/build/NOTES.md`, EXPLICIT = `../explicit/NOTES.md`, EXPLICIT2 = `../explicit2/NOTES.md`, CERT15 = `../cert15/NOTES.md`.

## 1. Notation

As in EXPLICIT, Section 1: front K of the first part (dense order n = K+1), front e of the second (reversed) part, p = K+e+3, U(j) = polynomials of degree <= j killed by all functionals of rows of order >= j, u_j = dim U(j), marks = stages of the first part with functional "value at x" and order K+1, g = number of marks with the node 0, chain of I = K+2-g stages of order e+1.

## 2. What saves stages in ChatGPT's three methods

| method | K, e | first part | further evaluations | second part before the chain | chain I | total |
|---|---|---|---|---|---|---|
| BUILD, order 21 [M] | 9, 9 | | | | | 61 (60 adapted) |
| `cgpt/order21` | 9, 9 | 26 (gives 5 marks) | 6 | 26 (the whole dense block) | 0 | 58 |
| `cgpt/order21_56` | 9, 9 | 26 (5 marks) | 4 | 24 = 20 (prefix) + 4 | 2 | 56 |
| `cgpt/order22` | 9, 10 | 26 (5 marks) | 4 | 30 = 26 + 4 | 2 | 62 |
| EXPLICIT2, order 20, for comparison | 9, 8 | 26 (5 marks) | 0 | 18 | 6 (5 with Theorem F) | 50 (49) |

(In `cgpt/order21` there is no chain: Theorem E with I = 0 needs g = 11 marks, so K+2-g = 0.)
A mark added as a separate evaluation costs one stage and shortens the chain by one. So

**total = (first part) + (K+2-g0) + R0,** g0 = marks contained in the first part, R0 = second part before the chain.

The length of the chain does not matter by itself. What matters is w = u_e before the chain: each of the first w chain stages also completes the front e, so a longer chain allows a smaller R0.
For K = e = 9: 26 + 6 + R0, with R0 = 26, 24 in the two methods of order 21. The step from 58 to 56 is exactly w = 0 -> w = 2.
(`cgpt/order22_60`, added later on the same day: 26 + 2 + 28 + 4 = 60, w = 4. Its rows G_4, G_3, G_2 play the role of T1 below; all its parameters are free, and R0 = 28.)

(`cgpt/order23`: K = e = 10; first part 32 = 26 + 6 with four marks, 4 further evaluations, second part 28 + 4: 68.)

**Conjugation T and marks at reflected nodes.** They do not lower the count by themselves. They remove the obstruction (H3) for seeds with zero weights, so that a seed with few stages (Stepanov's 15 stages) may be used in the second part. For order 10 they can be avoided: see Section 4.

## 3. Results [N]

| order | before | here | K, e | first part + chain + second part before the chain | file in `methods/` | series test, through p | all trees (`forest_random.py`), through p |
|---|---|---|---|---|---|---|---|
| 21 | 56 (ChatGPT) | **54** | 9, 9 | 26 + 6 + 22 | `erk21_54_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 9e-69 | 2e-72 at p |
| 22 | 60 (ChatGPT) | **58** | 9, 10 | 26 + 6 + 26 | `erk22_58_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 2e-59 | 2e-71 at p |
| 23 | 68 (ChatGPT) | **62** | 10, 10 | 30 + 6 + 26 | `erk23_62_a.txt`, `erk23_62_b.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 6e-68 | 2e-67 at p |
| 24 | 75, 76 (modulo a prime) | **67** | 10, 11 | 30 + 6 + 31 | `erk24_67_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 5e-67 | 2e-71 at p |
| 25 | 81 (modulo a prime) | **74** | 11, 11 | 36 + 7 + 31 | `erk25_74_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 8e-60 | 6e-63 |
| 26 | 87 (modulo a prime) | **79** | 11, 12 | 36 + 7 + 36 | `erk26_79_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1e-59 | 1e-64 |

In every test the next order fails. Control at order 25: one coefficient changed by a relative 1e-30 gives defects of 1e-23 (`logs/control25_pert.log`). 80 digits are stored. No existence proofs. Coefficients are large (up to 1.4e14, weights up to 1.3e10 at order 26); no attempt was made to reduce them.

By-products, two new dense blocks [N]:
- **Dense order 11 with 30 stages and six marks** (BUILD: 33 stages; `cgpt/order23`: 32 stages, four marks), max abs a = 8.5. All 3,047 trees through order 11, defects <= 4e-86. `data/k10_B1.json`; a second one is `data/k10_B2.json`.
- **Dense order 12 with 36 stages and six marks** (BUILD: 38 stages), max abs a = 250. All 7,813 trees through order 12, defects <= 7e-99. `data/k11_A1.json`.

## 4. Constructions

### 4a. First parts
- *K = 9:* D. K. Zhang's 26 stages, five marks, as in EXPLICIT2 (seed: Stepanov, order 10).
- *K = 10:* seed = 19-stage method of order 12 (`search/solutions/s19_p12_realization_smallcoef.txt`) and its endpoint. q spans U(7). Stages S (order 8), T, H (order 9), T1, T2, T3 (order 10), then the marks x1..x4 (order 11): 19 + 1 + 6 + 4 = 30.
 T3 = I_x1, T2 = I_x2 + a1 I_x1 + a2 E_x1, T1 = I_x3 + c1 I_x1 + c2 E_x1 + c3 I_x2 + c4 E_x2; x4 is a zero of Ju, u the last element of U(10).
 This is "integrals in reverse order of need" (found independently in `cgpt/order22_60` and `cgpt/order23`; in the second parts it was used in EXPLICIT), here with equations for the nodes.
 11 equations in 15 unknowns (branch A) or 14 (branch B: T has the node of S and vanishes on (t-s1)q).
- *Quadratic conditions for K = 10* [P, short argument; confirmed by the tree test]. Lemma A of BUILD needs 2v >= 11 for rows of order 10, but at the live stages (weight not 0) of the seed v = 5. There the errors are t_s D h^5 + O(h^6), with one profile t and one vector D [N: rank 1, `profile12.py`]. The only missing term is h^11 f''(D,D) (r t^2)/2, t^2 = squares of the entries. So the rows r of T1, T2, T3 must satisfy **r t^2 = 0, three equations.** For the rows b, bC of the seed this follows from its order 12. No other hypothesis changes. *A seed whose stage errors are too large by one order can be used at the price of a few equations.*
- *K = 11:* the same 11 equations with a seed of order 14 (25 stages, `search/solutions/s25_p14_realization_smallcoef.txt`). v = 6 there, so 2v >= 12 and no quadratic condition is needed. 25 + 1 + 6 + 4 = 36. Families of dimension 4 and 3; in 70 s there were 104 and 81 solutions.

### 4b. Seeds for the second part, and (H3)
[N] Near Stepanov's method the 15-stage methods of order 10 for linear problems form a family of dimension 13 (rank 107 of 120 unknowns); c_2..c_6 can be prescribed, and the generic member has no zero weight. Near the 19-stage methods of order 12 the dimension is 10 (rank 180 of 190), and again all weights can be nonzero, but b_2 stays small (6e-7). So neither the conjugation T nor marks at reflected nodes are needed.

### 4c. Second parts
P0 = psi p_0, P_i = psi p_i J. Free stages, then W1 = P_2 + zeta psi p_1 + c0 P_1 + c1 P0, W2 = P_1 + c P0, W3 = P0 (order e), then the chain.
- Orders 21, 22, 23: equations of EXPLICIT with w = 4 (`red7b.py`), seeds of order 10 (e = 9) and 12 (e = 10).
- Orders 24, 25 (e = 11): seed of order 12; free stages of orders 8, 9, 9, 10, 10, 10, 11, 11; W1, W2, W3. w = 4, R0 = 31.
- Order 26 (e = 12): seed of order 12; free stages of orders 8, 9 (2), 10 (3), 11 (4), 12 (3); W1, W2, W3. **w = 5, R0 = 36.**
- **Identity for repeated nodes** [P]. Let a stage of order H with node s be added when U(H-1) = <f>. Then Jf and (t-s)f are in U(H). If the next stage (order H+1, functional G, node y) kills JU(H) and (t-y)U(H), then tJf = J(tf) + J^2 f gives **(y-s) G(Jf) = 0.** So either y = s, which is allowed only if the multiplication row of the new stage vanishes at the old one, or G(Jf) = 0. Solvers that ignore this mostly return inadmissible zeros.
- *Elimination* (`mix.jl`). The functional of a free stage is obtained by projection, so its conditions hold exactly. Only the conditions of W1, W2, W3 and the chain remain: rank 9 in 29 unknowns at order 25, rank 5 in 46 at order 26 with w = 4. Solutions appear within seconds. With w = 5 the regular zeros found have the node of W1 equal to that of the last free stage of order e-1; one more equation (EQ = 1) makes them admissible. Keep d fixed during the iteration (otherwise d -> infinity).

## 5. Counts

total = X1(K) + K + R0(e), X1(K) = first part without its w1 marks other than 0 and the endpoint; w1 <= (K-2)/2 (double zeros, EXPLICIT Section 4).

| K or e | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|
| X1(K) | 16 | 19 | 23 | **26** | **32** | 37 [H] | 42 [H] |
| R0(e) | 14 | 18 | **22** | **26** | **31** (30 [H]) | **36** | 42 [H] |
| R0(e), ChatGPT's steps with free parameters | | | 24 | 28 | | | |

[H] here: 27: 37+12+36 = **85**; 28: 37+12+42 = **91**; 29: 42+13+42 = **97**. Order 30 needs K = 13, e = 14, which I did not count.
K = 12 with the seed of order 14 needs 2v >= 13 and has v = 6, so quadratic conditions as in 4a; the number of profiles of that seed was not computed. With the seed of order 15 (28 stages) the count is the same, and its v was not looked at.

**Effective surplus** (unknowns - gauge freedoms - generic rank; `gencount.jl`, `logs/gencount.log`). The marks of K = 7, 8, 10 are treated as fixed. The known case w = 4 at order 20 gives 7, as it should.

| order | stages | K, e | seed order, free stages + W's | w | surplus | state |
|---|---|---|---|---|---|---|
| 24 | 66 | 10, 11 | 12, 7+3 | 5 | 8 | at least 5,300 starts in five runs (`gen.jl` three, `mix.jl` two), none; the last run, with EQ = 1 (1,500 starts), reached 8e-7 |
| 25 | 73 | 11, 11 | 12, 7+3 | 5 | not computed | not tried |
| 26 | 78 | 11, 12 | 12, 12+3 | 6 | not computed | 598 starts without EQ, residuals 1e-10, none kept |
| 21 | 53 | 10, 8 | 6, 6+3 | 5 | 1 | not tried |
| 21 | 53 | 9, 9 | 8, 6+3 | 6 | 0 | not tried |
| 22 | 57 | 9, 10 | 10, 6+3 | 6 | 0 | not tried |
| 23 | 61 | 10, 10 | 10, 6+3 | 6 | -2 | |
| 19 | 44 | 8, 8 | 6, 6+3 | 5 | 0 | 1,800 starts with `gen.jl` before the identity was known, none |
| 18 | 40 | 7, 8 | 6, 6+3 | 5 | 0 | not tried |
| 17 | 36 | 7, 7 | 4, 6+2 or 6, 3+2 | 5 | -1 | 2,400 starts (first structure), none |
| 20 | 48 | 9, 8 | 6, 6+2 | 6 | -2 | |
| 20 | 49 | 9, 8 | 6, 6+3 | 5 | 4 | about 2,000 starts with `gen.jl`, none; with Theorem F it would be 48, but that costs four conditions on the marks |

`count.py 1` is a cruder count. `ranks.jl` and `find2.jl` see only one component of the solutions and prove nothing about w >= 5.

**The questions of the task.** (1) Section 2. (2) 54 and 58. (3) Orders 17 to 20: no gain. The reverse-order preparation is already contained in the methods of EXPLICIT2 (T1, T2, T3), and the conjugation is not needed there. What could help is w = 5 (table). (4) Orders 23 to 26 are done, 27 to 29 only counted. (5) DIRK orders 19 to 22: **not studied, no counts.** (6) The general bound: no improvement found, and no systematic attempt. The savings here come from seeds and from overlapping marks and chain with the fronts; I have no argument that they change the constant 2/3.

## 6. Next steps, most promising first
1. *Order 24 with 66, order 25 with 73* (same second part, e = 11, w = 5): `EQ=1 mix.jl` with more starts, and with several first parts (K = 11 has a 4-parameter family of marks; let the marks move with the second part).
2. *Order 26 with 78* (w = 6): `EQ=1`, then look at which nodes coincide and add the corresponding equations.
3. *Order 27 with 85:* a first part with K = 12. Compute v and the error profiles of the seeds of orders 14 and 15 (`profile12.py` is written for order 12), then extend `k10.jl` by one level.
4. *Order 21 with 53* (10, 8; surplus 1) *and order 19 with 44, order 18 with 40* (surplus 0). In these structures no free stage has order e, so W1 follows directly on the level e-1: either W1 kills Jf or EQ = 1. Write both cases into `mix.jl` and use all sets of marks in `marks.txt`.
5. DIRK orders 19 to 22: start with the count; the identity and the elimination by projection should carry over, with J replaced as in `../dirk2/NOTES.md`.

**For the order-16 and DIRK agents:** the identity (y-s) G(Jf) = 0 and the rule for equal nodes; elimination of free stages by projection; the conditions r t^2 = 0 as the price for seeds with too large stage errors; linear seeds without zero weights.

## 7. Files and commands
Programs run in this directory (Julia environment with ForwardDiff; Python with mpmath, numpy, scipy, numba). `jl.sh`, `py.sh`: detached jobs on one core. `mkdir -p tmp` first. Output files of the builders must not exist. Searches append to their output, so line numbers refer to the files in `data/`.

    # order 21
    python3 red7b.py 9 9 0 60000 1                     # candidates -> data/red7b_e9K9br0_1.jsonl (line 1)
    python3 refine20.py data/red7b_e9K9br0_1.jsonl data/refined21 140
    python3 seeds10.py 12 1 data/seed10_free.jsonl
    python3 build9.py data/refined21_1.json data/seed10_free.jsonl:1 methods/erk21_54_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    # order 22
    python3 red7b.py 10 9 0 100000 4; python3 refine20.py data/red7b_e10K9br0_4.jsonl data/refined22a 140
    python3 build9.py data/refined22a_1.json ../../../search/solutions/s19_p12_realization_smallcoef.txt:-:1:0.1 methods/erk22_58_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    # first part K = 10
    python3 profile12.py ../../../search/solutions/s19_p12_realization_smallcoef.txt data/prof_smallcoef.txt
    julia k10q.jl B data/prof_smallcoef.txt 1000000 3 q10B_sc.jsonl 400
    julia k10hp.jl q10B_sc.jsonl 1 data/prof_smallcoef.txt data/k10_B1.json       # line 2: k10_B2.json
    python3 first10.py data/k10_B1.json ../../../search/solutions/s19_p12_realization_smallcoef.txt                # tree test
    # order 23 (a: first part B2; b: first part B1, candidates _22.jsonl line 4, seed ...:-:1:0.15)
    python3 red7b.py 10 10 0 100000 23
    python3 build10.py data/red7b_e10K10br0_23.jsonl 1 data/k10_B2.json ../../../search/solutions/s19_p12_realization_smallcoef.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt:-:1:0.1 methods/erk23_62_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    # order 24
    julia gen.jl 12 11 10 8,9,9,10,10,10,11,11 3 100000 1 g_24b.jsonl 1000
    julia genhp.jl data/g_24b.jsonl 1 data/s24_1.json data/k10_B1.json
    python3 build_gen.py data/s24_1.json data/k10_B1.json:../../../search/solutions/s19_p12_realization_smallcoef.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt:-:1:0.1 methods/erk24_67_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    # first part K = 11
    QS=14 julia k10.jl 11 A 1000000 1 k11A.jsonl 70; QS=14 julia k11hp.jl data/k11A.jsonl 50 data/k11_A1.json
    python3 first10.py data/k11_A1.json ../../../search/solutions/s25_p14_realization_smallcoef.txt
    # order 25 (the search was run with FIXD=0, EQ=0)
    FIXD=0 julia mix.jl 12 11 11 8,9,9,10,10,10,11,11 3 1000000 1 m_25.jsonl 900
    julia genhp.jl data/m_25.jsonl 2 data/s25_1.json data/k11_A1.json
    python3 build_gen.py data/s25_1.json data/k11_A1.json:../../../search/solutions/s25_p14_realization_smallcoef.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt:-:1:0.1 methods/erk25_74_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    # order 26
    EQ=1 julia mix.jl 12 12 11 8,9,9,10,10,10,11,11,11,11,12,12,12 3 1000000 1 m_26w5.jsonl 200
    EQG=1 julia genhp.jl data/m_26w5.jsonl 1 data/s26_w5.json data/k11_A1.json
    python3 build_gen.py data/s26_w5.json data/k11_A1.json:../../../search/solutions/s25_p14_realization_smallcoef.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt:-:1:0.1 methods/erk26_79_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    # tests
    python3 series_test.py methods/FILE STAGES ORDER; python3 -B ../../checks/tools/forest_random.py methods/FILE STAGES ORDER

Only the rebuild of order 21 was repeated after the last changes of the programs (identical coefficients). The seeds of order 12 contain a random step in a numerical null space, so another machine may give other coefficients.

**To commit:** `NOTES.md`, `*.py` except `t_move.py` and `t_seed12.py`, `*.jl` except `t_k8.jl`, `jl.sh`, `py.sh`, `marks.txt`, `methods/`, `data/`, `logs/`. Not `tmp/`, `__pycache__/`.
*Copied from `../explicit2`:* `real, second (seed orders for e = 10, more moments), parts, first, build, build20, refine, refine20, rev2 (one more degree, e = 10), red7b, marks (K = 10 added), series_test, seed8, seedlin`. `build9.py` contains Zhang's block (see the header and THIRD_PARTY.md).
*New:* `game.jl` (spaces, projection, least squares), `find2.jl`, `find1.jl`, `ranks.jl` (first attempts), `k10.jl, k10q.jl, k10hp.jl, k11hp.jl, first10.py` (first parts), `gen.jl, mix.jl, genhp.jl` (second parts), `gencount.jl, count.py` (counts), `build9.py, build10.py, build_gen.py` (methods), `moveseed.py, seeds10.py, seeds12.py (its settings found nothing; the order-12 seeds are made in build9.py), linrank.py, profile12.py, info.py`.
