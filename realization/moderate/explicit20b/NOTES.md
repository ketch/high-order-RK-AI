# Order 20 with 47 stages

Date: 2026-12-08. Continues `../explicit20to22/NOTES.md` (below E20), Section 7, whose notation is used. Numerical; an exact method within 5e-80 of `methods/s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) exists (`../../checks/orders20_23_exact/`, FINDINGS 146). Nobody else has checked the derivations.
Labels: [P] proved here (short, not checked); [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.

**Result [N].** `methods/s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md): explicit, 47 stages, classical order 20 (before: 48), 22 + 5 + 20 stages (first part, chain, rest of the second part), 80 digits, max abs a, b = 4.7e11, 1.2e3.

| test | largest relative defect through order 20 | at order 21 |
|---|---|---|
| `forest_random.py`, seed 1 | 7.4e-68 | 0.064 |
| `forest_random.py`, seed 7 | 8.1e-68 | 0.0086 |
| `series_test_own.py`, systems 1, 2, 3 | 7.1e-70, 1.3e-69, 5.5e-63 | 0.0069, 0.0096, 8.0e5 |

The first part alone satisfies all 486 tree conditions through order 9: dense output 1.5e-99, marks 1.3e-108. (The comment "719 trees" in `first8s.py` is wrong; 486 is the number through order 9.)
No method with one stage fewer at orders 18, 19, 21, 22 was found or searched for (Section 5).

## 1. Notation

First part with K = 8 (E20, Section 7): seed of order 9 with 13 stages (weights b_i, nodes c_i), its endpoint, the stages S6 (node y6), S7 and T (node s), H1, H2, and three marks. t_i = (A c^3 - c^4/4)_i: the error profile at order h^4.
For a new stage with node x and functional nu let mr be the row of the functional -nu(t-x), m_k = mr_k/(c_k - x), z = nu(1) + sum m_k. Its profile value is T = (sum m_k t_k)/z, its row is r = -m + z delta.

## 2. The three conditions r t^2 = 0 in closed form (`seedq3.py`)

The coefficients of mr in terms of the known rows (unit vectors of the stages 1 and 14, b c^i, earlier new rows) depend only on the functionals, not on the seed. So the three conditions are explicit functions of (b_i, c_i, t_i) and y6. `Fast` evaluates them in double precision; the values agree with the multiple-precision build (`first8s.py`) in all printed digits [N].

**The relative scaling r t^2 / sum |r| t^2 proposed in E20 gives false zeros.** [N] `seedq2.py` (E20's `seedq.py` with all evaluations in 45 digits) converges to 1e-17 ... 1e-22, but with y6 equal to the node of H1 or with a live node c_i equal to s. There m_i and the denominator tend to infinity, and r t^2 itself stays bounded. This is cause 1 in `../explicit5/NOTES.md`, Section 5.
`seedq3.py` uses instead S = nu(1) T^2 + sum m_k (t_k - T)^2 = -r t^2 (bounded when a node c_k tends to x), divided by the norm of nu and by the mean of t_i^2 over the live stages, times z/sqrt(z^2+1) (z also divided by the norm of nu). With the norm of (b_i t_i^2) instead, the iteration drifted to seeds with two nearly equal nodes and large weights.

## 3. A first part with 21 stages from a seed of order 8 is not possible in the simplest way [P, short; relation X]

Attraction: 11 stages (Cooper and Verner), live stages with errors O(h^5), so 2v = 10 >= 9 and no quadratic conditions for K = 8. With the endpoint, six stages of orders 6, 7, 8, 8, 8, 8 and three marks it would have 21 stages, one fewer than now (46 stages at order 20, 43 at order 19). The plain count of parameters gives the surplus 2. **The count is misleading.**
After the endpoint u_5, u_6, u_7, u_8 = 1, 3, 5, 7, U(5) = <f>, f = t(t-1)(2t-1)(7t^2-7t+1).
- S6 (node y6) leaves U(6) = <Jf, (t-y6)f>. S7 (node y7) has to kill J^2 f, J((t-y6)f) and (t-y7)Jf = J((t-y6)f) + J^2 f + (y6-y7)Jf. So y7 = y6, or S7 kills Jf.
- *S7 kills Jf.* Then U(7) contains Jf, J(tf), J^2 f. Every later stage G of order 8 with node y that does not kill Jf has to kill J^2 f, J^2(tf), J^3 f, and G(J(tf)) = y G(Jf), G(J(t^2 f)) = y^2 G(Jf). The exact relation **J(t(t-1)f) = 2 J^2((2t-1)f) + 18 J^3 f** (`seed8dead.py`) gives y(y-1) = 0. The nodes 0 and 1 are not admissible (row of f'' at 0 or 1). If all of them kill Jf, then U(7) is never emptied.
- *y7 = y6.* The multiplication row of S7 must vanish at S6, so S7 kills g = (t-y6)f and U(7) = <J^2 f, Jg, g, (t-y6)g>. The next stage T (order 8, node y): y = y6 or T(J^2 f) = 0. If T(J^2 f) = 0, T is a combination of f'(0) and f'(1) that kills (t-y)g and (t-y)(t-y6)g, which leaves only y = 0 or 1. If y = y6, the multiplication row of T must vanish at S7, hence T(J^2 f) = 0 again.
Seeds of order 8 with additional rows of order 6 or 7 are not covered.

Seeds of order 9 with only four stages (orders 7, 8, 8, 8) before the marks: the first one needs a node y with J U(6) + (t-y) U(6) of dimension 3 in U(7). The determinant has degree 2 in y, and its zeros are 0 and 1 (f'(0) and f'(1) kill everything) [P].

## 4. Solution of the quadratic conditions [N]

1. `pool.py`: random walk in the families of seeds (dimension 8, rank 83 of 91 unknowns; order conditions, b_2 = b_3 = b_4 = 0 and the stage conditions of orders 2 and 3 at the live stages). The seeds do not depend on the first part, so one pool serves all of them. `jac_fast` (all complex steps and all trees of one order at once) is 8 to 13 times faster than the Jacobian of `seedq.py`.
2. `scan.py`: evaluates the three conditions for all members of the pool and 81 values of y6 (T does not depend on y6) and starts Levenberg-Marquardt in the tangent space from the best ones. For the joint zero e2 of E20 the T value is positive for 7% and the H1 value for 8% of the pool, so random starts, as in E20, are mostly on the wrong side.
3. `refine3.py`: Newton's method in 125 digits.

*Result for the first part e2 of E20* (`data/s20_47_e2_1.first.json`): the first of six starts gave a zero, y6 = 0.1971, max abs coefficient of the seed 29 (start of the walk: `search/solutions/s13_p9_quadstruct_m13fix34_seed101_32.txt`); the other five did not converge before the job was stopped (`logs/scan_t1.log`). In 125 digits the three conditions have singular values 0.17, 0.012, 0.00087, so the zero is regular. The build was then successful at the first attempt (`logs/fin_s20_47_e2_B.log`).
The solver was not validated on an independent case with a known zero, because none was known; the tree test of the first part replaces this.
18 joint zeros in double precision are in `data/joint_a.jsonl` (opening 5; jobs of E20). Only one was used; the others were not tried.

## 5. One stage fewer at orders 18, 19, 21, 22: no realistic count [H]

`countb.py` (rules of `countn.py` of E20; K = 8 now with two more parameters; `logs/countb.log`). Best surplus:
- order 18 with 39: -4; order 19 with 43: -2; order 20 with 46: -2. The two parameters of the new first part are not enough.
- order 21 with 51 (K = 9, e = 9, R0 = 19): 0, with the orders 7, 8, 8, 9, ... after I alpha. This start is impossible (E20, Section 2). All others are negative.
- order 22 with 55: -3. The entry with surplus 14 skips the orders 8 and 9 and is not to be trusted.
- K = 8 with e = 10 would give 51 stages at order 21, but Theorem E needs e <= K+1: the square of the error of the first part enters at order 21 [Q, BUILD].
- A first part with 21 stages for K = 8 would lower orders 19 and 20; see Section 3.

What could help: a seed of order 8 with one more row of order 6 or 7 (Section 3), or openings of the second part not examined in E20 (F2 over I and II, II beta, type B).

## 6. What failed, mistakes

- Random starts with the relative scaling (E20 and `seedq2.py`): false zeros (Section 2).
- First version of `seedq3.py`: division by the norm of (b_i t_i^2), coefficients up to 300, no zero.
- `refine3.py`, first version: difference quotients without projection onto the order conditions failed in 125 digits.
- For a short time a second job ran on six cores, because earlier jobs had not ended (Julia ignores SIGTERM; use `kill -9 -- -PID` with the recorded PID, as in `../explicit6`).

## 7. Files and commands

Copy the programs and data of `../explicit20to22` (and what is listed there as copied) into this folder first.
*New:* `seedq3.py` (conditions in closed form, fast Jacobian), `pool.py`, `scan.py`, `refine3.py`, `finish.sh`, `hpall.sh`, `seedq2.py` (gives false zeros; only its helper functions are used), `seed8dead.py` (Section 3), `countb.py` (Section 5).

    python3 pool.py ../../../search/solutions/SEED.txt data/pool_1.npy 1 400                                    # pool of seeds
    python3 scan.py data/s20_47_e2_1.first.json zeros.jsonl 200 1 data/pool_1.npy ...             # zeros of the quadratic conditions
    python3 refine3.py data/scan_t1.jsonl 1 data/s20_47_e2_B.seed data/s20_47_e2_1.first.json     # 125 digits (the output file must not exist)
    python3 first8s.py data/s20_47_e2_1.first.json data/s20_47_e2_B.seed                          # tree test of the first part
    python3 build_n.py data/s20_47_e2_1.json data/s20_47_e2_1.first.json:data/s20_47_e2_B.seed OUT.txt      # 3 s; reproduces methods/s20_47_a.txt (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) exactly
    julia j8hp.jl data/j8_b2.jsonl 1 data/s20_47_e2_1                                             # the two json files

**Attribution.** Seeds of the type of M. Moenius (13 stages, order 9); linearized correction after M. Moenius; see `THIRD_PARTY.md` and the header of the method.

**To commit:** `NOTES.md`, the new programs, `methods/s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md), `data/s20_47_e2_1.json`, `data/s20_47_e2_1.first.json`, `data/s20_47_e2_B.seed`, `data/scan_t1.jsonl`, `data/joint_a.jsonl`, `logs/` (five files). Not `tmp/`, and not the copies from `../explicit20to22`.
