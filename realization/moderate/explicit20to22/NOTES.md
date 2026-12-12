# Orders 20, 21, 22 with 47, 52, 56 stages: second parts with 20 stages before the chain

Date: 2026-12-08. Continues `../explicit17to21/NOTES.md` (below E17), whose notation is used. Numerical methods. Nobody else has checked the derivations.

**Current status (2026-12-12):** the 47-stage method of order 20 was built in `../explicit20b/` (FINDINGS 127), and an exact method within 5e-80 of it exists (FINDINGS 146). Methods with real algebraic coefficients also exist with 52 stages at order 21 (FINDINGS 138) and 56 stages at order 22 (FINDINGS 141). The "State, 2026-12-08, 12:58" in Section 7 is the state of that day.

Labels: [P] proved here (short, not checked); [X] exact; [N] numerical; [Q] quoted; [H] heuristic count.
BUILD = `../../nonlinear/build/NOTES.md`, N1, N2, N3 = `../../one_more/order14_proof/NOTES.md`, `order14_proof2`, `order14_proof3`.

## 1. Notation

Second part in reversed time s, J = integral from 0, sP_(j-1) = polynomials of degree <= j that vanish at 0. U(j): the elements of sP_(j-1) killed by the functionals of all rows of order >= j; u_j = dim U(j). A stage of order H with node x and functional nu is possible if nu kills J U(H-1) and (s-x) U(H-1) *and* its multiplication row vanishes at all earlier stages with the node x.
R0: stages before the chain; w = u_9 before the chain. K: front of the first part. Orders 20, 21, 22: K = 8, 9, 10 with first parts of 22, 26, 30 stages and chains of I = 5, 6, 6 stages. Primes: stages of the second part.
Opening of type A (N2): 11 stages with U(5) = <v0>, U(6) = <v0, s v0, J v0>, U(7) = <v0, s v0, s^2 v0, J v0, s J v0, J^2 v0>, v0 of degree 5. **om = J v0, u = J om.**

## 2. The structure proposed in E17, Section 7, item 1, is impossible for the end I alpha [P]+[X]

Orders 7, 8, 8, 8 after I alpha (`dead888.py`, `step1.py`).
- 12' (order 7, node w) and 13' (order 8, node p) exist for every w, as stated in E17. 14' needs the functional value 1 on om and the node q = p or q = w, as stated. With y = (s-p)(s-w) v0 and s y = A(s) om + (l0 + l1 s) u + l2 J u, A quadratic, the multiplication row of 14' vanishes at the stage with the same node exactly if **A(q) = 0.**
- **E17 is wrong about 15'.** The three zeros of the 3 x 3 determinant are 0, p and w. The "other" zero is 0 and is not admissible. With the node q the coefficient of the row of 14' is 1, so it is not admissible either. The remaining one of p, w is admissible only if A vanishes there too. That is a *second* equation.
- Then A = 2 (s-p)(s-w), because s y and om start with s^2. So with g = (s-p)(s-w): **s g v0 - 2 g om is in <u, s u, J u>. (*)**
- For I alpha, v0 = s + E(s^3/6 - s^4/6 + s^5/20), (*) gives E^2 = 0 [X], so D = -1, which is excluded.

*Order 9 instead of 8 at 15'* (`dead7889.py`, `row7889.py`): A(q) = 0 holds on a rational curve, r = q(6q-11)/(12q^2-12q-5), D = -(1-q)(1-r)/(qr), where p, w = q, r are partners in the sense of O14. The functional of 15' then exists with the node r, but the entry of the multiplication row is a nonzero multiple of 6q^2-6q-5, and this is 0 only for D = -1 [X]. So no sequence 7, 8, 8, 8, ... or 7, 8, 8, 9, ... exists after I alpha.

Counts for other sequences with nine stages after I alpha (`count20.py`): with two stages of order 7 the visible surplus is negative [H].

## 3. Six other openings for which 7, 8, 8, 8 works [N], equations [X]

The argument of Section 2 uses only v0. N3 lists the curves of v0 for all openings of type A. (*) says that six polynomials of degrees 3..8 are dependent, one equation on each curve (`openA.py`, unit c_4 = c_5 = 1):

| no. | opening | v0 | equation | zero |
|---|---|---|---|---|
| 1, 2, 3 | I beta, F4 | v_1 = 1, v_j = e h_j/(j-1), h = (s-x) s^2 (s-1)^2, e = (24x^2-24x-12)/(8x^3-11x^2) | 64x^5-276x^4+384x^3-89x^2-160x+62 = 0 | x = -0.6035, 0.4181, 1.3753 |
| 4, 5, 6 | II alpha, F4 | the same with h = J((s-k) p3), p3 = s(s-1)(s-1/2), e = (72k^3-108k^2+12k+12)/(6k^4-10k^3+3k^2) | 216k^5-738k^4+723k^3+72k^2-346k+48 = 0 | k = -0.6111, 0.1493, 1.2756 |

In all six cases p and w are real, distinct and not 0. `openings.py` builds the 15 stages from r2, r3, x6 (I) or x8 (II), x10 (hidden parameters); all conditions hold to 1e-68 and the dimensions are u_7, u_8, u_9 = 2, 5, 9. The order of the nodes can be w, p, p, w or w, p, w, p, and p, w can be exchanged.
F4 over I beta with x = 1/2 gives only p = w. Not examined: F2 over I and II, II beta, openings of type B. They should give more isolated cases.

After 15 stages: U(7) = <u, b>, U(8) = <u, su, Ju, b, sb>, b = g v0, and **s b - 2 J b = L1 s u + L0 u + L2 J u** (numbers in `data/openings.json`).
**A free row of order 9.** u, su, s^2u, Ju, sJu, J^2u, b, sb, s^2b span only eight dimensions. So a combination of the rows of 13', 14', 15' has order 9 (tested on 300 random words of length 9, 1e-55), and u_9 is in fact 8. (`row9` adds this row.) This is d_8 = 11, the lower bound of `../../growth/PROOF.md`.

## 4. The remaining five stages: orders 8, 9, 9, 9, 9 [P]

A stage of order 9 directly after 15' needs the node p or w, and its multiplication row does not vanish at the earlier stages with this node [N]. So 16' has order 8. With the free row, w = 9-1-4 = 4 and U(8) = 0.

- 16' (order 8, node y1 free): 1, y1 on u, su; 0 on Ju, Jb; be1, y1 be1 on b, sb; be1 = L1 + L0/y1. b1 = b - be1 u.
- 17' (order 9, node y2 free): kills Ju, Jb, c. Afterwards U(8) = <Ju, Jb, b'>, b' = b - L1 u - L0((y1+y2)u - su)/(y1 y2).
- c = ka b + rh u + th su + al Ju + be Jb, the element removed last, is in <Ju, Jb, b'>: y1, y2 are the zeros of th y^2 + (rh + ka L1) y + ka L0.
- 18', 19', 20' must be triangular in a flag c, c2, c3. The conditions on J and s modulo c give c2 = J b1 = Jb - be1 Ju, c3 = Ju, and **the node of 18' is y1, the node of 16'** (or y2 with the roles exchanged). This costs one equation: ka(2 be1 + L2) + (al + be be1) y1 = 0.
- U(9) before the chain = <Jc, (s-X)c, J^2 b1 - k1 c, J^2 u - k3 J b1 - k4 c>.
- *Chain:* f_0, f_1 vanish on Jc, f_1, f_2 on J^2 c (four linear equations that determine c), f_1(J^3 b1) = 0 (determines y1), the two equations for y1 as a zero and for the repeated node, and the conditions of F_2, F_3, F_4 on the last two elements. x_1 does not occur after elimination of X, k1, k4.
- The node of 19' is y4 = y2 + (2 be1 + L2)(1 - y2/y1) k3. *There is a component of zeros with y4 = X,* which is admissible only with one more equation (k2 = 0).

Count: eight equations in d, zeta, a, x_1..x_I (and three marks for K = 9): 12 unknowns for K = 9, 9 for K = 10, 8 for K = 8. Because x_1 is free, K = 8 is overdetermined by one, K = 10 has isolated solutions (up to x_1), K = 9 a family of dimension 3 (and x_1).

## 5. Search and results

`n9.jl`: Levenberg-Marquardt from random starts, 11 residuals of rank 8. MODE=0: as above; MODE=1: with k2 = 0; MODE=2: zeros with y4 = X are repelled. Of 60 zeros that passed the tests of the program, 57 belong to opening 5 (II alpha, k = 0.1493); one each to openings 1, 2, 6 (not built). All stored methods use opening 5.
*Degenerate zeros:* on some components f_1 and f_2 are dependent on U(9), and the second chain stage fails. All zeros of MODE=1 that were built failed as well (reason not examined).

| order | before | here | K, e | first part + I + R0 | file in `methods/` | max abs a, b | `forest_random.py` (seed 7) through p; at p+1 | `series_test_own.py`, three systems, through p; at p+1 |
|---|---|---|---|---|---|---|---|---|
| 22 | 57 | **56** | 10, 9 | 30+6+20 | `search/solutions/s56_p22_realization_a.txt` | 1.8e8, 1.6e3 | 4.4e-73; 2.5e-6 | 1.5e-70; 1e-9 to 2e-3 |
| 21 | 53 | **52** | 9, 9 | 26+6+20 | `search/solutions/s52_p21_realization_a.txt` | 5.8e12, 1.4e4 | 1.8e-68; 6.6e-8 | 1.9e-58; 1.8 to 590 |

Numerical, 80 digits. The supervisor tested both files as well. `search/solutions/s52_p21_realization_b.txt` is a second method of order 21 with smaller coefficients (1.5e8, 1.6e3); `forest_random.py` (seed 1): 1.1e-67 through order 21, 2.2e-11 at order 22. Another method of order 22 and three more of order 21 were built and are not stored here.

## 6. Other orders [H]

`countn.py` counts second parts that start with the 15 stages of Section 3 and 16' of order 8. Equations from repeated nodes (one for e = 9) are not subtracted. No search was made.
- **e = 8 (orders 18, 19 with 39, 43 stages): no help.** The smallest second part with a nonnegative count has R0 = 17, as before.
- **e = 10: R0 = 24,** orders 8, 9, 9, 9, 10^5 after the 15 stages, w = 5, surplus 3 for K = 10: order 23 with 60 stages.
- e = 11: R0 = 28, surplus 3 for K = 10: order 24 with 64 stages.

## 7. Order 20 with 47 stages: a first part with free marks (in progress)

With the known first part for K = 8 (seed: Stepanov, order 10) the marks are isolated, and the second part of Section 4 is overdetermined by one. `n9.jl` with K = 8 found no admissible zero in about 77,000 starts.

**New first part for K = 8 from a seed of order 9** (13 stages, Moenius type). Also 22 stages and five marks 0, 1, x1, x2, x3 (times a), but the marks are not isolated. `first8s.py`.
- Seed and endpoint (14 stages): u_6, u_7, u_8 = 2, 4, 6. Then S6 (order 6, node y6, kills q in U(6)), S7 (order 7, node s), T, H1, H2 (order 8), three marks of order 9.
- T has the node s of S7 and vanishes on (t-s) U(7) (*all* of U(7) before S7, so its multiplication row is 0 at S7) and on J^2 q. U(7) after S7 is the kernel of T J; this determines S7.
- T, H1, H2 span <I_x1, I_x2 + h1 E_x1, I_x3 + h2 E_x1 + h3 E_x2> modulo the functionals of the seed. On the two elements of U(7) that are left after T the maps J and t must be nilpotent and triangular. **6 equations in s, phi (the angle of q), x1, x2, x3, h1, h2, h3: rank 6 [N], so the family has dimension 2.** The node of H2 is x1; this is allowed because a mark has no multiplication row.
- *Nonlinear conditions.* The live stages of the seed have errors O(h^4) with one profile t. So each of the rows r of T, H1, H2 needs r t^2 = 0 (`../explicit3/NOTES.md`, Section 4a): three equations. They do not contain x1, x2, x3 as unknowns: y6 and the parameters of the family of seeds are available (`seedq.py`).

Joint system (`j8.jl`): 16 unknowns, rank 14, so a family of dimension 2; x_1 is one of the two parameters. Of about 1,700 joint starts (seeds 12 and 14, after 60 to 70 zeros of the first part had been collected) two gave admissible zeros in double precision: `data/j8_b2.jsonl`, `data/j8_b4.jsonl`, both with opening 5.

**State, 2026-12-08, 12:58.** No method of order 20 with 47 stages has been built yet. Still to be shown: that the quadratic conditions have a zero (not yet solved in the relative scaling), the tree test of the complete first part, the join, and both tests.
Jobs on the workstation, folder `rk_explicit20to22`, PIDs in `pids.txt`, all with time limits:
- `logs/post_e2.log, logs/post_e4.log` (`post8j.sh`): the two joint zeros; results would be `methods/s20_47_e2_1.txt, s20_47_e4_1.txt` there, details in `logs/build_s20_47_*`, `logs/seedq_s20_47_*`.
- `logs/seedq_A1..A4.log`: quadratic conditions for a test first part (`data/f1test.json` there).
- `logs/j8_b1, b2, b4, b6.log` and `logs/j8s_1..5.log`: more joint zeros (`j8*.jsonl` there); continue with `PYTHON=... ./post8j.sh CORE FILE.jsonl TAG 1 N`.

If `seedq.py` finds no zero: other seeds (all 13-stage methods with three dead stages 2, 3, 4), the second visible parameter of the joint family as an additional unknown, or a random y6 with a longer walk in the family.

## 8. Mistakes

- First version of Section 4: 16' with order 9. The nine polynomials of Section 3 were taken to be independent; they have rank 8. The linear system for the functional was then singular, the stage had z = 0, and the build failed. The space U(9) was not affected.
- E17, Section 7: "15' kills u; use the other zero" (Section 2 here).
- `j8.jl`, first version: the equation tr(jm) = 0 was divided by the norm of m; most zeros had a node at infinity.
- `seedq.py`, first versions: finite differences with a step that violated the order conditions too much; seeds with very large coefficients, along which only tiny steps were possible; and r t^2 measured absolutely. It has to be compared with the sum of |r| t^2 (the values are of size 1e-10 for good seeds even if the condition is violated).

## 9. Files and commands

Programs copied unchanged from `../explicit17to21` and `../explicit3` are not listed for commit; copy them into this folder before running anything: `real, parts, first, first10, second, refine, rev2, build, build9, build10, build_gen, moveseed, info, marks_hp, seed8, seedlin, red7b (.py)`, `build_ia.py` (for `step1.py`), `e8.jl, e8r.jl, marks.txt, jl.sh, py.sh`, `data/marks8_*.json, data/k10_B?.json, search/solutions/s19_p12_realization_smallcoef.txt, data/stepanov15_order10.txt`, and `forest_random.py, series_test_own.py` from `../../checks/tools`.
*New:* `dead888.py, dead7889.py, row7889.py, step1.py, step2.py, count20.py` (Section 2), `openA.py, openings.py, mkopen.py` (Section 3), `n9.jl, n9hp.jl, build_n.py, postn.sh` (Sections 4, 5), `countn.py` (Section 6), `j8.jl, j8s.jl, j8hp.jl, first8s.py, tquad.py, seedq.py, post8j.sh` (Section 7).

    MODE=2 julia n9.jl K SEED SECONDS out.jsonl [OPENING, 0 = all]                   # K = 9, 10: orders 21, 22
    ./postn.sh CORE K out.jsonl TAG FIRSTLINE LASTLINE                               # refinement, tableau, both tests; by hand:
    julia n9hp.jl data/m2_10_1.jsonl 1 data/s22_56_d2_1.json data/k10_B1.json
    python3 build_n.py data/s22_56_d2_1.json data/k10_B1.json:../../../search/solutions/s19_p12_realization_smallcoef.txt ../../../search/solutions/s56_p22_realization_a.txt
    python3 build_n.py data/s21_52_b1_1.json - ../../../search/solutions/s52_p21_realization_a.txt                  # data/n9_9_1.jsonl line 1; s21_52_b: data/s21_52_b2_5.json, data/n9_9_2.jsonl line 5
    python3 forest_random.py methods/FILE STAGES ORDER SEED 110;  python3 series_test_own.py methods/FILE STAGES ORDER

**To commit:** `NOTES.md`, the new programs, `methods/s*.txt`, `data/openings.*`, `data/j8_b2.jsonl, data/j8_b4.jsonl`, `data/m2_10_1.jsonl, data/n9_9_1.jsonl, data/n9_9_2.jsonl, data/s22_56_d2_1.json, data/s21_52_b1_1.json, data/s21_52_b2_5.json, data/seeds9/` (`data/seeds9/` removed 2026-12-12: copies of files in `search/solutions/`; see realization/cleanup/METHODS.md), `logs/forest_s*, logs/series_s*, logs/step1.log`. Not `tmp/`.
