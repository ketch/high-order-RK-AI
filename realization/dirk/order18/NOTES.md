# DIRK, order 18: structure with 32 stages; linear problems solved (numerical), all trees open (four equations missing)

Date: 2026-12-08. One agent. Not checked independently, not peer reviewed, not formalized.
Best count known before: 34 (stated by D. K. Zhang [Q]); lower bound 30 [Q, `../lower/NOTES.md`].

**Update 2026-12-11:** superseded: the jobs listed below as running finished and gave DIRK methods of order 18 with 32 stages for all rooted trees (`../order18b/`, FINDINGS 94; numerical). The title, "No method of order 18 has been built yet" and "Running" are the state of 2026-12-08 (`../order18b/NOTES.md`, Credit).

## 0. Status
**No method of order 18 has been built yet.** What is known for 32 stages:
1. A structure (type S, Section 1) with a favorable count: 9 stages of weight 0, one live defect (degree 8), only four tree equations (T), and one condition (M) on the stages of weight 0.
2. Real zeros of the linear part with a real right end: many. Moments up to degree 17 hold to 1e-14 (double precision) [N].
3. (T) was solved at three of them [N] (Section 4), without stages 2..10.
4. Real left ends for which (M) holds by structure (`leftT.jl`) [P, N], and one joint real zero of everything except (T), with 5 free parameters and 32 distinct nodes [N] (Section 5).
5. **The joint zero gives a complete tableau, `methods/lin18_s32_a.txt` [N]: real DIRK, 32 stages, 109 digits, order 18 for linear problems** (`check_words.py`: 60 random words of each length <= 17 hold to 1e-97, length 18 fails) **and order 16 for nonlinear problems** (`series_test_own.py`: relative defects below 1e-96 through order 16, 6e-12 at order 17, 6e-11 at order 18). `structure.py` confirms from the file alone all hypotheses of Lemma 1 except (T): d_1..d_9 = 0,0,1,2,3,5,7,10,13; dh_1..dh_9 = 0,0,1,2,3,5,7,9,12; F_7 in K^Z; K^Z in F_8 with one live defect; m^2 in F_6; bA = b(1-C); largest relative |sum b t x| = 1.7e-3. Sizes: max |a| = 3.3e8, max |b| = 819, smallest nonzero |b| 9.6e-14. It is not a method of order 18.
**Missing: only (T), four equations in the 5-parameter family of this tableau** (or of another joint zero). Then `build32T.jl` (tested with the option `lin`) and the tests.
**Running:** `tmp/pipe2.sh p2 100 12` (core 61) and `tmp/pipe3.sh p3 300 12` (core 62) search for more joint zeros and solve (T) from them, then build and test (Section 8). `tmp/pipe4.sh p4 500 12` (core 62) solves (T) from all joint zeros found so far, with free choice of k_3', k_4' (`tmp/m4.jl`). Their logs are `logs_ws/pipe2.log`, `pipe3.log`, `pipe4.log` on the workstation; a log that contains "solutions N" with N > 0 is followed by the series test of `built/p2_i.txt`, `p3_i.txt`, `p4_i.txt`. Time limits 20000 s, 30000 s, 30000 s; they end earlier when they find something. Four joint zeros so far (`tmp/p2_j.txt` there). `tmp/m3.jl` had only one starting point before that (94 runs, smallest whitened residual 9e-5); in the live system alone (T) was solved after about 50 to 80 runs from many starting points.

Labels: [P] proved here by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] count or conjecture.
O16 = `../order16b/NOTES.md`, O17 = `../order17/NOTES.md`. Notation of O17: F_k = columns of words of length <= k with polynomial 0 ("defects"), d_k = dim F_k, dh_k and Fh_k for rows; J = integral from 0; tP_{j-1}: polynomials of degree <= j with f(0) = 0; B(g,v) = int g(t)v(1-t)dt; U(j), V(j) = common kernel in tP_{j-1} of the functionals of the rows of order >= j of the left and of the right part, u_j = dim U(j), v_j = dim V(j); Z = stages with weight 0, K^Z = columns supported on Z; live stages: weight not 0; primes: stages counted from the end (i' is stage n+1-i); s = 1-t.

## 1. Counts at order 18 [C]

**Stages.** Left part: 1+d_8+al stages (al stages of order 8), right part: 1+dh_8+ga, and be middle stages of orders (9,9). al+be = ga+be = 8, so
 n = d_8+dh_8+18-be, d_9 = d_8+al, dh_9 = dh_8+ga.
**One more stage of order j:** explicit: u_j-2u_{j-1}+u_{j-2} parameters. Implicit (diagonal entry k != 0): its functional must kill W = U(j-2)+JU(j-2)+tU(j-2), because nu(J^2u) = k^2 nu(u) and tJ-Jt = J^2; the number is (u_j-dim W2)+1-2(u_{j-1}-dim W), W2 = W+JW+tW; for U(j-2) = 0: u_j+1-2u_{j-1}.
**Right end** (general, as in O16, O17): orders 2,3,4,5,5,6,6,7,7 | 8,8,8,...: dh_8 = 9; 6 visible parameters after ten stages, then 0, 0 (explicit stages 11', 12'), 1 (13'), 2 (14' of order 8). Hidden: one of the end, k_3', k_4'.

**Left ends**

| type | orders of the stages in Z, then live | d_7, d_8, d_9 (least) | live defects | tree equations at order 18 |
|---|---|---|---|---|
| Q (O16, O17), \|Z\| = 7 | 2,3,4,5,5,6,6, then 6, 7,7, 8,8,8 | 8, 10, 13 | t in F_7; ct, y in F_8 | sum b t x, x in F_10: n-25; y^2, cy^2, yw; and m't^2 with m' in Fh_3 (because of b c^2 A t^2): **about n-21** |
| **S, \|Z\| = 9** | 2,3,4,5,5,6,6,7,7, then 7, 8,8,8 | 7, 10, 13 | none in F_7, **one, t, in F_8** | sum b t x, x in F_9: **4** (n = 32) |
| T, \|Z\| = 10 | 2,3,4,5,5,6,6,7,7,7, then 8,8,8,8 | 7, 10, 14 | none in F_8 | **none** |

For types S and T the first row of order 9 can occur only at the fifth live stage: a relation sum_i A_iF'(x_i)+B_iF(x_i) = 0 for all F in t^2P_7 needs at least five nodes (Hermite interpolation; also computed exactly for random rational nodes: 0 relations with four nodes, 2 with five [X]). So d_9 >= |Z|+4 = 13, 14, and n >= 10+d_9+dh_8 = **32 (S), 33 (T)**.
In types S and T one also needs m^2 in F_6 (m spans F_3): four (S) or five (T) equations r_i(m^2) = 0 for the rows of order >= 6 on Z. Products with k_3, k_4 and the other hidden parameter of the left end.

| n | left, right | be | verdict |
|---|---|---|---|
| 33 | T (10,14), general (9,13) | 4 | left nodes x_1..x_4 free; visible 4+9, join 6: favorable |
| 33 | Q or S with al = 4 | 4 | favorable for S |
| **32** | **S (10,13), general (9,12)** | 5 | **used:** 4 visible + 3 hidden parameters at the right, 4 tree equations, one equation left over from m^2 (Sections 3 to 5) |
| 32 | Q (10,13), general (9,12) | 5 | at most 9 parameters, about 11 tree equations |
| 31 | d_8+dh_8 = 19, be = 6, so d_9 = 12 | 6 | impossible for S and T; Q: about 10 tree equations for about 4 parameters and the implicit middle stages |
| 31 | d_8 = dh_8 = 9, be = 5 | 5 | left end without room for K^Z in F_8 (type t6 or t7 of `../order16/NOTES.md`); more tree equations; not studied |

## 2. All trees, type S

**Lemma 1 [P].** *Let a 32-stage tableau have order 18 for linear problems (all words of length <= 17), bA = b(1-C), F_2 = 0, b = 0 on Z, F_7 in K^Z, K^Z in F_8, F_8 = K^Z+<t>, t = 0 on Z, F_3 = <m>, F_4 = <m,cm>. If*
 *(M) m^2 is in F_6, (T) sum b t x = 0 for all x in F_9,*
*all conditions of orders 1 to 18 hold.*
Proof (plan of Lemma 4 in `../../checks/dirk_order15/CHECK.md`). H_k = F_k for k <= 15, H_16 = F_16+<t^2>, H_17 = F_17+tF_9+<At^2>. b annihilates H_k: (T), and bAt^2 = b(1-c)t^2 = 0 since t, ct are in F_9. Claim: the product of the stage vectors of a forest with k <= 17 vertices is kappa c^k+d with d in H_k. One tree: AH_{k-1} is in H_k. Product of forests with i >= j vertices, defects d_i, d_j: degrees 1 and 2 have defect 0; for j <= 2 only c^jd_i occurs (cH_16 is in H_17; for j = 2, i <= 15). For j >= 3, i <= 14 and the linear terms are in F_k. d_id_j with j <= 7 is in K^Z, which is in F_8; this suffices for k >= 8. k = 6 is (3,3): m^2. k = 7 is (4,3): m^2 and cm^2, in F_7. The other cases are (8,8): K^Z+<t^2>, and (9,8): K^Z+tF_9. QED

**31 stages, count [C].** The only type found with d_9 = 12: |Z| = 8 and two live defects of degree 8 (orders 2,3,4,5,5,6,6,7, then 7,7,8,8). Left: 6 visible parameters (x_1..x_4 and a plane in t prod(t-x_i)P_2); right: 6; the join leaves 0; 3 hidden ones at the right; 7 tree equations and one equation left over from m^2. Overdetermined by about 5.

## 3. Linear problem: pattern X
L = U(8) of the 14 left stages = t N P_3 + <F>, N = prod(t-x_i) over the four live nodes, p = t N q (q of degree 2), F = Jp, U(7) = <p>, and t_i = F(x_i). Let M_3 be the span of the functionals (as polynomials in t, modulo those orthogonal to tP_7) of stages 11', 12', 13'.
The five middle stages from left to right: implicit, implicit, explicit, implicit, explicit. The first two kill W = <p,tp,F>. The other three have the functionals p | F | fF-u, with u = (t-y_3)p. This forces
 M_3 = <JF-w, tF-y_1F-r, tu-y_1u-fr>, w = w_1F+w_2u, r = (1+f)w+(y_3-y_1)F,
 nodes y_3, y_2 = y_3+(1+f)k_2, y_1 and diagonal entries 0, k_2 = w_1+f w_2, 0.
Equations: M_3+JM_3+tM_3 has dimension 5 modulo the polynomials orthogonal to tP_6 (6 equations), and the 2 x 2 matrices of J and t on L/W have a common eigenvector (1 equation). Unknowns x_1..x_4, q (2), w_1, w_2, f, y_1, y_3: 11. **Four parameters [C]; rank 7 at regular zeros [N]** (`patX.jl`, `tmp/x1.jl`: 60 zeros in 1622 starts, 60 s; part of them degenerate). The planes of 11', 12' in M_3 are found by `ends.jl`.
General position (`lin18.jl`, `tmp/s1.jl`, 62 unknowns): 1283 starts, no zero.

## 4. Real right end and tree equations
*Live system* (`fullS.jl`): 23 unknowns z = the 11 of Section 3 and the 12 numbers xi, th, k_3, k_4, k_6, x_6, x_7, k_8, x_8, x_9, k_10, x_10 of the right end (variable s). `fl`: 22 numbers, rank 16 [N], so 7 parameters (4 visible, 1 hidden, k_3', k_4').
*Real ends:* walks in the 4-parameter family towards entries of the pools of real ends of O16 (nearest in (g',nu')), then Gauss-Newton (`tmp/w1.jl`) or continuation of the end (`tmp/w2.jl`).
*Test of the linear part [N]:* at the second zero found, sum b c^j = 1/(j+1) for j <= 17 up to 6e-12 and sum b c^j t = 0 for j <= 9 up to 5e-15 (double precision).
*Tree equations:* (T) with x = the continuations of the unit vectors at the four live stages 11..14 (`raw4`): four equations. `newtS.jl`: Newton's method with projection and preconditioner as in O17.
*Form of (T) [P]:* the four sums are G t, t = (F(x_1),..,F(x_4)), G = diag(b_11..b_14)+sum_i rho_i^T rho_i/eta_i (rho_i: left part of the row of right stage i, eta_i its weight). So sum b t^2 = 0, and (T) has no solution with positive weights: zeros of the linear problem with suitable negative weights are needed as starting points.

**The four tree equations were solved [N]** (`tmp/m2.jl`: walk with the merit function of O17, `newtS` from points of the walk): first solution after 6 runs of one job and about 50 of the other; whitened residual 7e-13, rank 4 (singular values 0.035 to 1.7e-5), node distance 3e-3 among the live stages, weights between 5e-9 and 4e2. So near it there is a family with three parameters.

## 5. Left end of type S
Stages 2..10 are the first ten stages of a general end (`../order16/NOTES.md`, Section 5), here with weight 0. Stage 11: order 7, functional delta_{x_1}. Stages 12, 13, 14: order 8, functionals delta_{x_j}-(t_j/t_1)delta_{x_1}.
*One of the stages 12, 13 is explicit [P, short].* After stage 11, U(6) = <u>, H = Ju, H(x_1) = H'(x_1) = 0. If a_12,12 != 0, then H(x_2) = H'(x_2) = 0 and u survives. H has degree <= 7 and a double zero at 0, so u cannot survive stage 13 as well. Option I, used here: a_12,12 = 0, H(x_2) = 0. With a_12,12 as an unknown the equations are singular at these points (`tmp/z1.jl`: only degenerate zeros).
*Sampler* (`leftS.jl`, `tmp/q1.jl`), by root finding from real ends: x_1 and u from u(x_1) = H(x_1) = 0; x_2 from H(x_2) = 0; one equation for the end; x_3 from a 3 x 3 determinant; x_4 is free. Real ends are found several per second; all conditions hold to 1e-13 [N].
*Matching* (`tmp/j2.jl`): continuation from the pool of left ends to the x_1..x_4, q of a zero of the live system arrives for several of the zeros found so far, with real distinct nodes [N]. The relative values of r_i(m^2) there are between 0.001 and 0.3 for random k_3, k_4.

**(M) by structure (`leftT.jl`) [P, short].** Take for stages 1..8 the left half of the order 15 check, Section 2: th = 0, r_5 = e_5-e_1, r_7 and r_8 supported on stages 1, 5, 7, 8. Then r_7..r_10 vanish on {2,3,4,6}, because they are built from rows of order >= 6. m_5 = 0, since e_5-e_1 has order 5; r_7(m) = ... = r_10(m) = 0 then give m_7 = ... = m_10 = 0. So m is supported on {2,3,4,6}, and r_i(m^2) = 0 for i = 7..10: **(M) holds, and k_3, k_4 are free.** The relative sums printed by `msq` are 0/0 there (rounding).
*Count:* unknowns a = c_5, c_7, c_8, c_9, k_10, c_10 with E9, E10: 4 parameters; stages 11..14: 0, -1, 0, +1. So 4 visible parameters (x,q) instead of 6, and the whole method has 3+4-6 = **1 parameter**, and k_3, k_4 [C].
For general ends, Newton's method for (M) with separated nodes found no zero (`tmp/q2.jl`, `tmp/q2c.jl`: 385 and 145 runs; `tmp/j3.jl`).

*Joint linear zeros [N].* `tmp/j7.jl` (continuation in the difference of (x,q), all other equations kept): one arrival in 176 paths, with 32 distinct real nodes between -1.005 and 1 (smallest distance 3e-4), 32 unknowns, rank 27 (singular value 1.0e-6, then 2e-11): 5 parameters, as counted. This is a real DIRK structure with 32 stages that satisfies all equations except (T). `tmp/v1.jl`, `tmp/w3.jl`: the same in another order (visible joint zeros first, then the right end).

## 6. What an existence proof would need (brief)
With a left end of `leftT.jl`: 32 unknowns (z and a, c_7, c_8, c_9, k_10, c_10, k_11, k_13, k_14), equations `fl` (rank 16), left end (14 numbers, rank 11), (T) (4): rank 31 by count. One would fix one unknown, choose 31 equations, prove by hand that the omitted ones follow, and certify the usual numbers as nonzero (node differences, weights, minors of F_6, F_7, F_8). Not done.

## 7. What failed on the way
- Linear problem in general position with 62 unknowns (`tmp/s1.jl`): no zero; the diagonal entries of two middle stages must be 0, and the equations are singular there.
- Real right ends by Levenberg-Marquardt from the nearest pool entries (`tmp/h1.jl`): 292 starts, no zero. Walks first (`tmp/w1.jl`): 2 zeros in about 300 starts, one of them degenerate. Walks and continuation of the end in (g',nu') (`tmp/w2.jl`): 12 zeros in about 320 continuations (the pools contain repeated entries, so zeros appear twice).
- Left end with a_12,12 as an unknown (`tmp/z1.jl`): 880 starts, two degenerate zeros.

- Tree equations, first attempts: `newtS` from 12 zeros of one family (`tmp/n1.jl`, `tmp/n2.jl`), Newton homotopy (`tmp/n3.jl`, few runs): no solution; most runs end where two live nodes come together and their weights grow. `tmp/m1.jl`: walk with the merit function of O17 and 505 runs, smallest whitened residual 3e-7, no solution; many of these runs were stopped at once by a too strict bound on the weights.

- (M), first attempt (`tmp/j3.jl` without a bound on the node distances): all zeros found had two equal nodes among stages 2..8 (distance 1e-13). They are false: the sums r_i(m^2) are divided by the sums of absolute values, which grow without bound there. The program now keeps the nodes of stages 1..8 apart.

- Joining solutions of (T) with left ends of `leftT.jl` by continuation (`tmp/j5.jl`): paths stop after a few percent, because (T) is badly conditioned. Better order: first join zeros of the linear part with left ends (`tmp/j7.jl`), then solve (T) in the joint family with 5 parameters (`tmp/m3.jl`).

## 8. Files and commands
`base.jl`, `half16.jl`, `lin16.jl`, `halves.jl`, `t7left.jl`, `lrec.jl` (one line changed), `poly16.jl`, `walk.jl`, `start14.txt`: copies from O17. New: `lin18.jl` (general position, L), `patX.jl` (pattern X), `ends.jl` (stages 11', 12', 13'), `fullS.jl` (live system), `newtS.jl` (tree equations), `leftS.jl`, `zrecS.jl` (left end), `assembleS.jl`, `build32.jl` (tableau), `check_words.py` (linear problems, random words, from the file), `structure.py` (copy, 32 stages). The pools `pool1.txt`, `pool2.txt`, `pool3.txt` of O16 are on the workstation only. Julia 1.10 with ForwardDiff. `leftT.jl` (left ends with (M)), `build32T.jl` (tableau with such an end), `check_patX.py` (symbolic check of Section 3 [X]), `alltrees.cpp` (copy from `../../moderate/dirk2`, all trees with about 66 digits).

Chain of programs (workstation, folder `rk_dirk18`, through `tmp/launch.sh CORE SECONDS NAME COMMAND`, logs in `logs_ws/`):

    x1.jl (zeros of pattern X) -> x2.jl (stages 11'..13') -> w2.jl (real right end) -> m2.jl (walk; also solves (T) without a left end; OUT.walk = points of the walk)
    y1.jl (left ends with (M)) -> j7.jl / j7s.jl (joint zeros, needs the walk and y1) -> m3.jl ((T) in the joint family) -> build32T.jl FILE LINE OUT 520 [k3 k4]
    tmp/pipe2.sh TAG SEED ROUNDS: j7s, m3, build32T, series test;  tmp/pipe.sh TAG SEED: v1, w3, m3, build32T, series test.   Results: tmp/TAG_j.txt (joint zeros), tmp/TAG_s.txt (solutions), built/TAG_i.txt (tableaux)

Tests of a tableau: `check_words.py FILE 32 18` (linear problems), `structure.py FILE 9`, `series_test_own.py FILE 32 18`, all trees: `supervisor_alltrees_dirk.py FILE 32 18`. The last stores all trees up to order 18 (2.7 million); from order 17 (15 minutes, 3 GB) I estimate 45 minutes and 9 GB [C]. `alltrees.cpp` with -DWIDE is faster.

## 9. Refused commands
One: creating and running a helper script on the laptop that polled the workstation in a loop with `sleep` until my own jobs had ended. It was not run and not repeated in another form.

**To commit:** `NOTES.md`, `*.jl`, `*.py`, `start14.txt`, `alltrees.cpp`, `methods/`, `logs/`, and from `tmp/`: `*.jl`, `launch.sh`, `ws.sh`, `pipe*.sh`. Not `tmp/series_test_own.py` (copy).

(Note 2026-12-11: this folder was committed on 2026-12-08, commit 9b33aae.)
