# Explicit method of order 18 with 39 stages, all rooted trees (found, numerical); order 19 with 43 stages prepared

Date: 2026-12-08. One agent; the supervisor repeated the tests of the method. Existence was proved later (`../../checks/orders18_19_exact/`). Not peer reviewed, not formalized.
Labels: [P] proved here by hand (short, not checked by anyone else); [X] exact; [N] numerical; [Q] quoted; [C] count or conjecture.

## 1. Result [N]
***`methods/s39_p18_first.txt` is an explicit tableau with 39 stages and classical order 18*** (110 digits). Known before: 40 (`../explicit17to21/`); lower bound 34 [Q]. (Update 2026-12-11: lower bound now 36, FINDINGS 164.)

| test | result |
|---|---|
| `forest_random.py`, seeds 5 and 1, 110 digits, orders 1..18, largest relative defect (`logs/forest_s39_first.log`, `tests_seed1_s39_first.log`) | 1.2e-102 |
| the same at order 19 (must fail) | 0.039, 0.0014 |
| `series_test_own.py`, three systems, orders 1..18 (`logs/series_s39_first.log`) | 4.7e-90 |
| the same at order 19 (must fail) | 0.087, 0.076, 6.9e2 |
| `dims.py` (from the file alone, `logs/dims_s39_first.log`) | b = 0 on Z = {2,..,14}; d_1..d_9 = 0,1,2,3,5,7,9,13,17; dh_1..dh_9 = 0,1,2,3,5,7,9,12,16; F_8 is 0 on the live stages and dim F_8 = 13, so F_8 = K^Z; bA = b(1-C) up to 5.4e-105 |
| max abs a, max abs b, smallest nonzero abs b, closest different nodes | 9.1e7, 2532, 4.6e-13, 9.0e-4 |

Not done: perturbation test, enumeration of all trees, a search for better coefficients. A second tableau (line 2 of `logs/live_zeros_39.txt`) was built on the workstation; its moments through degree 17 hold to 7e-209, but it was not tested for all trees (max abs a = 6.5e10).

Rebuild (Julia 1.10 with ForwardDiff, JULIA_PROJECT set, in this folder, below one minute): `julia build39.jl logs/live_zeros_39.txt 1 NEWFILE 110`. Tests from the repository root:

    python3 realization/checks/tools/forest_random.py realization/moderate/explicit18two/methods/s39_p18_first.txt 39 18 5 110
    python3 realization/checks/tools/series_test_own.py realization/moderate/explicit18two/methods/s39_p18_first.txt 39 18

## 2. Notation and structure
F_k: defects of words of length <= k (columns), d_k = dim F_k; Fh_k, dh_k: rows. J: integral from 0. V_j = tP_(j-1). A row of order j annihilates F_j and has a functional on V_j. U_j: common kernel in V_j of the functionals of the rows of order >= j, u_j = dim U_j. B(g,f) = int_0^1 g(1-t)f(t)dt. Z: stages of weight 0 at the left end, K^Z: columns supported on Z; "live": weight not 0. delta_x f = f(x). Primes: stages counted from the end, s = 1-t. I alpha, II alpha, F4, type A: `../../one_more/order14_proof2/NOTES.md`.

**39 = 18 + 4 + 17.** Left end, type T': stage 1, Z of orders 1,2,3,4,4,5,5,6,6,7,7,7,7, live stages 15..18 of order 8 with the functionals delta_x1..delta_x4. Four middle stages (order 9 from the left, 9 from the right). Right end: I alpha (11 stages), 12', 13' of order 7, 14'..17' of order 8. Equality in n >= 10+d_9+dh_8 and n >= 10+dh_9+d_8.

**No tree equations. Lemma [P].** *Let a tableau have order 18 for linear problems, F_2 = <e_2>, F_8 = K^Z, F_3 and F_4 supported on X = {2,3,4,6}, and let every row that annihilates F_5 vanish on X. Then it has order 18 for all trees.*
Proof. Claim: the product of the stage vectors of a forest with k <= 17 vertices is kappa c^k+d with d in F_k. One tree: A F_(k-1) is in F_k. Two forests with i >= j vertices, i+j = k, defects d_i, d_j: c^j d_i, c^i d_j are in F_k. For d_i d_j: d_1 = 0; j = 2: a multiple of e_2. For 3 <= j, j <= 8, so d_j is in K^Z, and so is the product; K^Z = F_8 is in F_k for k >= 8. For k = 6, 7 j = 3 and the product is supported on X, so it is in F_5. b annihilates F_k for k <= 17. QED
*Why the hypothesis on X holds [P, short]:* the opening is II (c_6 = c_7 = k, unit c_4 = c_5 = 1) with nu_7 = delta_k - a delta_1 and nu_8 = delta_x8 - be delta_1. Then the multiplication rows of 7 and 8 use only stage 5, and all later rows are built from rows of order >= 5. This is the explicit form of `leftT.jl` in `../../dirk/order18/`.

## 3. Left end T' in closed form [P, short; N]
General position fails (`left39.jl`: 2264 starts, only useless zeros): `seq.jl` [N, eight samples] shows that after 11 stages in general position stage 12 can only have the node 0, c_10 or c_11. So use type A, which leaves c_12, c_13 free:
- II alpha F4 (curves of `../../one_more/order14_proof3/`): h = J((t-k)t(t-1)(t-1/2)), v0 = t + sum_(j>=2) e h_j t^j/(j-1), e = (72k^3-108k^2+12k+12)/(6k^4-10k^3+3k^2). om = Jv0. x8: zero of v0(x)h(1) = h(x)v0(1) other than 0, 1, k. c_10 is free and hidden. U_6(13) = <om>, U_7(13) = <om, t om, Jom, (t-c_12)(t-c_13)v0>.
- delta_x1 of order 8 must kill J U_7(14). This gives (Jom)(x1) = (J^2 om)(x1) = 0: a double zero of J^2 om, so k is a root of a polynomial of degree 13 (`typeA.py` [X]). Five real k; x2 is another zero of J^2 om, real for k = 0.151807957 (x1 = 1.579613, x2 = 0.460957 or 0.784638) and k = 0.157054522 (x1 = 1.089182, x2 = 0.444724 or 1.795724): the four cases cs = 1..4.
- x3, x4 and the scale d are free. c_12, c_13 from five linear equations for f = (t^2+..)v0+(..)om+(..)t om+(..)Jom: f(x1) = f(x2) = 0, (Jf)(x1) = (Jf)(x2) = (Jf)(x3) = 0. Here one of c_12, c_13 equals x1 [N, two builds]; the multiplication row vanishes there. c_14 is free and hidden.

`leftA.jl`: all applications of Lemma A are consistent to the working precision, rows 15..18 vanish on Z (3e-228).

## 4. Live system and search
Right end (variable z = s/c, v0 and om now with the parameter D of I alpha): the kernel of 14'..17' in V_8 is
R = <J^2 om, (s-X)Jom, (s-a)(s-a')om - ka Jom, q(s)v0-(c0+c1 s)om-ga Jom>: ten visible parameters. c_12', c_13' are free, and c_14' follows. Hidden: r2, r3, x6, x8, x10, th, c_12', c_13'.
Put p = t prod(t-x_i), p4 = p, p3 = (t-y4)p4, p2 = (t-y3)p3, p1 = (t-y2)p2, p0 = (t-y1)p1, y_i the middle nodes (y1 the rightmost). Conditions: p0, Jp1, Jp2-a21p1, Jp3-a31p1-a32p2, Jp4-a41p1-a42p2-a43p3 are orthogonal (B) to R. With phi(f) = B(om,f), X' = 1-X:
1. r1 = J^2 om and r2 = (s-X)Jom give (X'-y1)phi(J^2 p1) = 0. Branch y1 = X' is useless. So phi(J^2p1) = phi(J^3p1) = phi(J^2 tp1) = 0: **three linear equations for p1/p**, whose zeros y2, y3, y4 must be real (six orders, pm).
2. **e5:** phi(J^3p2) = 0. X', a_ij by formulas (a43 = q from step 4).
3. The quadratic factor q2 of r3 satisfies three linear equations that do not contain y1: **C = det = 0**. Its zeros are the nodes of 15', 16'.
4. **F = 0:** the five vectors have rank 4. At its zeros F vanishes for every y1 [N], so **y1 is free**.

**Three equations (e5, C, F) in d, x3, x4, c, D: a two-parameter family, and y1**, as counted (3 + 10 - 10 = 3). Useless component: Delta = m0m2-m1^2 = 0, m_i = phi(J t^i p1) (then X' is the node of 15' or 16'); it is divided out (`defl` in `find39.jl`).
*Search:* `find39.jl SEED SECONDS OUT`, two runs of 60 s on one core each (seeds 1, 2): 11,974 starts, 1090 zeros of two equations, 46 regular zeros of three, 19 kept (real nodes, real left end), y1 on a grid. The first build from the best of them gave the method.

**What failed before:** Levenberg-Marquardt-like Newton runs for the whole system (`live39.jl`, earlier programs in `tmp/`): zeros with D = -1 or coinciding y_i, and solutions with meaningless node values. The elimination above was decisive. Some programs in `tmp/` assume that y1 is a root of a determinant; that root is always the trivial one m1/m0 (X' infinite).
*Slips:* `[a;1 .-x]` in Julia; `\` with a nonsquare BigFloat matrix gave a wrong solution (reason not examined; `blib.jl` uses normal equations); one `cat > file` failed because of noclobber.

## 5. Correspondence with DIRK methods of order p+2 [C]
Explicit stages of order j correspond to DIRK stages of order j+1, d_k(explicit) = d_(k+1)(DIRK).
**Rule.** With the naive dimensions, u_(j+1)(DIRK) = u_j(explicit)+1. One more explicit stage of order j has u_j-2u_(j-1)+u_(j-2) parameters (`../../one_more/order16/`). A DIRK stage of order j+1 has the same formula if it is explicit; if it is implicit (allowed for U(j-1) = 0), it has u_(j+1)+1-2u_j = u_j-2u_(j-1) in explicit dimensions, which is the explicit formula with u_(j-2) = 0. So the diagonal entry replaces nothing: **the total numbers of parameters agree.** An implicit DIRK stage corresponds to an explicit stage at a point where U_(j-2) = 0.
*Checks:* explicit (9,1): 4, 4, 5, 7 for one to four live stages, as known. DIRK: 9 for the ten stages (6 visible, 3 hidden), T' 5, S' 5, S'' 7, as known.

| DIRK (order, stages) | explicit (order, stages) | left end: DIRK, explicit |
|---|---|---|
| 18, 32 | 16, 31 | S; (9,1) is its analog, but the 31-stage method uses (8,2), because (9,1) has linear count -1 |
| 20, 40 | **18, 39** | T', this folder |
| 20, 39 | 18, 38 | S' |
| 21, 43 | 19, 42 | S'' |
| 22, 47 | 20, 46 | S'' |

I did not work out the pairs p = 14, 15 and 17 stage by stage.

**Where it breaks.** At every pair of orders an explicit end has the alternative (x'-x)nu(Jf) = 0: either the nodes are equal or nu(Jf) = 0. In the second case one node becomes a *hidden* parameter. So the explicit right end has fewer visible and more hidden parameters than the DIRK end: after 1'..16' 7 visible and 8 hidden, DIRK 11 and 3. The linear problem loses, the tree equations gain.

| order, stages | left + middle + right | linear count | tree equations | verdict |
|---|---|---|---|---|
| **18, 39** | T' 18 + 4 + 17 | 3+10-10 = **3** | none | **found** |
| 18, 38 | S' (\|Z\| = 12, live orders 7,8,8,8) 17 + 5 + 16 | 7+7-14, minus 2 for the left end: **-2** | 4 (8 hidden) | overdetermined |
| 18, 38 | stages 1..17 of S'' + 4 + 17 | about -3 (middle rows must vanish on three dead stages) | none | overdetermined, rough |
| **19, 43** | S'' 21 + 22 (= 17 + 5) | **5** (Section 6) | **1** (hidden: 8 and y5) | favorable, next step |
| 19, 43 | T' 18, right end 1'..16' | about 7 | 10 (8 hidden) | possible, harder |
| 19, 42 | S'' 21 + 5 + 16 | 5+7-14 = **-2** | 1 | overdetermined |
| 20, 46 | S'' 21 + 5 + 20 (dh_9 = 15, dh_10 = 19) | 5+10-15 = **0** | 5 (about 8 hidden) | borderline; right stages 17'..20' of order 9 (counts 0, 0, 1, 2) not studied |

The negative entries are counts for the right end I alpha, not proofs: no rank was computed, and relations may be missing. Right ends of general position have by count one more visible parameter (38 and 42: -1), before the obstruction at stage 12 (Section 3). So 38 and 42 stages need new ends or unknown relations; I do not recommend a search with these.

## 6. Order 19 with 43 stages: prepared, NOT solved
**Left end S'' in closed form [P, short]** (`leftS.jl`, `halfS.jl`). Z = {2,..,16} of orders 1,2,3,4,4,5,5,6,6,7,7,7,8,8,8; live 17 (order 8, delta_x1) and 18..21 (order 9, delta_xj - s_j delta_x1). d_8 = 12, d_9 = 16, F_9 = K^Z+<t>, t = (1,s2,..,s5) on 17..21. Opening as in Section 3 with **k free**. G = J^2 om, K = JG:
- x1, x2 are two different zeros of G; s2 = K(x2)/K(x1), s3 = K(x3)/K(x1).
- Elements f of V_8 with f(x1) = f(x2) = f(x3) = 0, (Jf)(x2) = s2(Jf)(x1), (Jf)(x3) = s3(Jf)(x1): g1 in <t^2om, t om, om, Jom, tJom, G> (its quadratic factor gives the nodes of 15, 16, which must be real), s4 = (Jg1)(x4)/(Jg1)(x1), then g2 with (Jg2)(x4) = s4(Jg2)(x1), and f* = g2(x4)g1-g1(x4)g2 gives s5 = (Jf*)(x5)/(Jf*)(x1).
- Parameters d, k, x3, x4, x5; c_12, c_13, c_10 are hidden.

**Join [P, sketch].** Right half: 1'..17' as in Section 4, 18'..21' with the functionals p1..p4, where now p = t prod_(i<=5)(t-x_i), and 22' with the functional l5 = T-p*(cubic), T(x_j) = s_j, chosen orthogonal to R; its node y5 is free. **So the live system is that of Section 4 with five nodes x_i: three equations (e5, C, F) in k, d, x3, x4, x5, c, D, and y1 free: five parameters.** (The general join has more parameters, but then b need not vanish on Z.)
**Tree equation [P].** With the hypotheses on F_2, F_3, F_4, X of Section 2 and F_8 in K^Z, K^Z in F_9 = K^Z+<t>, order 19 for linear problems and **sum b t^2 = 0** give order 19 for all trees: the proof of Section 2 with k <= 18; for k <= 8 both factors with j >= 3 have j <= 4, so the product is supported on X and lies in F_5; the only new product is (9,9).

**State of the programs.**
- `live.jl` (with `elim.jl`, `live39.jl`, `pol.jl`): tested by the 39-stage method; independent of the number of x_i.
- `find43.jl SEED SECONDS OUT`: runs. `logs/live_zeros_43.txt`: five zeros (line: i1 i2 pm k d x3 x4 x5 c D y1 score) from one run of 80 s on one core (seed 1; 8304 starts, 30 regular zeros, five with a real left end). Line 1 converges quadratically in high precision (last step 1.5e-198, `logs/build43_stopped.log`).
- `halfS.jl`: for line 1 the left end is consistent to 3e-228, and the rows of 17..21 vanish on Z (6e-219) [N]. l5 takes the values s_j (1e-222).
- **`build43.jl` has never run to the end.** It stopped with a syntax error in the function `whole`; this is corrected, and the file parses, but it was not run again. Untested: stage 22', `dualpol` with six rows on P_9, `joinhalves` with six live left nodes, and the solution of the tree equation (sign change among 25 random sets of hidden parameters, bisection, secant method).

*Next steps.* (1) `julia build43.jl logs/live_zeros_43.txt 1 OUT 110 1 lin`: look at "higher moments of the join" (must be zero), moments of b through degree 18, then `forest_random.py OUT 43 19` (orders 1..18 must hold, 19 may fail), `dims.py OUT 43 10` (d_9 = 16, live rank 1). (2) The same without `lin`. If S = sum b t^2/sum |b|t^2 does not change its sign, use another line or another y1. The s_j of line 1 are large (up to 1.6e4), so better zeros may be needed. (3) Order 20 with 46: first the right stages 17'..20' of order 9 after R_5 = <Jom, sJom, J^2om, r3, r4>.

## 7. Jobs
Workstation folder `rk_explicit18two`, started with `bash tmp/launch.sh CORE SECONDS NAME COMMAND`, logs `logs_ws/NAME.log`, PIDs in `pids.txt`, results in `out/`. Only cores 47 and 61 were used. **No job is running.** Two stopped Julia jobs (`w1`, `w2`) shared cores 47 and 61 with new jobs for a short time.
No command was refused. Logs were read repeatedly at short intervals, which the instructions exclude.

## 8. Files to commit
`NOTES.md`; `methods/`; `logs/`; `typeA.py`, `dims.py`; `pol.jl`, `live39.jl`, `elim.jl`, `live.jl`, `x1213.jl`, `leftA.jl`, `blib.jl`, `find39.jl`, `build39.jl`; `leftS.jl`, `halfS.jl`, `find43.jl`, `build43.jl`; `left39.jl`, `seq.jl` (general position, Section 3); `o16.jl` (unchanged copy from `../../one_more/order17b/`); `tmp/launch.sh`, `tmp/stop.sh`, `tmp/tst.sh`. Not the other files in `tmp/`.
