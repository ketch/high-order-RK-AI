# Order 16, explicit, all rooted trees: 32 stages, and what is known about 31

Date: 2026-12-08. Finished by this agent; no job is running.

**Current status (2026-12-12):** a 31-stage method was found later (`../order16_31/`, FINDINGS 95), and its existence is proved (FINDINGS 137). The lower bound is now 30 (FINDINGS 151).

**Result [N].** *`methods/s32_p16_first.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (32 stages, 110 digits, max |a_ij| = 4329, max |b_i| = 4707) satisfies all 376,464 order conditions of orders 1 to 16:* `supervisor_alltrees.py FILE 32 16` gives relative errors <= 6.0e-103 (235,381 trees at order 16), and order 17 fails with 4.8e-7 in the first 3000 trees (`logs/alltrees_s32_first.log`).
Second test, other tree generator (`check_trees.py FILE 130 16`, `logs/check_trees_s32_first.log`): all 376,464 trees, absolute errors <= 1.2e-106 at orders 12 to 16. Control: a_20,15 changed by 1e-40 gives errors up to 5.8e-34 at order 13 (`logs/control_s32.log`).
**31 stages:** no method for all trees was found. The conditions for linear problems are solved numerically with 31 stages, and eight equations in eight unknowns remain (Section 7).
The supervisor tested the 32-stage file separately (power series; all trees, at least through order 15). Nothing else here was checked by anyone else. Not peer reviewed, not formalized.
The file is not certified: that an exact method exists nearby is not proved (Section 6).

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] heuristic count.
Known before: 34 stages (stated by D. K. Zhang [Q]); lower bound 29 [Q, `../../growth/PROOF.md`].

## 1. Notation

As in `../order15/NOTES.md`, Sections 2 and 9, and `../../checks/order14_nonlinear/CHECK.md`: F_k (defects: columns of words of length <= k with polynomial 0), d_k = dim F_k, dh_k the same at the reflected end, U_j(m) = polynomials in V_j = tP_(j-1) killed by all rows of order >= j on the first m stages, u_j = dim U_j, Uh_j the same at the reflected end, J = integral from 0, B(g,f) = int_0^1 g(1-t)f(t)dt, delta_x f = f(x), I_x f = int_0^x f, K^Z = columns supported on the set Z of stages with weight 0. Primes: reflected stages. K: the polynomial of V_8 with B(V_7,K) = 0.
*Orders (a,b) of a stage:* a = its order in the left system, b = its order in the reflected system.

## 2. Counts [C]

**The counts in this section were made before the computations. Two corrections:**
1. The left part (9,1) has 4, 4, 5, 7 visible parameters for al = 1, 2, 3, 4 with the opening of Section 3 (type I openings have fewer). So the row "32, (9,1)" becomes: visible 7+6, linear surplus +7, total +8. This is the stored method.
2. For right ends of type I alpha with 31 stages there is one more relation (Section 7): 8 hidden parameters instead of 6, and one visible parameter less for the join. So "31, (8,2)" becomes linear 0, tree equations 8 / 8, **total 0**, and "31, (9,1)" linear -1, tree equations 4 / 8.

**One stage.** A stage of order j with node x has a functional on V_j, modulo the functionals already there, that kills JU_(j-1) and (t-x)U_(j-1). Because tJ - Jt = J^2, there are u_(j-2) relations between these conditions. So it has **u_j - 2u_(j-1) + u_(j-2) parameters** (before it is added; one less if it must also kill K). This formula reproduces all counts in `../order15/NOTES.md` and the count 0 of the linear part at order 14 with 25 stages.

**Middle part at order 16.** Let a left part have 1 + d_7 + al stages (al stages of order 7) and the right part 1 + dh_7 + ga. In between there are be stages of orders (8,8). Then al + be = 7, ga + be = 7, so
 n = d_7 + dh_7 + 16 - be, d_8 = d_7 + al, dh_8 = dh_7 + ga.
With L = U_7 of the left part and R = Uh_7 of the right part (both of dimension be), let j, m be the matrices of J and t from L to the dual of R, relative to the pairing B. *The be stages exist if j is nilpotent and j, m are triangular in a common flag:* be(be+1)/2 equations, minus the relations that come from U_6 != 0 at the two ends (l0 = dim U_6 at the left: 1 for l0 = 1; at the right: 1 for r0 = 1, 3 for r0 = 2).

**Trees.** Let F_6 be in K^Z and F_7 = K^Z + <t_1..t_tau>. Then products of defects with at most 15 vertices matter only for degrees (7,7) and (7,8): sum b t_i y = 0 for all y in F_8.

**Left parts.** (|Z|, tau): (8,2) = the opening of the 28-stage method of order 15, parameters x, w, al | w3 | w4, a4 | w5, a5, b5 for al = 1, 2, 3, 4. (9,1): stages 1..10 of type I alpha, then delta_x with (Jv0)(x) = 0, then delta_w - t_w delta_x: 2, 2, 3, 5 parameters. (10,0): 2 for al = 3 and 3 for al = 4.
**Right parts.** dh_7 = 9, type I alpha: visible parameters c, D | w' | w'' | X, kappa for ga = 1, 2, 3, 4; six hidden ones (r2, r3, x6, x8, x10, th), which enter only the tree equations.

| n | left (Z,tau), al | right (dh_6,dh_7), ga | be | visible | join equations | linear surplus | tree equations / hidden | total |
|---|---|---|---|---|---|---|---|---|
| 30 | (8,2), 2 | (7,9), 2 | 5 | 4+3 | 15-4 | -4 | 6 / 6 | -4 |
| 31 | (8,2), 3 | (7,9), 3 | 4 | 6+4 | 10-1 | **+1** | 8 / 6 | **-1** |
| 31 | (9,1), 3 | (7,9), 3 | 4 | 3+4 | 10-1 | -2 | 4 / 6 | 0, but linear part -2 |
| 31 | (10,0), 3 | (7,9), 3 | 4 | 2+4 | 10-1 | -3 | 0 / 6 | linear part -3 |
| 31 | (8,2), 2 | (7,10), 2 | 5 | 4+8 | 15-2 | -1 | 6 / 6 | -1 |
| 31 | (8,2), 2 | (8,10), 2 | 5 | 4+6 (at most) | 15-4 | -1 | 6 / 9 | +2, but linear part -1 |
| **32** | (8,2), 4 | (7,9), 4 | 3 | 9+6 | 6 | **+9** | 10 / 6 | **+5** |
| 32 | (9,1), 4 | (7,9), 4 | 3 | 5+6 | 6 | +5 | 5 / 6 | +6 |
| 32 | (10,0), 4 | (7,9), 4 | 3 | 3+6 | 6 | +3 | 0 / 6 | linear part +3 |

So 32 stages is the smallest number with a positive count among these structures; with the corrections, 31 has count 0.

## 3. The left part of the 32-stage method: type (9,1), a new opening

Z = {2,...,8,10,11}, live stages 1, 9, 12, 13, 14, 15. Unit d = c_4 = c_5. **Parameters xi = x/d, z1, W1, then w3, then w4, t4, and the scale d.** All formulas are rational (`o91.jl`, `opening` and `left91`).
k = xi(xi-1)(4xi-5)/(6xi^2-15xi+10), a = k^3(6k^2-15k+10), nu_7 = delta_k - a delta_1, Q = t^2(t-xi)^2. Pi = {P in P_2: nu_7((QP)') = 0}, dimension 2.
P_c in Pi with J(QP_c)(xi) = 0; H0 = J(QP_c) = Q Cu, Cu = t(t-xi)(e1 t+e0). P_b in Pi with leading coefficient -e1 and Cu + (t-z1)P_b =: Ph in Pi. Psi = Q Ph.

| stage | order | node (unit d) | functional |
|---|---|---|---|
| 1..7 | | 0, c_2, 1/2, 1, 1, k, k | as in `../order15/NOTES.md`, 9b |
| 8 | 5 | xi | I_xi |
| 9 (live) | 6 | xi | delta_xi |
| 10 | 6 | z1 | zeta1: kills Jg and (t-z1)g for g = (QP)', P in <P_b, Ph> |
| 11 | 6 | W1 | zeta2: kills Psi, ((t-W1)Psi)', (H0+ka Psi)', with ka = -H0(W1)/Psi(W1) |
| 12, 13, 14 (live) | 7 | W1, W2, W3 | delta_W - t_W delta_xi |
| 15 (live) | 7 | W4 | delta_W4 - t4 delta_xi, W4 and t4 free |

W2: Cu + ka Ph + be (t-W1)Ph = const (t-W1)^2(t-W2), which determines be and W2. t_W = F*(W)/F*(xi) at W1, W2, W3, with F* = E2 + om E1, E2 = J Psi - (t-W1)Psi, E1 = Q(t-W1)^2(t-W2), om from F*'(W2) = 0.
*Derivation [P, short]:* with F = Jf, JU_6(11) = <J Psi, (t-W1)Psi, H0+ka Psi>. Stage 12 requires F(W1) = t F(xi) on this space, stage 13 the same at W2 on the subspace F'(W1) = 0, stage 14 at W3 on the line F'(W1) = F'(W2) = 0. Only J Psi is not 0 at xi.
*Test [N]:* for three random rational parameter sets every application of Lemma A is consistent to 1e-88, and the rows of order 7 are 0 on Z (`half91.jl`, `tmp/t5.jl`).

So F_7 = K^Z + <t>, with t = 1 at stage 9, t_W at the other live stages; F_6 = {v in K^Z: zeta1 v = zeta2 v = 0}, if the dimensions 10 and 7 are certified. U_7(15) = {f in V_7: f(w_i) = t_i f(x), i = 1..4} =: L, dimension 3.
*(3,3) products:* n = Ae_2. zeta1 n^2 = zeta2 n^2 = 0 are **two linear equations for the mixings** th4 (stages 4, 5) and th6 (stages 6, 7): zeta n^2 = (value without mixing) - th4 zeta_5 n_4^2 - th6 zeta_7 (n_6-n_7)^2 [P]. They do not enter the other equations.

## 4. Right part and join (32 stages)

Right part: type I alpha, stages 1'..11' as in the order-14 check, Section 2, without K. v0 = s+e(s^3/6-s^4/6+s^5/20), e = -12(D+1), om = Jv0 (unit c). 12', 13' of order 7 with free nodes w', w'' (functional: 0 on om, J om, s om; 1, w, w^2 on v0, s v0, s^2 v0), 14' of order 7 with node X (functional: 1, 0, X on om, J om, s om; 0, 0, -ka on v0, s v0, s^2 v0); all modulo nu_11.
**Uh_7(14') = R = <J om, (s-X)om, (s-w')(s-w'')v0 + ka om>** [P].
Join: P0 = B(R,L), j = P0^-1 B(JR,L), m = P0^-1 B(R,tL), 3 x 3 matrices. **Six equations** (`t91.jl`, `eq32`): tr j = tr j^2 = tr j^3 = 0, tr j^2 m = tr jm = 0, and (j^2 m j)_ik = 0 for one entry (i,k) with (j^2)_ik != 0. Then j is nilpotent of rank 2 and m is triangular in its flag.
Stages 15', 16', 17' of order 8: functionals B(.,h) with h = j^2 e_k, j e_k, e_k in L, nodes 1-mu, mu = diagonal entries of m. No further real root is needed. Join by Lemma B with 15 + 17 stages and words of length <= 15: U_j = 0 for j <= 6, Uh_7 = 0, and Uh_8 is the annihilator of L.

## 5. Tree equations (32 stages)

**Lemma [P].** *Let the conditions for all words of length <= 15 hold, bA = b(1-C), b = 0 on Z, F_2 = <e_2>, F_3 = <e_2,n>, F_6 in K^Z, F_7 = K^Z + <t>, n^2 in F_6, and sum b t y = 0 for all y in F_8. Then all conditions of orders 1 to 16 hold.*
Proof as in `../order15/NOTES.md`, Section 6, with H_k = F_k for k <= 13, H_14 = F_14+<t^2>, H_15 = F_15+<t^2, ct^2, At^2>+tF_8. bAt^2 = b(1-c)t^2 = 0, since t and ct are in F_8. Products of defects of degrees i >= j >= 1: j = 1 is 0; j = 2 is a multiple of e_2; (3,3) is in <e_2,n^2>; 3 <= j <= 6 with i+j >= 7 is in K^Z, which is in F_7; (7,7) and (8,7) are in K^Z+tF_8; nothing else has i+j <= 15. QED
F_8 on the live stages has dimension d_8 - 9 = 5: **five equations** (`trees91`; y = t, ct, and three unit vectors at live stages, continued to the right part by -rho). They are computed without a tableau.

**System: 19 unknowns, 11 equations.** Visible: x, xi, z1, W1, w3, w4, t4 | c, D, w', w'', X, ka. Hidden: r2, r3, x6, x8, x10, th. Family near the method: 8 parameters, and c_2 [C; the Jacobian has rank 11, N].
In the stored method the 11 unknowns x, xi, W1, w3, c, D, X, ka, r3, x6, x8 were refined, and z1, w4, t4, w', w'', r2, x10, th kept. Row-scaled Jacobian: singular values 4.2 to 1.4e-5. Values with 110 digits: header of the method file.

**How it was found.** `nl91.jl 32 SEED 160 OUT`: random starts with Levenberg-Marquardt for the six equations (9751 starts in 40 s, 20 solutions with node differences > 4e-3), then random hidden parameters, ranked by the length of the Newton step for the 11 equations, then Newton's method with projection on the six equations. Three runs on three cores gave 23 candidates; only the stored one was refined. Candidates with very small eta are probably false (the scale of the equations contains 1/eta).
Not needed, but it worked: type (8,2) with 32 stages also has many solutions of the linear part (`lin32.jl`, `o16.jl`, `build32.jl`). One of them was built with random hidden parameters: 200 random words of each of the lengths 5, 10, 14, 15 hold to 1e-109 [N]. Its ten tree equations were not solved (about 11,700 Newton runs).

## 6. For an existence proof of the 32-stage method

Krawczyk's test for the 11 equations above, in ball arithmetic. Numbers that must not be 0: the divisors in Section 3 (6xi^2-15xi+10, la_0 la_2 - la_1^2, e1, Ph(W1), J Psi(xi), E1'(W2), leading coefficient for W2), zeta of Lemma A at every stage, all differences of nodes except the equal pairs (4,5), (6,7), (8,9), (11,12), (28,29), det P0, (j^2)_ik, eta_i, 1-th, the determinant for (th4,th6). Minors: dim F_6 = 7, dim F_7 = 10, dim F_8 = 14 on the left half, and the rank conditions of the right half.
To write out: the consistency of stages 10 to 14 as identities in (xi,z1,W1), and that sigma = 0 at earlier stages with the same node, for the pairs (8,9) and (11,12). Measured dimensions F_2..F_8 of the method: 1, 2, 3, 5, 7, 10, 14 [N].

## 7. 31 stages: the linear part is solved numerically; the tree equations have count 0

**A relation that the table in Section 2 misses [P].** For the right end I alpha, y = (s-w')(s-w'')v0 is in Uh_7(13'), and partial integration gives Jy = (s-w')(s-w'')om - J((2s-w'-w'')om), which is in <om, s om, s^2 om, J om, Js om, J^2 om>. So a functional of order 8 at 14' with value 1 on om needs the node w' or w''. Otherwise 14' kills om, and then:
- 14': functional that kills om, s om, s^2 om, J om, Js om, J^2 om, K; node p0 = nu(sy)/nu(y).
- 15', 16': functionals 1, a, a^2 on om, s om, s^2 om and 0 on J om, Js om, J^2 om, K; **the nodes a, a' are free.** Uh_7(16') = <J om>.
- w', w'' enter only p0: **they are hidden parameters.** So there are eight hidden parameters (r2, r3, x6, x8, x10, th, w', w''), and c, D, a, a' are visible.

*Join:* J^2 om and (s-X)J om are orthogonal to L = U_7(14) (8 equations), and s^2 om - (a+a')s om + aa' om - th' J om is orthogonal to L for some a, a', th': one more equation, det(B(f,l)) = 0 for f in <om, s om, s^2 om, J om>, l in L. Then a, a' are the roots of a quadratic equation and must be real.
- **Left (8,2) (`../order15/NOTES.md`, 9b): x, w, al, w3, w4, a4 and c, D, X: nine unknowns, nine equations; then eight tree equations in eight hidden parameters.** Count 0 and 0.
- Left (9,1): one unknown too few for the join (linear count -1), four tree equations.

**Linear solutions [N].** `s31.py` (adapted from `../order15/s28.py`): three equations in (c, D, X), by the same elimination. Two runs of 60 s: 127 zeros. `lin31b.jl` refines them (300 bits). Most are useless: one weight is 0 for all hidden parameters. The others give right parts that are consistent to 1e-84, and all moments of degrees 0 to 15 hold, with 31 stages.
**Rank [N]:** at the three usable solutions of these runs the 8 x 8 Jacobian of the tree equations has rank 8 (pivots down to 1e-14 in 300-bit arithmetic; rounding is at 1e-85).
So 31 stages is a matter of solving eight equations in eight unknowns (`o31.jl`, `nl31.jl`) for one of the linear solutions.

**Word test [N]** (`build31.jl LINFILE words 5 1`, `logs/words31.log`): the 31-stage tableau from linear solution 5 with random hidden parameters satisfies all words of length <= 12 and 4096 random words of each of the lengths 13, 14, 15 to 2e-219. Length 16 fails (12). So 31 stages suffice numerically for order 16 on linear problems; this tableau is not of order 16 for nonlinear problems.
**Ten usable linear solutions:** `logs/linear31_usable.txt` (case, x, w, al, w3, w4, a4, c, D, X; 300 bits), from 661 zeros (two runs of 60 s, two of 480 s). Useless zeros (one weight identically 0): 45.

**Reduction of the eight tree equations [N, one linear solution, one point, 300 bits; `red8.jl`, `tmp/t11.jl`].** T_p: value of t_p at stage 31; D_pq = sum b (c-y4) t_p t_q, y4 = 1-c the node of 4', 5'; S_pq = sum b t_p t_q = S0_pq + g de_p de_q, with de_p the difference of t_p between the stages 4' and 5'.
- T, D, S0 do not contain th; de_1/de_2 depends only on w', w''.
- T_p depends on r2, r3 only through the weight b_1 of the classical opening (first derivatives).
- The eight equations are equivalent to T = 0 (2), D = 0 (3), S = 0 (3), if K(c)-e_31/b_31 is independent of t_i, ct_i in F_8 on the live stages [P, short, as Lemma D of the order-14 check].
- **So th decouples: seven equations T_1 = T_2 = 0, D_11 = D_12 = D_22 = 0, de_2 S0_11 = de_1 S0_12, de_2 S0_12 = de_1 S0_22 in r2, r3, x6, x8, x10, w', w''.** Then one equation for th (whether it always has a real solution was not checked here).

**Searches (no zero).** For the ten linear solutions, double precision, random starts ranked by the length of the Newton step, then damped Newton:

| program | equations | starts sampled | Newton runs | zeros |
|---|---|---|---|---|
| `nl31.jl`, 3 x 600 s | 8 | 6.2 million | 248,144 | 0 |
| `nl31r.jl`, 3 x 900 s | 7 (th eliminated) | 6.6 million | 331,680 | 0 |
| `nl31r.jl`, 3 x 600 s, best 5 of each 1000 starts, only starts that satisfy the sign condition | 7 | 6.2 million | 30,790 | 0 |

Earlier versions of `nl31.jl` reported "zeros"; all had a weight eta near 0 and are false.

*Do not take these runs as evidence against 31 stages:* no planted problem was tried, and at order 14 the same kind of search failed on every planted problem although solutions exist.

**Next steps, in this order.**
1. As at order 14 (`../order14_nonlinear2/NOTES.md`, Section 5, `grid5.py`): T_1 = T_2 = 0 gives one equation that should not contain r2, r3 (perhaps not x6 either; the test in `tmp/t11.jl` ran into its time limit), and b_1. Solve it for w'' on a grid, then D_11 = 0 for r2 by one-dimensional root finding, then Newton's method for the rest. Five unknowns remain, so the grid has three or four dimensions.
2. The sign condition of `../LEADS.md` (k = 7, r = 2; function `signs` in `nl31r.jl`, where the stages 4', 5' get one free sign) does not help: it excludes only 0.3% of the random starts.
3. More linear solutions (`s31.py`, then `lin31b.jl`), and those with moderate weights. Double precision may be too short: pivots of the Jacobian go down to 1e-14.
4. Other right ends, not tried: type B ends (two stages of order 7 with Uh_5(11') = 0) with the left part (9,1). Count [C]: linear 0, four tree equations against six hidden parameters, if no relation like the one above interferes. The program for this was not finished.

Searches before this was understood, which mean nothing for 31 stages: `lin31.jl`, `rel31.jl`, `cx31.jl` (left (9,1), count -1: no zeros), `red31.jl`, `run31.jl` (the node of 15' was computed as a root of a polynomial that is identically 0). `mod31.cpp` (modulo primes) showed this: 15' exists for every node.

## 8. Mistakes

- The first count for 31 stages (table in Section 2) was -1 for (8,2) with I alpha. The relation for Jy changes it to 0.
- Zeros with eta close to 0 are false in all searches that scale the equations by the sum of absolute values. In `nl31.jl` a factor that removes the poles made this worse; now the iteration may not change the sign of a weight eta or reduce it by more than a factor 0.15 per step.
- In `mid31` the nodes a, a' were first in the wrong unit. The consistency test of Lemma A showed this.

## 9. Files

32 stages: `o16.jl` (polynomials, Lemma A, right part), `lm.jl`, `o91.jl`, `half91.jl` (left part), `t91.jl` (join and tree equations), `nl91.jl` (search), `build91.jl` (refinement, tableau), `logs/zeros32_b1.txt` (line 2: the stored method). Type (8,2) with 32 stages: `lin32.jl`, `nl32.jl`, `build32.jl`.
31 stages: `s31.py`, `lin31b.jl` (linear part), `o31.jl`, `nl31.jl`, `red8.jl`, `nl31r.jl` (tree equations), `build31.jl` (tableau; the mode that refines the tree equations was never run, because no zero is known).
Tests: `supervisor_alltrees.py`, `check_trees.py`, `structure.py` (copies), `control.py`. Jobs: `jl.sh`, `py.sh`, `sync.sh`. `tmp/`: scratch, not to be committed.

    julia nl91.jl 32 1 160 OUT                                   (search; Julia 1.10 with ForwardDiff)
    julia build91.jl logs/zeros32_b1.txt 2 OUT 110               (tableau, about 1 minute)
    python3 supervisor_alltrees.py methods/s32_p16_first.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 32 16        (about 3 minutes)
    python3 s31.py SEED SECONDS > Z;  julia lin31b.jl LIN Z;  julia nl31r.jl LIN SEED SECONDS OUT 0
