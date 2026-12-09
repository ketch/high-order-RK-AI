# DIRK, order 17 with 28 stages: a tableau for linear problems exists (numerical); all trees open

Date: 2026-12-09. One AI agent. Not peer reviewed, not formalized. The supervisor tested both tableaux with a separate program (`../../checks/dirk_order17_28/words_own.py`): all words of length <= 16 hold to 1.1e-96 (relative). The proofs by hand, the counts and everything else here were not checked by anyone else.

**Status**

| question | answer |
|---|---|
| parameters minus conditions, linear problems | **positive: 5** visible parameters and 6 hidden ones [H]; confirmed modulo 31, 61, 101 [M] and by ranks over the reals [N] |
| tableau with 28 stages, order 17 for linear problems | **two found [N]**: `methods/lin17_s28_a.txt`, `lin17_s28_b.txt`, real, lower triangular, c = A1, 109 digits. All 131071 words of length <= 16 hold, with residuals <= 1.3e-103; all words of length 17 fail |
| can 29 be proved from linear problems, as 33 was for explicit methods? | **No, if an exact tableau exists near these decimals.** This existence is not proved; Section 4 says what is missing |
| method with 28 stages for all trees | **OPEN.** Nothing was found, and nothing is proved. Counts are negative for the two structures known (Section 6) [H] |

**So the minimum at order 17 is still 28 or 29** (28: `../lower/NOTES.md`; 29: `../order17/NOTES.md`). For linear problems it is 28 once existence is certified. STEP 2 of the task (a proof from linear problems) was not started, because the count is positive.

Labels: [P] proved by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic (counts).
[D] = `../lower/NOTES.md`; [L2] = `../lower2/NOTES.md`; [O16] = `../order16/NOTES.md`; [O16b] = `../order16b/NOTES.md`; [E17] = `../../one_more/order17_32/NOTES.md`.

## 1. Notation
n = 28, p = 17; A lower triangular, C = diag(c_i), b, eta as in [D]. E_k: span of the columns w eta, w a word of length <= k in A, C; F_k: those with polynomial 0; d_k = dim F_k. Hats: the same for rows bw. Pivot of a space of columns: first nonzero position of one of its elements; Piv F_k. e = e_28: last unit column, normalized to Ae = 0, Ce = e (type O, [D]).
V_k: rows on the stages 2..n orthogonal to F_k ([D]); V_k(m): those that vanish after stage m. T_k: polynomials of degree <= k with f(0) = 0 (dimension k). V_k acts on T_k by r f(C)eta. *Functional of r*: this action.
U_k(m): the f in T_k killed by V_k(m). L_k(m): columns of E_k that vanish on the stages 1..m. If all pivots of F_k are <= m, L_k(m) and U_k(m) are isomorphic (column -> polynomial), and I use one letter for both.
J: integral from 0. s = 1-t. B(g,f) = int_0^1 g(1-t)f(t)dt. A prime marks the reflected method (stage i' = 29-i, variable s). Q_1(S) = S+JS+tS. Z = A^2-CA+AC; it maps E_k to F_(k+2).

## 2. What 28 stages force [P], given [D] and [L2]
**Proposition 1.** *Both ends have type O. At both ends d_8 = 9, d_7 = 7, d_6 is 5 or 6, d_9 is 11 or 12. Ann(hat-F_8) = E_8+<e>.*
Proof. 28 is a lower bound, so the tableau has the fewest stages. An end of type N needs 5q-11 = 29 stages (q = 8; [L2], Theorem 2). With two ends of type O, 28 >= dim E_8+1+dim hat-F_8 = 10+d_8+dim hat-F_8 >= 10+9+9 ([D], Theorem 10 and Lemma E). So there is equality. d_8 >= d_7+2 and d_7 >= 7 ([D], Lemmas B, E) give d_7 = 7; d_6 >= 5 and d_7 >= d_6+1.
d_9 >= d_8+2 = 11 ([D], Lemma B, k = 8 <= p-6). Let Pi be the polynomials P of degree <= 9 with P(C)eta in F_9. Then P(0) = 0 and <t^aP> = 0 for a <= 7, so dim Pi <= 1. E_9 is contained in Ann(hat-F_7), of dimension 21, and dim E_9 = d_9+10-dim Pi. So d_9 <= 12. QED

*Comparison with the explicit proof.* For explicit methods d_8 = 11 and d_9 >= 14 is known; the count needs only 11, and this surplus gives the contradiction in [E17]. Here d_8 = 9, and d_9 = 12 is what the count allows and what occurs. There is no surplus.

## 3. The middle stages 14 and 15, and the count
*General position* (an assumption; it describes the tableau found): Piv F_7 and Piv F_8 are contained in {2..10}, Piv F_9 = {2..13}, at both ends.

**Dimensions [P].** As in [E17], 2.4, with Ann(E_7+<e>) = hat-F_9 (both have dimension 12): dim L_8(m) = 18-m for 10 <= m <= 18 and dim L_7(m) = 15-m for 10 <= m <= 15. The middle consists of the eight stages 11 to 18. The same holds at the other end.

**The middle system [P].** Let L_7(14) = <N>, L_7(13) = <N,u>, and for the other end L'_7(14) = <M>, L'_7(13) = <M,m>. N, u start at the stages 15, 14. The rows M, m end at the stages 14, 15. So rows and columns meet only at 14, 15. Scale them to M = (1,0), m = (0,1), u = (1,0), N = (0,1) there, x = c_14, y = c_15, a = a_(15,14).
ZN and Zu are in F_9 and vanish on 1..13, so they are 0. This gives **a_(14,14) = a_(15,15) = 0 and (x-y)a = 0**. So for every word w of length <= 2 (7+2+7 = 16)

    B(row, w(J,t) column) = row w(A_Y,C_Y) column,   A_Y = a E_21,  C_Y = diag(x,y),  row in {M,m}, column in {u,N}.        (S)

Because of tJ-Jt = J^2 the words 1, J, t, J^2, tJ, t^2 are enough if (x-y)a = 0 is added. These are 24 equations for 4*7+3 = 31 numbers, with 2 scalings.

**Elimination (a = 0, x != y) [P].** M is arbitrary (6 parameters). N is the solution of the six linear equations B(M,wN) = 0. u = u_0(x)+la N and m = m_0(y)+mu M, where u_0, m_0 solve linear systems with right sides 1, x, x^2 (words 1, t, t^2) and 0. With S_w = B(m_0,w u_0), B(m,u) = B(m,tu) = 0 determines la, mu, and four equations for M, x, y remain:
 S_J = S_(J^2) = S_(tJ) = 0, S_(t^2)-(x+y)S_t+xy S_1 = 0.
**Only three of them are independent on the main component:** `count_mod.py` takes random M modulo P and all pairs x != y [M]:

| P | regular M | zeros of all four | expected for 3 / 4 independent equations |
|---|---|---|---|
| 31 | 2899 | 108 | 93.5 / 3.0 |
| 61 | 4926 | 92 | 80.8 / 1.3 |
| 101 | 7925 | 94 | 78.5 / 0.8 |

So there are 6+2-3 = **5 parameters**. Over the reals: 3634 random starts for the 24 equations gave 2255 zeros in 60 s (`run_small.jl`, `logs/small1.log`). 505 of them have a = 0, x != y; the Jacobian has rank 24, so 31-24-2 = 5 parameters [N]. 297 have a != 0, x = y (4 parameters, one more freedom of basis). The other 1453 violate (x-y)a = 0, which was not imposed, and are discarded.

*Second count [H], as in* `../order17/NOTES.md`. A half with 14 stages has 9 visible parameters (6 for ten stages, 0, 0, 1, 2 for the stages 11 to 14). The join is B(U'_8(14),U_8(14)) = 0: 16 numbers with three relations by partial integration. 9+9-13 = 5. (At a zero the Jacobian of this form has rank 17 of 24 unknowns, not 19, because a_(14,14) and a_(15,15) enter like double roots. This is why a direct search in this form is bad. With a_(14,14) = a_(15,15) = 0 added the rank is as expected.)
*Hidden parameters:* one in the stages 2 to 10 of each end and the diagonal entries of the stages 3 and 4, as at order 16 ([O16], Section 8): 3 at each end, 11 in all.

## 4. From the middle to the ends
Let P = <N,u> and U_8(14) = <N,tN,JN,Ju,(t-x)u>. At the zeros used these five polynomials span a space of dimension 4, at both ends. (They are orthogonal in an 8-dimensional space; both dimensions are >= 4, so they are 4 exactly [P].) So dim Q_1(P) = 5.

**Stage 13.** Find v in T_7 outside P, k, z with (J-k)v and (t-z)v in Q_1(P): k = a_(13,13), z = c_13. Six linear equations for v modulo P (5 numbers), two unknowns k, z: finitely many solutions; one to three real ones were found for the examples looked at. Put W = P+<v>. Then dim Q_1(W) = 6.

**Lemma 2 [P]** (the stages 2 to 12 give no further equation). *Let W in T_7 have dimension 3, dim Q_1(W) = 6, let Ph be the two-dimensional space of functionals on T_8 that kill Q_1(W), and U = {f in T_7: Ph(Jf) = 0}. Suppose dim U = 5 and U cap Q_1(W) = W. Then (i) for ph in Ph, ph(t .) on U is the restriction of an element of Ph; (ii) the space X = {f in T_6: ph(Jf) = ph(J^2f) = 0 for ph in Ph} has dimension >= 2, and X, JX, tX are contained in U.*
Proof. W is in U. (i) On U, Ph restricts injectively to functionals that vanish on W, and these form a space of dimension 5-3 = 2. ph(t .) vanishes on W too. (ii) X is given by four equations in dimension 6. X and JX are in U by definition. For f in X: Jf is in U, so ph(tJf) = ph_1(Jf) = 0 with ph_1 in Ph by (i), and ph(Jtf) = ph(tJf)-ph(J^2f) = 0. QED
So X = U_6(10), U = U_7(10), and c_11, c_12 are the eigenvalues of the 2 x 2 matrix of t in (i); these stages are explicit. X is a plane as in [O16], Section 5, given by six numbers (g, nu).

**Stages 2 to 10** for a given plane X: 9 equations for 10 unknowns. Solved by continuation from real ends (`both28.jl`, programs of [O16]).

**What a proof of existence needs.** (a) An interval Newton test for (S) (24 equations, rank 24), for stage 13, and for the stages 2 to 10 at both ends; these are regular systems. (b) The inequalities in Lemma 2, different nodes, and the nonzero numbers in Lemmas A and B of `../../checks/dirk_order15/CHECK.md` (with lengths <= 16). For Lemma B one also needs B(M,U_9(14)) = 0. This follows as in [E17], Lemma 3: B(M,.) on T_9, and its compositions with J and t, kill U_8(14); if no row of V_7(14) acts as 0, B(M,.) is the functional of a row in V_9(14). The step from this list to a theorem was not written out.

## 5. The tableaux [N]
From 505 zeros with a = 0 the program `run_back.jl` made 2023 pairs of real visible data (`logs/back2.log`). `both28.jl` found real stages 2 to 10 at both ends for one of them in about two and a half minutes on one core. `build28.jl` (520 bits) assembles the tableau: Newton's method converges quadratically to 1e-153, the Jacobian has rank 25 of 32 unknowns (singular values 5.5e-2, then 3e-11), so 7 = 5+2 parameters as counted, and the diagonal entries of the stages 3, 4, 3', 4' are free (.1, .15 here).

`check_words.py` reads only the file and computes c = A1. Every word of length <= 16 is a product of a row and a column of length <= 8.

| test | result |
|---|---|
| all words of length 0..16 (131071) | largest residual 1.3e-103, largest relative residual 1.1e-96 (`logs/check_lin17_s28_a.log`) |
| all 131072 words of length 17 | all fail, largest residual 3.1e-9 |
| a_(20,15) changed by 1e-40 | residuals up to 3e-38, all words of length 7 to 16 fail (`logs/check_perturb.log`) |
| the same program on the known method with 29 stages | length <= 16 holds (1.5e-106), length 17 fails |
| dimensions (`../lower2/dims.py`, `logs/dims_a.log`) | d_1..d_11 = 0,0,1,2,3,5,7,9,12,15,18 at both ends; orders of the stages 2,3,4,5,5,6,6,7,7,8,8,8,9,9,...: Piv F_9 = {2..13}. This is the structure of Section 3 |
| all trees (`../../checks/dirk_order15/supervisor_alltrees_dirk.py`) | orders 1 to 6 hold; order 7 fails (1.7e-5). **It is not a method of order 17 for nonlinear problems** |

Sizes: max |a| = 7.5e7, max |b| = 242, min |b| = 1.0e-10, smallest node distance 1.1e-3. 
**Second tableau, `lin17_s28_b.txt`** (`both28.jl` with seed 2, about seven minutes; `logs/both2.txt`, `build2.log`, `check_lin17_s28_b.log`, `dims_b.log`): all words of length <= 16 hold, largest residual 1.3e-103; all words of length 17 fail (2.5e-9). The same dimensions and the same rank 25. Trees: order 7 fails (1.4e-4). max |a| = 1.2e6, max |b| = 2.4e3, min |b| = 4.2e-9, smallest node distance 3.0e-4. No attempt was made to find better ones.

## 6. All trees: what is known
Nothing here is a proof of impossibility.

**Proposition 3 [P].** *Let a method with 28 stages satisfy all trees of order <= 17, with c_1 = a_11 = 0 (so that e_1 is the origin row). Let H_k be the span of all combinations with polynomial 0 of the stage vectors of forests with at most k vertices. Then H_8 = F_8. In particular componentwise products satisfy F_iF_j in F_8 for i+j <= 8.*
Proof. A row bw, |w| <= 8, kills H_8: these are conditions of order <= 17. A column of H_8 is 0 at stage 1. By Proposition 1 for the reflected method, Ann(F_8) = hat-E_8+<e_1^T>. So H_8 is in Ann(Ann(F_8)) = F_8. QED

**Two structures were studied at 25 stages of order 16,** where the ends have the same d_6, d_7, d_8 = 5, 7, 9. Z0: set of stages with weight 0.
- *Type t7* (Z0 = {2..8}, F_6 supported on Z0, one live defect of degree 7; [O16], Section 7). The left end has 4 visible parameters instead of 6, so 3 of the 5 remain. The stages 11, 12, ... must be free of defects of degree 6: one equation kappa_s = 0 for each of them. With four such equations (stages 11 to 14) the count is **-1 before any tree equation** [H]. The hidden parameters do not enter these equations. Moreover kappa_11 = kappa_12 = 0 force two equal nodes ([O16b], Section 5 [Q], a sketch, ends in general position).
- *Type t6* (Z0 = {2,3,4,6}, one live defect of degree 6). The same 3 visible parameters and 3 hidden ones of the right end, against at least the 9 or 10 tree equations that [O16], Section 2, counts for order 16: **at most -3** [H].

Equal nodes, ends that are not in general position, d_6 = 6, d_9 = 11 and other sets Z0 are not covered by these counts.

## 7. Estimate
- *A proof from linear problems:* impossible if exact tableaux exist. The certificate of Section 4 is comparable to the one for the 29-stage method (`../../checks/dirk_order17/`), without tree equations.
- *Impossibility for all trees:* this needs a classification of the stages with weight 0 at an end with d_6, d_7, d_8 = 5 or 6, 7, 9, with equal nodes, followed by polynomial systems. The same question at order 16 with 25 stages is open, and the explicit proofs give no model, because they use linear problems only. **I expect this to be much longer than explicit order 18, so I stopped here**, as the task says. The two cases should be treated together: the ends are the same, and Proposition 3 has an analog at order 16.

## 8. For a checker
1. `check_words.py` on the stored file, or any other program for the words of length <= 16. Everything else is only the way to it.
2. Proposition 1 (the bound 29 for an end of type N is [L2], Theorem 2).
3. Lemma 2, if the certificate is attempted.

## 9. Programs
Copies from `../order17/` without changes: `base.jl`, `half16.jl`, `halves.jl`, `lin16.jl`, `lrec.jl`, `poly16.jl`, `t7left.jl`, `start14.txt`, `walk.jl` (not used). New: `small.jl`, `run_small.jl` (middle system), `back.jl`, `run_back.jl` (Section 4), `lin28.jl`, `full28.jl` (equations in the numbers of the ends), `both28.jl` (real ends), `build28.jl` (tableau), `count_mod.py`, `check_words.py`, `launch.sh`, `wait.sh` (jobs). Julia 1.10 with ForwardDiff (workstation).

    python3 check_words.py methods/lin17_s28_a.txt 17 [perturb]          7 s
    python3 count_mod.py 101 8000 1                                      seconds
    julia run_small.jl 1 60 small1.txt;  julia run_back.jl small1.txt 60 back2.txt v;  julia both28.jl back2.txt 1 1200 both1.txt
    julia build28.jl both1.txt 1 NEWFILE 520                             about 1 minute; input in logs/both1.txt
    python3 ../lower2/dims.py 11 methods/lin17_s28_a.txt

The enumeration of middle stages modulo 5, 7, 11 that the task suggested for a proof was not made.

**Process.** All searches ran on one core of the workstation. `both28.jl` was stopped twice by its recorded PID; Julia did not exit after the normal signal, and the two processes were ended with signal 9. No job is running. `logs/both1.log` was shortened (messages after the stop signal removed; `both1_clean.log` is the same file), and `logs/back2.log` has long lines cut. The first version of `back.jl` stopped with an index error and gave no output.
