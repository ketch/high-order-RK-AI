# DIRK methods of order 14: 20 stages suffice for linear problems

Date: 2026-12-08. One agent; checked independently in `../../checks/dirk_order14/CHECK.md` (own certificate; no error that affects a result; its small corrections are included here); not peer reviewed, not formalized.
Labels: [P] proved here by hand; [I] proved with interval arithmetic (`certify.py`); [X] exact computation; [N] numerical; [Q] quoted; [C] conjecture or count.
LOWER = `../lower/NOTES.md`, UPPER = `../upper/NOTES.md`. *Linear problems*: y' = M(t)y, that is, the caterpillar conditions b w(A,C)1 = <w(J,t)1>, |w| <= p-1.

**Update 2026-12-11:** the open question of Result 2 is answered: classical order 14 is attained with 20 stages, so 20 is the minimum over the reals (FINDINGS 70; `../order14_nonlinear/`).

## 1. Results

1. **[P]+[I] There is a DIRK method with 20 stages, real coefficients and c = A1 that has order 14 for linear problems.** With the lower bound 20 (LOWER, Theorem 11 [Q]), **the minimum for linear problems over the reals is exactly 20.**
   Decimal version: `methods/lin14_s20.txt` (91 digits, max |a_ij| = 5.0e4, max |b_i| = 6.7). From the file alone, all 16383 words of length <= 13 have residuals <= 3e-90; all 16384 words of length 14 fail [N, `check_cat.py`].
2. **This says nothing yet about nonlinear problems.** The method has classical order 6 only: 3 of the 48 trees of order 7 fail [N, `trees.py`]. Whether order 14 for all rooted trees needs 20 or 21 stages is **open**.
3. [P] Equality at every cut (Theorem 2), the DIRK version of `cgpt/all-cuts-and-lobatto.md`, Section 1.
4. [P] (Theorem 3) In every such tableau F_6 is nonzero on at least 7 stages. So the structure of Zhang's order 13 method (five zero-weight stages that carry all of F_6) **cannot** give order 14 with 20 stages.

## 2. What n = 20, p = 14 forces [P, from LOWER; every field of characteristic 0]

Notation of LOWER: E_k columns of words of length <= k, F_k those with polynomial 0, d_k = dim F_k; hats (Eh, Fh, dh) for rows; h = bA - b(I-C); type O = there is an origin row.
- Both ends have type O: the other cases of Theorem 11 give at least 5q-14 = 21.
- 20 = 8 + d_7 + dh_6 = 8 + dh_7 + d_6, so **d_6 = dh_6 = 5, d_7 = dh_7 = 7**.
- d_6 >= d_3 + 4 (Lemma D) gives d_3 = dh_3 = 1. Then F_2 = Fh_2 = 0 by Lemma 4(d). So h = 0 and Ac = c^2/2 at every stage.
- (d_3,...,d_7) is (1,2,3,5,7), (1,2,4,5,7) or (1,3,4,5,7), at each end.
- The second and the next to last stage are implicit, with c_2 = 2a_22 and 1-c_19 = 2a_{19,19}.

I did not classify all openings. Only the first sequence, with the useful orders of Section 4, is used below.

**Theorem 2 [P].** *Let U_j(s) be the polynomials of the columns in E_j that vanish on the stages 1..s, and W_l(s) the reflected weights of the rows in Eh_l that vanish after s; B(v,u) = int v(1-t)u(t)dt. For 1 <= s <= 19: dim U_7(s) + dim W_6(s) = 7, U_7(s) is the annihilator of W_6(s) in tP_6 with respect to B, and K = t P_6^{(1,1)}(2t-1) is in U_7(s). The reflected statement also holds: dim U_6(s) + dim W_7(s) = 7, W_7(s) is the annihilator of U_6(s), and K is in W_7(s).*
Proof. The proof in `cgpt/` uses the diagonal of A nowhere. A column with first nonzero position i and a row with last nonzero position i have a nonzero product, so orthogonal spaces have disjoint pivot sets. E_7 and Fh_6 have dimensions 15 + 5 = 20, so their pivots partition the stages. F_7 and Eh_6 have 7 + 12 = 19, so they miss one stage r. r is not a pivot of Fh_6, a subspace of Eh_6, so it is a pivot of E_7.
Polynomials in E_7 and Eh_6 are unique (LOWER, Lemma 3(a), type O, 2*7 <= 14). Counting pivots gives the sum 8 - [r <= s]. With the origins as first and last stage (LOWER, Lemma 2; the two normalizations involve stages with node 0 and with node 1, so they do not interfere), U_7(s) is in tP_6 and W_6(s) in tP_5. The pairing is int t(1-t)(..)(..), of rank 6, and the order conditions make the spaces orthogonal, so the sum is at most 7. s = 1 gives r = 1. QED
- **No separate count for ends of type N is needed**, since these have at least 21 stages.
- Step relations [P]: (J - a_ss)U_6(s-1) and (t - c_s)U_6(s-1) are in U_7(s), because (A - a_ss)x and (C - c_s)x vanish through s if x vanishes through s-1.
- *Jump sequences.* Put the 18 inner stages in classes: a = pivots of F_6 (5), b = pivots of F_7 not of F_6 (2), c = pivots of Fh_6 (5), d = pivots of Fh_7 not of Fh_6 (2), x = none of these. If o stages are in b and d, there are 4+o stages x; U_6 drops at x and at b without d, U_7 at x and at d without b [P]. The method found here has the sequence **aaaaa bb xxxx dd ccccc**. I did not list the other sequences that satisfy the step relations: for linear problems existence is settled.
- *Calibration* (`cuts.py`): Zhang's order 12 method with 15 stages, modulo a prime, has sum 6 at all 14 cuts, d_5 = 3, d_6 = 5 at both ends [X]. The 20-stage method has sum 7 at all 19 cuts and d_6, d_7 = 5, 7 at both ends [N; smallest accepted pivot 6e-10, largest rejected 4e-88].

## 3. Joining and adding stages for DIRK methods

The splitting criterion (Theorem J of `one_more/pattern`) holds for lower triangular A: this is Theorem 3 of UPPER, already proved and checked there. Its proof uses that the diagonal blocks have no common node; the normalization also needs its number z_1 to be nonzero, which holds here (certified in the check). Stages are added with UPPER, Lemma 2': a move (j, kappa, x, nu) needs a functional nu on tP_{j-1} that vanishes on (J-kappa)U(j-1) + (t-x)U(j-1), and replaces U(i) by its intersection with ker nu for i <= j. Upper bounds for the spaces U are enough.

## 4. The reduced system (linear problems)

**One half: origin and 9 stages.** kappa = diagonal entry, x = node. Number of parameters from [X] (`tmp/e2.py`, random parameters modulo a prime; all new nodes are different from the old ones):

| stage | useful orders | kappa | free | dim U(4), U(5), U(6), U(7) afterwards |
|---|---|---|---|---|
| 2, 3, 4 | 12, 23, 34 | all nonzero | 4 together with stage 5 | 3 5 6 7 |
| 5 | 345 | 0 | (two of the 4 do not influence later stages) | 2 4 6 7 |
| 6 | 45 | kappa_6; x a root of a quadratic | 1 | 1 3 6 7 |
| 7 | 456 | 0 | 1 (x) | 0 2 5 7 |
| 8 | 56 | free | 2 (kappa, x) | 0 1 4 7 |
| 9 | 567 | 0; x a root of a quadratic | 0 | 0 0 3 6 |
| 10 | 67 | free; x a root of a cubic | 1 | 0 0 2 5 |

Stage 5 has node xi and moments x_j = nu(t^j)/j! with (j+1-theta)x_{j+1} = xi x_j (LOWER, 4.1). theta and xi are parameters; kappa_3, kappa_4 are free and do not enter the reduced system [P]. So each half has 7 relevant parameters. **Three explicit stages have three useful orders (5, 7, 9), so each end contributes 3 to the count x of `moderate/dirk2`, Section 4.** Its count x >= 6 is right; that known seeds reach only 4 is no obstruction for linear problems.

**Both halves.** The second half is a reflected half with its own parameters (V for U). U(5) = V(5) = 0, so the criterion is <V(6),U(7)> = 0 and <V(7),U(6)> = 0. U(7) = U+JU+tU for U = U(6), because the right side has dimension 5 (certified below), V(7) likewise, so it is enough that the 12 numbers X = B(v,u), Y = B(v,Ju), Z = B(v,tu) vanish (u, v in bases of U(6), V(6)) [P].
The relation between the six vectors U, JU, tU in the 5-dimensional U(7) gives two linear relations between these numbers, and the reflected one gives two more. So **8 equations for 14 parameters** are left. The Jacobian has rank 8 at all zeros examined [N]: the family has 6 parameters, and 4 more with kappa_3, kappa_4 and the reflected ones.

**Search** (`search_lin.py`, double precision LM): 2 zeros in the first 46 starts; 8 more in about 6 minutes on two cores (stopped). `improve.py` moves along the family to nodes of moderate size; its best result is `zero_lin.txt`.
**Tableau** (`build_lin.py`): Newton's method with 130 digits, the halves by Lemma 2', then a linear system for the 120 remaining unknowns; it has a unique solution.

**Certificate [I]** (`certify.py`, `certify.log`, 3 s; the equations are set up again and nothing is imported).
- 14 equations in 14 unknowns: 8 of the 12 pairings, and one equation for each of the six nodes x_6, x_9, x_10 and reflected ones. The other 6 parameters are fixed. Krawczyk's test: box radius 1e-60, image radius 1e-89, so there is a unique zero in the box.
- At the zero: the 4x4 matrix that gives the other four pairings from the relations is nonsingular; dim(U+JU+tU) = 5 for both halves; nu_7 != 0 on U(4) and nu_9 != 0 on U(5), so U(5) = 0.
- All nodes of a half are distinct, the halves have no common node (the smallest distance is 0.013), and all numbers z in Lemma 2' are nonzero. So the halves exist and can be joined.
- The entries of eta in the second half, computed as in Lemma 3 of `checks/one_more_pattern/CHECK.md`, are nonzero. So eta = 1 and c = A1 after scaling. They agree with the weights in the file.
- *Controls that must fail, and do:* center shifted by 1e-50; one moment changed by 1e-50 after the center was computed.

**Calibration of the solver** (`calib13.py`): order 13 with 18 stages, two halves with 1+8 stages (a subfamily): 3 zeros in 51 starts [N]. These were not built as tableaux or compared with Zhang's method. The solver was not run for order 12 with 15 stages; only the dimensions and cuts of Zhang's method were tested.

## 5. Nonlinear problems (all rooted trees)

**Lemma 4 [P].** *Let a 20-stage method have order 14 for all rooted trees, and let Fn_k be the columns of combinations of forests of degree <= k with polynomial 0. Then Fn_6 = F_6 and Fn_7 = F_7. For y in F_6 the row (b_i y_i) is in Fh_6.*
Proof. Fn_6 is orthogonal to Eh_7 (6+7 = 13), and F_6 is the annihilator of Eh_7 (dimensions 5 + 15). Fn_7 is orthogonal to Eh_6 and to the origin row, and 12 + 1 + 7 = 20. For x in E_7 the product yx has degree <= 13 and polynomial 0, so sum b_i y_i x_i = 0, and Ann(E_7) = Fh_6. QED
So with m = Ac^2 - c^3/3, which spans F_3, m^2 is in F_6 and cm^2 in F_7. The linear method violates this.

**A simple sufficient structure [P].** If F_6 = span(e_2,...,e_6), a method of linear order 14 has order 14 for all trees: b = 0 on these stages because bF_6 = 0; the others have no error through degree 6, so a product of two errors there has degree >= 14; and rows bw with |w| <= 7 vanish on e_2..e_6. This is the structure of Zhang's order 13 method ("eight old rows": origin, five stages, two evaluations). At order 14 it is impossible, also for linear problems:

**Theorem 3 [P]** (every field of characteristic 0). *Let a tableau with 20 stages and eta = 1 have order 14 for linear problems. Let S be the set of stages where some element of F_6 is nonzero, and H the rows on S orthogonal to F_6 (dim H = |S|-5). Then |S| >= 7, and if |S| = 7, then H = <h, hC> with a row h that is not an eigenrow of C.*

*Hermite lemma.* For distinct nonzero y_1, y_2, y_3 the functionals f -> (Jf)(y_i), f(y_i) are independent on tP_5: F = Jf runs through t^2P_5, and the determinant is -(y_1y_2y_3)^4 prod (y_i-y_j)^4 [X, `hermite_check.py`].

*Proof.* Stages not in S are called live. If i is live, x in E_6 with polynomial f has the entry f(c_i). If h in H is an eigenrow, hC = c*h, then hx = (h1)f(c*). Call the unit rows of live stages, and eigenrows in H with h1 != 0, *evaluation rows*; they have a node (c_i or c*) and a position (their last nonzero entry). Rows orthogonal to F_6 have functionals on P_6 that span its dual, and dim H <= 2, so there are at least three distinct nonzero nodes.
Take one evaluation row for each of the three distinct nonzero nodes that appear first. Suppose a combination r != 0 of them is orthogonal to F_7, and rA is a combination of evaluation rows and of rows with functional 0 on tP_5. Since AF_6 is in F_7, rA is orthogonal to F_6, and its support ends where r ends, so only the three nodes and 0 occur. For x in E_6 with polynomial f, r(Ax) = (rA)x reads sum al_i (Jf)(y_i) = sum be_i f(y_i) with al != 0, against the Hermite lemma.
*Such an r exists if (conditions for r orthogonal to F_7) + (dimension of H modulo eigenrows) <= 2.* (rA restricted to S is in H.) Let H1 = {h in H: hC in H}. Then F_6+CF_6 is in F_7, is supported on S and has dimension |S| - dim H1, and all evaluation rows are orthogonal to it. So at most 7 - |S| + dim H1 conditions are needed.
|S| = 5: 2 + 0. |S| = 6: H1 = 0: 1 + 1; H1 = H (an eigenrow): 2 + 0. |S| = 7: H1 = 0: 0 + 2; H1 spanned by an eigenrow: 1 + 1; H1 = H (two eigenrows, since C is diagonal): 2 + 0. The case H1 = <h>, hC not a multiple of h, gives 1 + 2 and is left. QED
(An eigenrow with h1 = 0 or c* = 0 has functional 0 on tP_5 and does no harm.)

*Numerical counterpart* (`halfn.py`, `leftn.py`, `search_nl.py`): for F_6 = span(e_2..e_6) the reduced equations have real zeros, but the node of stage 9 always coincides with that of stage 7 or 8 and C has a Jordan block. These are not tableaux. Theorem 3 explains this.

**Not covered; open.** |S| = 7 with H = <h,hC>; |S| >= 8, for example a larger set of zero-weight stages or errors at stages with nonzero weight. By hand counts [C] these cases are overdetermined (the linear family has 10 parameters in this branch, and m^2 in F_6 alone gives about 10 equations), but counts are no proof, and structured solutions exist at orders 12 and 13. **No numerical search for a nonlinear method was made outside the case excluded by Theorem 3.**

## 6. Mistakes made on the way

- `cuts.py` first reported d_6 = 9, d_7 = 12 for the 20-stage methods, which is impossible. Cause: 1/(i+1) was computed as a Python double in the numerical branch. I first blamed the large coefficients of an early method; that was wrong. The branch modulo a prime was not affected.
- The control "form" of `certify.py` first changed the moment before Newton's method, which would have tested nothing.
- Early methods had coefficients up to 1e18 because of nodes far outside [0,1] (`tmp/lin_*.txt`).

## 7. What a checker should look at first

(i) `certify.py`: that 8 pairings and the 4 relations give all 12, and that the functionals are the moves of Section 4. (ii) An own test of `methods/lin14_s20.txt`. (iii) Theorem 3: the count of conditions for r, and that only three nodes occur in rA. (iv) The quoted results: UPPER, Lemma 2' and Theorem 3; LOWER, Theorem 11 and Lemma D.

## 8. Next

- Nonlinear: the remaining case |S| = 7, then |S| = 8, with m^2 in F_6 and Lemma 4. If all elements of F_7 vanish at the live stages, their nodes are 0, 1 and the six inner Lobatto nodes [P: e_20 is in E_7 with polynomial proportional to K], a finite problem.
- Linear problems at order 15 (lower bound 23) and 16 (25): the same halves with one more degree.

## 9. Files and commands (one core, under a minute each)

    python3 check_cat.py methods/lin14_s20.txt 14;  python3 trees.py methods/lin14_s20.txt 8
    python3 -W ignore certify.py zero_lin.txt                  # also with "shift" or "form": must fail
    python3 cuts.py z12;  python3 cuts.py methods/lin14_s20.txt
    python3 -W ignore search_lin.py SEED SECONDS OUT;  python3 -W ignore improve.py IN OUT SEED SECONDS
    python3 -W ignore build_lin.py zero_lin.txt 0 NEWFILE 130 0.05 0.10 0.25 0.30      # NEWFILE must not exist
    python3 -W ignore calib13.py 1 45;  python3 hermite_check.py;  python3 seed_curve.py;  (cd tmp && python3 e2.py 1)

`half.py`: one half in double precision. `halfn.py`, `leftn.py`, `search_nl.py`, `seed_curve.py`: the excluded nonlinear case. `check_cat.py` and `trees.py` read only the tableau file.
Workstation: folder `rk_dirk_order14` in the home directory, cores 62 and 63; all jobs were stopped by PID.

**To commit:** `NOTES.md`, all `*.py`, `certify.log`, `zero_lin.txt`, `methods/lin14_s20.txt`, `tmp/ch.py`, `tmp/e2.py`. Not the rest of `tmp/`.

(Note 2026-12-11: this folder was committed on 2026-12-08, commit 3c5ddf5.)
