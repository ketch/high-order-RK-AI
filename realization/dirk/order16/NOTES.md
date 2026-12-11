# DIRK methods of order 16: 25 stages suffice for linear problems (numerical); all trees: open

Date: 2026-12-08. One agent. **Not checked independently; no existence certificate.** Not peer reviewed, not formalized.
**Added by the supervisor:** all 65535 conditions for linear problems were tested on both stored tableaux with separate code (relative errors at most 2e-76; order 17 fails). The counts for all trees were not checked.

**Update 2026-12-11:** superseded for all rooted trees: DIRK methods of order 16 with 26 stages were found in `../order16b/` (FINDINGS 79), and the existence of exact ones is proved in `../../checks/dirk_order16/CHECK.md` (FINDINGS 81), so the minimum is 25 or 26. The title, the statements below that no method with 25 or 26 stages was found and that (16,26) was not studied, and "Next", are the state of 2026-12-08.

## 0. Status
- **Linear problems, (16,25) [N].** `methods/lin16_s25_4.txt` and `methods/lin16_s25_2.txt` are real DIRK tableaux (A lower triangular, c = A1, 25 stages, 109 digits). From the file alone (`check_cat.py`, `logs/check_lin16_s25_*.log`) all 65535 words of length <= 15 hold with residuals <= 5.7e-105 (file 4) and <= 4.4e-107 (file 2); all 65536 words of length 16 fail (largest residual 4.5e-9 and 1.1e-8). The lower bound is 25 (`../lower/NOTES.md`, Theorem 11 [Q]), so 25 is the minimum for linear problems once existence is certified.
  Control: a_20,15 of file 4 changed by 1e-40 gives a residual of 2.6e-42 already at length 9.
  Sizes: file 4: max |a| = 1.0e6, max |b| = 10.1, min |b| = 2.9e-6, node distance 2.3e-3; file 2: 1.5e6, 8.9, 2.5e-9, 4.3e-3. No attempt was made to make the coefficients small.
  These are not methods for nonlinear problems: file 4 satisfies all trees of order <= 6 and violates 3 of 48 trees of order 7.
- **All trees: no method found with 25 or 26 stages.** At 25 stages the two structures considered are overdetermined by count: type t6 by about 4 to 6, type t7 by one (Section 7). These are counts, not proofs.
- **(16,26) was not studied**, neither for linear problems (25 suffice) nor with type t7.

**Next.** (1) Certificate for `lin16_s25_4`: 24 unknowns, 18 independent equations (singular values 6.5e-4, then 1.2e-9), 6 unknowns fixed. (2) Count type t7 at (16,26): where the spare dimension goes, with kappa_s = 0 for the middle stages included from the start, and a test of the rank modulo a prime before any real search. (3) Decide whether kappa_12 = 0 and kappa_13 = 0 are independent of the other equations at (16,25); if one of them is dependent, t7 at 25 stages has count 0.

**Read Sections 2, 4 and 6 together with Section 7, which corrects the counts for type t7 given there.**

Labels: [P] proved here by hand; [X] exact; [M] exact modulo a prime; [I] interval arithmetic; [N] numerical; [Q] quoted; [C] conjecture or count.
Notation of `../order15/NOTES.md` and `../../checks/dirk_order15/CHECK.md`: F_k = columns of words of length <= k with polynomial 0 ("defects"), d_k = dim F_k, hats (dh_k) for rows; U(j), V(j) = residual polynomials of the left and right end in tP_{j-1}; J = integral from 0; B(v,u) = int v(1-t)u(t)dt; K^Z = columns supported on Z; "live" stages: those with weight b_i != 0. delta_x f = f(x).

## 1. Forced structure at (16,25) [P, from ../lower/NOTES.md, Theorem 11, and the proof of Theorem 2 in ../order14/NOTES.md with 7, 6 replaced by 8, 7]
- Both ends have type O; d_7 = dh_7 = 7, d_8 = dh_8 = 9 (25 = 9+d_8+dh_7 = 9+dh_8+d_7). d_6 = 5 is used below (6 is not excluded by this count).
- The pivots of F_8 at the left are stages 2..10, so the ends are those of order 14 (10 stages, dim U(6), U(7), U(8) = 2, 5, 8) and there are **five middle stages**, each useful at 7 and 8 from both sides.
- The first middle stage is explicit and useful at 6, 7, 8 if U(7) = U(6)+JU(6)+tU(6): a functional nu that kills U(6) satisfies nu(Ju) = k nu(u) = 0, nu(tu) = x nu(u) = 0, so it kills U(7). The same holds at the right.
- *Reformulation.* Let M, M_J, M_t be the 5 x 5 matrices B(v,u), B(v,Ju), B(v,tu) for v in V(7), u in U(7). The two ends can be completed iff M is regular and M^{-1}M_J, M^{-1}M_t are triangular in a common basis, with the second one diagonalizable (then the middle block of A, C is this pair).

## 2. Structures for all trees at (16,25), with counts
- **F_7 supported on zero-weight stages (products of defects then have degree >= 16, no tree equations): impossible with 25 and 26 stages [P, sketch]** if three live nodes are distinct. With d_7 = |Z| and d_6 = 5: the functionals f(x_i), (Jf)(x_i) of the first three live nodes are independent on tP_5 (Hermite lemma, ../order14/NOTES.md, Theorem 3), but all of them lie in the span of the rows on Z orthogonal to F_6 (|Z|-5) and the three evaluations. So |Z| >= 8. With the same lemma on tP_6, d_8 >= |Z|+3. So n >= 9+11+7 = 27, which is the number that D. K. Zhang states.
- **Type t6** (Z = {2,3,4,6}, one live defect of degree 6, as at orders 14 and 15): about 9 or 10 tree equations [C] (sum b t x for x in F_9 on the live stages, 8 numbers; sum b h^2, sum b c h^2) for 4 or 5 parameters. Overdetermined.
- **Type t7** (new): Z = {2,..,8}, F_6 in K^Z, F_7 = {x in K^Z : hx = 0} + <t>, with one live defect t of degree 7; the rows on Z orthogonal to F_6 are h, hC. Then F_8 = K^Z + <t, ct>, and the only tree equations are **sum b t^2 = sum b c t^2 = 0** [products of degrees (7,7), (7,8)].
  Left end: rows of order 7 at the live stages 9, 10 are e_9 - t_9 h, e_10 - t_10 h. Count: 6 parameters for stages 2..8, one equation for hC, one for stage 9, none for stage 10: 4 parameters, as for type t6.
  **Such left ends exist over the reals [N]** (`half16.jl`, function `t7`; `tmp/l1.jl`: several regular zeros with distinct nodes, e.g. nodes of stages 5..10 about .525 1.397 1.311 .450 1.769 .850).
  The same end at (14,20) would give all trees without any tree equation; not studied before.
- Expected total for t7 at (16,25): 4 (left) + 9 (right, with k_3, k_4) - 8 or 9 (join) - 2 = 2 or 3 parameters [C]. The join count is tested next.

## 3. Join: count for linear problems
After stages 11 and 12 (explicit, useful at 6, 7, 8; nodes are roots of cubics) and the reflected ones at the right, U = U(7) and V = V(7) have dimension 3 and one middle stage 13 (diagonal entry k, node x, both free) is left. The equations are: the 3 x 3 matrix M = B(V,U) has rank 1, B(V,JU) = kM, B(V,tU) = xM.
The three linear relations between U, JU, tU (9 vectors in the 6-dimensional U(8)) and the three reflected ones leave a 9-dimensional space for the 27 numbers (M, M_J, M_t) [N, `tmp/rel.jl`, 3 random pairs of general halves; a fourth one was degenerate]. So there are **8 equations for 7+7 parameters: (16,25) is not overdetermined for linear problems; expected family of 6 parameters, and 4 more (k_3, k_4 at both ends) [C]**. For type t7 at the left: 4+7-8 = 3, and 2 more from k_3, k_4 of the right end, minus 2 tree equations: **3 parameters [C]**.
Left ends of type t7 from the live side: `t7left.jl` (545 real ends in 400 random samples, `tmp/s7.jl`; whether stages 2..8 are real was not tested there).
Searches: LM from random pairs of general halves (`tmp/cnt.jl`), 4742 starts: no zero, smallest residual 6e-3.

**Modulo 17 [M]** (`match16.cpp`): random left ends with 12 stages and right ends with 13 stages (with the middle stage) are matched by a 64-bit hash of (U(7), U(8)). Eight equations mean that about N_L N_R / q^9 matches are expected. General left ends: 2 matches, 2.6 expected (`logs/match17_gen.txt`). Left ends of type t7 (linear conditions only): 8 matches, 2.8 expected (`logs/match17_t7.txt`). Matches come in pairs that differ by the exchange of stages 11' and 12', so they are not independent. The halves have common nodes (unavoidable with 25 stages and q = 17), so **no complete tableau modulo a prime was built**; the test of the linear equations from the definitions is the one over the reals (Section 0).
Real search with pools of ends and screening of all pairs: `tmp/sj.jl`.

## 4. Type t7, all trees: the conditions (correction of the count in Section 2)
K^Z is contained in F_8 but not in F_6 or F_7. So products of two defects of low degree need care: m spans F_3 (supported on Z), and **h(m^2) = 0 and h(c m^2) = 0** are needed, so that m^2 is in F_6 and the products of F_3 and F_4 = <m, cm> are in F_7 (this is also necessary for order 16: the argument of ../order14/NOTES.md, Lemma 4). Products of degree >= 8 that are supported on Z are in K^Z, hence in F_8.
**Lemma [P, sketch, not checked].** *Let a 25-stage tableau have order 16 for linear problems, with F_2 = 0, Fh_2 = 0, b = 0 on Z, F_6 in K^Z, F_7 = (K^Z with hx = 0) + <t>, F_8 = K^Z + <t,ct>, F_4 = <m,cm>. If h(m^2) = h(cm^2) = 0 and sum b t^2 = sum b c t^2 = 0, all trees of order <= 16 are satisfied.* Reason: the defects of degree i <= 5 are in K^Z; products of two defects are in F_6 (3+3), F_7 (3+4), K^Z (degree >= 8), or, modulo K^Z, t^2 (7+7) and t^2, ct^2 (7+8); at degree 15 also At^2 occurs, and b A t^2 = b(1-c)t^2 = 0.
Count: left end 4 parameters, and k_3, k_4 of the left end against the two equations for m^2 (these four numbers do not enter the linear problem); right end 7 + 2; join 8; live tree equations 2. **Total 3 parameters [C].**
**The left end exists over the reals with the equations for m^2 [N]** (`lrec.jl`, `tmp/lr.jl`): of 104 random live ends, real stages 2..8 were found for 16, and real k_3, k_4 with h(m^2) = h(cm^2) = 0 and distinct nodes for 3 (few random starts, so these are lower bounds). Example: c_2..c_8 = .345 .744 -.067 .702 .735 .755 .657, c_9 = .654, k_3, k_4 = -.1248, .3804.

## 5. Explicit form of the ends [P, for ends with dim(U(6)+JU(6)+tU(6)) = 5 and the relation in general position]
The six vectors U(6), JU(6), tU(6) span the 5-dimensional U(7), so there is one relation Jp + t r + al p - nu r = 0 with p, r in U(6). With F = Jp (F in t^2 P_5, F' = p) it gives
 **U(6) = < F', (F - (F(nu)/F'(nu)) F')/(t-nu) >, U(7) = U(6)+JU(6)+tU(6).**
So a general end enters the linear problem through 6 numbers (nu and the five coefficients of F up to a factor), not 7; one of the 7 parameters of an end is hidden.
**Type t7: p and r vanish at the live nodes x = c_9, y = c_10, so F = t^2 (t-x)^2 (t-y)^2 (t-e): parameters x, y, e, nu.**
The linear problem for t7 is therefore: 10 unknowns (x, y, e, nu; nu' and five coefficients at the right), 8 equations. Hidden: one parameter of the right end, and k_3, k_4 at both ends.

**A real zero of the general linear system was found [N]** (`poly16.jl`, `tmp/ps.jl`, 16 unknowns: the 12 numbers above and the four nodes of stages 11, 12, 14, 15; `logs/linear_zero_gen.txt`): residual 2e-11, middle nodes .335 .849 .709 .530 and x_11.. all distinct, the Jacobian has rank 12 (singular values 3.1e-4, then 2.5e-10). So the family has 16-12 = 4 visible parameters, as the count says (12 unknowns, 8 equations). Tableaux: Section 8.
A second zero was found by the same run. Walks in the family (`tmp/walk.jl`) reach well separated middle nodes, e.g. 0, .765, .172 | .380 | .092, .686, 1 (distance 0.079) [N]. The walk also tries to reach type t7 by continuation (F_left -> t^2(t-x)^2(t-y)^2(t-e)).

## 6. Real linear zeros of type t7 [N]
`tmp/walk7.jl` (walk in the general family towards two double roots of F_left, then LM on the 14 unknowns x, y, e, nu | nu', five coefficients | four nodes) finds real zeros of type t7 within minutes: `logs/zeros_t7.txt`. Example: live nodes c_9, c_10 = .208, .444; c_11..c_15 = .489 .109 .342 .127 .755; e, nu = .074, .553; residual 7e-10, smallest distance of these nodes .018. The Jacobian has rank 12 of 14 (7e-4, then 5e-10), so the family has 2 parameters, as counted.
Next: real stages of the right end (one hidden parameter, k_3', k_4'), then sum b t^2 = sum b c t^2 = 0 for these 2+1+2 parameters (`full7.jl`); then stages 2..8 at the left with the equations for m^2; then the tableau.
The explicit form of Section 5 was tested on 40 random real ends (`tmp/pl.jl`): relation and form hold to rounding for all ends that are not nearly degenerate [N].
The right end of a t7 zero must be recovered from (F', nu'). LM from random starts recovers nothing (0 of 717), **but it also fails on planted problems (0 of 320)**, so this says nothing. `tmp/rc.jl` uses continuation from real ends instead.
Continuation recovers 2 of 6 planted ends (5 of 769 tracks, `logs_ws/rd0.log` on the workstation). For the 6 t7 zeros one track of about 5000 arrived, and the repetition gave two real right ends for zero 3 (`logs/zeros_full_lin.txt`). Whether its left stages 2..8 are real was not tested.

## 7. Correction: type t7 needs three more equations
The argument "K^Z is in F_8, so all later rows vanish on Z" was wrong: the elements of F_6 that are supported on Z in the first 10 stages can be nonzero at the middle stages. The row of stage s >= 11 is z e_s - m'(C-x_s)^{-1} with m' = a r_9 + b r_10 + ..., and its part on Z is a multiple of h(C-x_s)^{-1} with the factor kappa_s = a t_9 + b t_10. **Stages 11, 12, 13 are free of defects of degree 6 only if kappa_11 = kappa_12 = kappa_13 = 0** (equivalently nu_11, nu_12 are combinations of evaluations at the live nodes). For stages 14, 15 and the ten stages of the right end this is then automatic: for the right half with 12 stages the words of length 6 span all rows, so the left parts annihilate F_8 of the first 13 stages, which contains K^Z [P, sketch].
The zeros of Section 6 violate kappa_11 = 0 [N, `tmp/dg.jl`: residual 0.78]; so do random t7 ends (`tmp/im.jl`, `tmp/ob.jl`). They are zeros of the linear problem only.
*Count after the correction.* kappa_11 = 0 is one independent equation for the t7 end (4 -> 3 parameters, rank tested at 15 real examples, `tmp/k2.jl` [N]). With kappa_12 = 0 too, no zero with separated nodes was found in 6895 starts. If it is independent, 2 left parameters remain, and with 6 visible numbers of the right end, 8 join equations and kappa_13 = 0 the count is **2+6-8-1 = -1 [C]**; the hidden parameters (one of the right end, k_3', k_4') cannot help, because they do not enter these equations. So t7 at (16,25) is overdetermined by one, unless the equations are dependent. **This makes (16,26) with type t7 and one more stage the natural next case; it was not counted.**

## 8. The linear tableaux
`tmp/both.jl` recovers real ends for points of the general family (`logs/pool_gen.txt`) by continuation: 12 points with two real ends in about 10 minutes on 8 cores (stopped; `logs/zeros_both_all.txt`, 24 numbers per line: xi, th, k6, x6, x7, k8, x8, x9, k10, x10, x11, x12 for each end; k_3 = .1, k_4 = .15; some have nearly equal nodes).
`build_lin.jl`: Newton's method (520 bits, residual below 1e-148), both halves by Lemma 2' of `../upper/NOTES.md`, then the left parts of the rows of the right half from their functionals. The Jacobian has rank 18 of 24: 6 parameters, as counted, and k_3, k_4 at both ends. The program prints 4e-27 as the largest relative residual of the left rows; I did not look for the reason (the test from the file gives 1e-105).

## 9. Mistakes and failed searches
- The first lemma for type t7 was wrong (Section 7). It was found because the moments sum b c^j of the assembled live part failed from j = 6 on.
- LM from random pairs of ends, 24 unknowns: 4742 starts, no zero. Screening all pairs of pools first gave only degenerate zeros. The explicit form of Section 5 gave 2 zeros in 12625 starts for general ends and none in 5934 starts for t7; the t7 zeros came from walks in the general family.
- `full7.jl` assumes live middle stages. Its values of sum b t^2 for the zeros of Section 6 mean nothing.
- Several runs of `tmp/*.jl` stopped at programming errors and were repeated. One job ignored the normal stop signal and was ended by its recorded PID with signal 9.

## 10. Files and commands
`base.jl`, `half16.jl`, `lin16.jl`, `halves.jl`, `poly16.jl`: ends and join. `t7left.jl`, `lrec.jl`, `full7.jl`: type t7. `match16.cpp`: modulo a prime. `build_lin.jl`, `check_cat.py` (copy from `../order15`). Julia 1.10 with ForwardDiff.

    python3 check_cat.py methods/lin16_s25_4.txt 16                          (a few minutes)
    julia build_lin.jl logs/zeros_both.txt 4 NEWFILE 520                      (line 2: the other method)
    g++ -O3 -o match16 match16.cpp;  ./match16 17 1 10000 12000000 t7 OUT 1   (30 minutes)

**To commit:** `NOTES.md`, `*.jl`, `match16.cpp`, `check_cat.py`, `start14.txt`, `methods/`, `logs/`, and from `tmp/` the scripts quoted above: `ps.jl`, `walk.jl`, `walk7.jl`, `both.jl`, `rc.jl`, `rel.jl`, `k2.jl`, `dg.jl`, `im.jl`, `ob.jl`, `pl.jl`, `lr.jl`, `l1.jl`, `s7.jl`, `sj.jl`, `cnt.jl`. Not the rest of `tmp/`. Jobs: none running.

(Note 2026-12-11: this folder was committed on 2026-12-08, commit 1ad4dfe.)
