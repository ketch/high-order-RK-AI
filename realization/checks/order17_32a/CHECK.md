# Check of the proof that order 17 is impossible with 32 stages (hand part line by line, equations)

Date: 2026-12-09. One AI agent that did not write `../../one_more/order17_32/NOTES.md` ([N17]). Not peer reviewed, not formalized. `../order17_32b/` was not read.

## Verdict

**The reduction by hand ([N17], Sections 2 to 5) is correct, given the quoted results in Section 6 below.** A generalized tableau of order 17 with 32 stages would give a zero of Y1 or Y2 in characteristic 0 with f != 0.
**The equations in `prove17.py` and `direct17.py` are those of the text**, for Y1, Y0, Y2 and D = 4, ..., 7 [X].
So, *if the exact computation of [N17], Section 6, is correct (another check; not repeated here), order 17 needs at least 33 stages*, already for y' = M(t)y, over every field of characteristic 0.

I tried to find an error and found none. No step is missing that needs a new idea. Section 3 lists five short omissions, all closed.

**The programs in `../../one_more/order17_32/` were only read.** None was run or imported. That the stored logs come from these programs is therefore not confirmed here.

Labels: [P] proved or recomputed by hand here; [X] exact over Q; [M] modulo a prime; [N] numerical; [Q] quoted, not proved again.
Notation of [N17]. A, C, b, eta: the tableau; E_k: columns w eta with words w of length <= k in A, C; F_k: those with polynomial 0; d_k = dim F_k; hats: rows bw; a prime: the reflected method; V_k: polynomials of degree <= k that vanish at 0; R_k(m): rows on the stages 2..m orthogonal to F_k; K_k(m): those that act as 0 on V_k; U_k(m): the elements of V_k killed by R_k(m); T_k(s): columns of E_k that vanish on 1..s; Z = A^2-CA+AC; e: last unit column.
(D): r(C-c) is 0 at every stage with node c. (K0): a row r orthogonal to F_2 with rA = 0 and rC a multiple of r is 0. (M9): r in R_8(m) with rA, rC in R_8(m) is in R_9(m) iff 9(rA)(t^8) = (rC)(t^8).
[SP] = `writeup/proof/short_proofs.tex`; [G9], [G9b], [G12] = `../../growth9/`, `../../growth9b/`, `../../growth12/NOTES.md`; [C9b], [C12a] = `../growth9b/`, `../growth12a/CHECK.md`; [16b] = `../../one_more/order16_29b/NOTES.md`.

## 1. Statement by statement

| statement in [N17] | verdict | what was checked |
|---|---|---|
| **2.1** bA != b(1-C), with an end column | n >= 33, correct [P], [Q] | 20+1+12. e is not in E_8 because 2*8 <= 16 (lem:end). dim hat-F_5 >= 6 is quoted; lem:two for k = 5, 6, 7 |
| **2.1** bA != b(1-C), no end column | n >= 33, correct [P] | 20+13. **lem:two for k = 4 is essential here** (without it the count is 32). I redid it: moments from j = 0, recurrence for j = 1..4, quadratic equation for j = 2, 3, 4, cubic one for j = 1..4 |
| 2.1 bA = b(1-C) | correct [P] | 20+1+11 = 32, all equalities, at both ends |
| **2.2** d_9 >= 14 at p = 17 | correct [P], [Q] | Section 2 |
| **2.2** d_9 <= 14, Pi = <tS> | correct [P], [N] | pairings 7+9 = 16; dim Ann(hat-F_7) = 23; d_9+10-dim Pi <= 23 |
| **2.3** [G12] at p = 17 | correct [P], [Q] | Section 2 |
| **2.4** formula and table (T), **dim T_7(17) = 1** | correct [P], [N] | hat-F_9 kills E_7 (9+7 = 16) and e (zero row polynomial), both spaces have dimension 14. All twelve values recomputed. Pivot 16 of F'_9 counts for s = 17, and 15 is not a pivot |
| **2.5** nu = f1', (REC) | correct [P] | nu lives on 1'..15'; R'_9(15) has dimension 1; nu is not a multiple of e, because e is not in E_7; pairings 9+7 = 16; (2.1) on t^1..t^7 gives k = 3..9 |
| **Lemma 1**, (3.1) | correct [P], [M] | all operator identities and all ten values of the rows |
| **Lemma 2** | correct [P], [M] | J(G v0) has t^2 Jv0 with coefficient 1, so the rest of a relation is trivial |
| **Lemma 3** | correct [P], [M] | uses only K_7(16) = 0, (M9) and R_9(16) = <f1>. No uniqueness in E_9 |
| **Corollary 4 with tS** | correct [P], [M] | tS(C)eta is in F_9, so f1 kills tS. U_9(16) is used only as a space of polynomials, so it does not matter that the column 0 has the polynomial tS |
| (R3), Zu = Z nu = 0, b = fz, (U) | correct [P], [M] | |
| **Proposition 5** | correct, complete [P], [M] | q != 0 gives c_17 = z, om = 0; q = 0 gives f = 0. f = om = 0 is excluded by nilpotence; its last step needs uniqueness in E_8 only. Special nodes (z = 0, c_17 = 0) and equal nodes need no separate treatment: nothing is divided by a node |
| **Section 5**, degrees, normalization, coefficients | correct [P], [X] | v0 has order 1 and degree <= 5, so D = deg u0 = 3..7; D = 3 gives dim Q_2(v0) = 3. N has degree <= D and N_1 = 1. mu follows from t^D, since w_D != 0 |
| Section 6, what has to be excluded | correct [P] | Y1 with z != 0: target fz. Y1 with z = 0: Y0, target f. Y2: target f, for om. Together all cases of Proposition 5 |
| Section 6, the method | correct as described [P]; **not repeated** | `prove.py` was read: (a), (b), (c) are done as stated, and `prove17.py` replaces only `generators`. For Y2 with D = 4, 7 and Y1 with D = 7 the number of columns in the table was recomputed by hand |

## 2. The quoted results at p = 17 [P]

Polynomials are unique in E_k for 2k <= 17, so for k <= 8. I went through each use.

- **(F), (Inj), (E), (K0), (D), (M9), [G9] Proposition 4:** statements about rows. They use r(t^j) = r C^j eta and (j+1)AC^j eta-C^(j+1)eta in F_(j+1), not uniqueness.
- **lem:two, lem:onestep:** used for k <= 8 <= p-5 and k = 4. For uniqueness their proofs use only that the column 0 does not have the polynomial t^l (pairing with b), which holds for l <= p-1, and that b, bC, bC^2, bC^3 are independent.
- **[G9b], Proposition 2 and Sections 2 to 4:** columns v0 in E_5 and words of length <= 2 applied to them: E_7. The planes are in E_5, q in E_4.
- **[G9], Proposition 5 (this gives d_9 >= 14).** With d_9 = 13 F_9 is exhausted at 14.
  - K_7(15) = 0: [16b], Lemma 3, for v in E_6. ZAv and ZCv have expressions of length 9 with polynomial 0, so they are in F_9 and vanish on 1..14. The columns that must not be 0 (Cv, Av, A^2v) are in E_8.
  - K_6(13) = 0: Lemma 3 (b) with j = 6. dim Q_2(v) = 6 and Q_2(U) = Q_2(v), so y, ty, t^2y, Jy, tJy, J^2y have columns in E_8 that vanish on 1..14. A or C times such a column differs from the column of the product by an element of F_9 that vanishes on 1..14. So AY, CY, A^2Y, CAY are the expected columns, ZY = ZAY = 0, and A^2Y != 0 by uniqueness in E_8. I redid the cases D = 0, const t, const t^2, const t(t-X).
  - "Stages 15 and 16 exist" holds with 32 stages.
- **[G12], 4.1 to 4.5, (5.1), order of stage 16.** Redone for p = 17: the empty case in 4.1; 4.2 for type A; 4.4 (both cases); 4.5, case (S1) with m3 = 0, and the list of psi excluded by v0 for j0 = 6, n0 = 6; (5.1) in the cases (S1) and (S2), with the repair of [C12a], 2.1; stage 16. Columns occur only in E_5 to E_8. F_9 occurs through R_9, (M9) and the number of its pivots.
  So Piv F_9 = {2..14,16}: 14 pivots, 15 has order >= 9, 16 has order 8.
  4.2 type B, 4.3 and the other cases of 4.5 were only read for their range: they are about functionals on V_8 and columns in E_7, so p = 17 is enough.

**2.2, 2.4 and 2.5 use no result that needs p >= 18.**

## 3. Omissions, closed here [P]

1. **Lemma 1** shows that G v0 and u0 are in U_7(15). That the *columns* B and u vanish on 12..15 follows because F_7 is exhausted at 11, and B, u vanish on 1..11.
2. **Lemma 3** says "the actions of rows of R_8(16)". This is the double annihilator in V_8 and does not need K_8(16) = 0. "ph acts as r0 on V_9" at t^9: r0(t^9) = 9(r0A)(t^8) = 9r1(t^8) = ph(t^9).
3. **Lemma 3 is false for arbitrary functionals**: if stage 16 acts as f -> f'(0), or if c_16 is x or y with certain entries, a second functional of order 9 exists (`local17.py`). As rows these are excluded by (K0) and by [G9], Proposition 4. The proof uses this in R_9(16) = <f1>, so it is correct.
4. **2.5:** the entry of nu at stage 1' (stage 32) need not be 0. It does not matter, because C'^k eta' is 0 there for k >= 1.
5. **2.2:** that S has degree exactly 8 and is unique follows from the Gram matrix of the weight t, which is rational with nonzero determinant, so it holds over every field of characteristic 0.

Notation only: eta' is the starting column of the reflected method in 2.5 and a number in (REC); b is the weights and later a coefficient.

## 4. Why nothing that exists is excluded

[N17], Section 7, says that 2.2 and (T) cannot be tested on stored methods. In the general form for p = 2q+1 they can (`ends17.py`, [N]): Pi_(q+1) is contained in <tS>, d_(q+1) <= n-d'_(q-1)-(q+2)+dim Pi_(q+1), hat-F_(q+1) = Ann(E_(q-1)+<e>) if the dimensions agree, and then the formula for dim T_(q-1)(s).

| method | d_5, ... (left; right) | tS(C)eta in F_(q+1) | formula for dim T_(q-1)(s) | pivots of F_(q+1) |
|---|---|---|---|---|
| order 13, 22 stages | 5 7 10; 5 7 10 | yes, both ends | agrees for all s | 2..11; 2..11 |
| order 15, 28 stages | 5 7 10 13; 5 7 9 13 | yes, both ends | agrees for all s | 2..14; 2..14 |
| order 17, 35 stages (two methods) | 5 7 10 13 17; 5 7 9 12 16 | yes, both ends | agrees for all s | 2..18; 2..17 |

- **Order 13 with 22 stages is the closest analogue:** the count is tight there too (14+1+7 = 22). All statements of the type 2.1, 2.2, 2.4 hold for this method. *The first statement that fails is the gap in the pivots.* The pivots of F_7 are consecutive, so dim T_5(s) falls by 1 until it is 0, and no column vanishes one stage longer than expected. At order 17 with 32 stages 15 is not a pivot and 16 is, and this gives T_7(16) = T_7(17) != 0.
- *Order 17 with 35 stages:* d_8 = 13, 12 and d_9 = 17, 16. The count is not tight and the pivots have no gap.
- *Order 15 with 28 stages:* the same. With 27 stages the count would give d_8 <= 12, so d_8 is 11 or 12, and no gap is forced.
- *Methods of order >= 20 with d_5..d_9 = 5, 7, 9, 11, 14 at one end* have the gap [Q, logs of [C12a] and [N17]]. There dim T_7(17) = 0 [Q]. The step 2.4 does not apply: it needs hat-F_9 = Ann(E_7+<e>), and Ann(E_7+<e>) has dimension n-18, much more than dim hat-F_9 at these n.

## 5. Programs (own; nothing is imported from the repository)

- **`ends17.py` [N]** (100 digits): Section 4.
- **`local17.py` [M]: Sections 3 to 5 with functionals, all nodes in F_P, P = 19 and 23.** All f1 with (2.1) and x != y, all v0, all stages 16, all stages 17 (node, coupling, entries), without the argument of Proposition 5. In all 2574 and 4884 pairs (f1,v0) Lemmas 1 and 2 hold. Lemma 3 holds except in the cases of Section 3, item 3. With f1(tS) = 0: v0 has order 1, xy != 0, u_16 != 0, and (R3) has the stated form.
 Every stage 17 with dim T_7(17) = 1 and dim T_8(17) = 3 satisfies the equation of exactly one of Y1, Y2 with f != 0, with c_17 = z and coupling for Y1, and c_17 != z without coupling for Y2. Both occur, so the statement is not empty. None of the polynomials N found satisfies (REC) for k = 3..9. With fewer equations some do.
 *Limits:* small primes, nodes in F_P; only D = 7 occurs in these lists. This is a test, not a proof.
- **`equations17.py` [X]:** my equations from the differential equations of Section 5 and the moments; the formulas of `prove17.py` (at n2 = w1 = w2 = w3 = 1, b = fz) and of `direct17.py`, typed from their source. In all 12 cases the three sets span the same space over Q.
- **`run_msolve.sh` [M]:** msolve on my equations with f != 0, modulo 1000000007 and 2147482621: Y1 and Y2 are empty for D = 4..7. *Controls:* Y1 without the last equation of (REC) (D = 5, 6) and Y2 without the last two (D = 6, 7) are not empty. Emptiness modulo a prime does not prove emptiness over Q.

Errors of my own on the way: the bound for d_(q+1) in `ends17.py` was first too small by 1 (e may lie in E_(q+1)), and the order-13 method showed it. The first version of `local17.py` was too slow; it ran longer than the limit of one minute and was stopped.

## 6. Quoted results used [Q]

[SP]: lem:min, lem:sep, lem:growth, lem:end, lem:reflection, lem:opening, lem:six, lem:typezero, lem:onestep, lem:two. dim hat-F_5 >= 6 if bA != b(1-C) and there is an end column (`../../order12/NOTES.md`, Section 2; read, the last step redone). The first nine stages (`../order16_end/CHECK.md`, Section 3; [16b], 3.2 (a), 3.3). [G9b], Sections 2 to 4, with its small exact computation for opening II. [G12], Lemmas 3 and 4, 4.2 type B, 4.3, and the cases of 4.5 not listed in Section 2. [16b], Lemma 3.

## 7. Not checked

- The exact computation ([N17], Section 6): ranks, kernel vectors, the table. The author's programs were not run.
- The quoted results beyond what Section 2 says.
- `stored17.py` was not run and not replaced by an own program; I read its log.
- I read the proof before checking it, so it was recomputed, not found independently.

## 8. How to reproduce

Laptop, one thread, each run below one minute. From this folder:

    python3 ends17.py FILE:p ...         s22_p13_realization_first.txt:13, s28_p15_realization_first.txt:15, s35_p17_realization_first.txt:17, s35_p17_realization_a.txt:17     logs/ends17.log
    python3 local17.py 19 0 1;  python3 local17.py 19 1 19;  python3 local17.py 23 0 1;  python3 local17.py 23 1 23                      logs/local17.log
    python3 equations17.py                                                                                                              logs/equations17.log
    WORK=scratch_folder sh run_msolve.sh                                                                                                logs/msolve.log

The methods are in `search/solutions/`, `realization/checks/order15_28/` and `realization/one_more/order17c/methods/` (methods moved to `search/solutions/` on 2026-12-12; see realization/cleanup/METHODS.md).
