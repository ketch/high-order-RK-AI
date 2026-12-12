# Check of the proof that order 17 needs more than 32 stages

Date: 2026-12-09. One AI agent that did not write the notes. Not peer reviewed, not formalized. `../order17_32a/` was not read.
Checked: [N17] = `../../one_more/order17_32/NOTES.md`.

## Verdict

**The proof is correct, given the quoted results in Section 7: no explicit Runge-Kutta method of order 17 has 32 stages, already for linear problems y' = M(t)y, over every field of characteristic 0. Order 17 needs at least 33 stages.**

- **Y0, Y1, Y2 have no zero with f != 0 in characteristic 0 [X].** All 12 cases proved with my own equations, another prime and other coordinates. The ranks agree with the table in [N17]. Five cases were proved a second time with other multidegrees.
- **Dimensions [P].** Before reading [N17] I derived bA = b(1-C), d_5..d_8 = 5, 7, 9, 11, the upper bound d_9 <= 14, and dim T_7(15..18) = 2, 1, 1, 0 from d_9 = 14 and Piv F_9 = {2..14,16}. The result is the same. d_9 >= 14 and the pivots are quoted [Q].
- **Stages 16 and 17 [P], [M].** An enumeration modulo 5, 7, 11, 13 that does not contain Proposition 5 finds exactly the two patterns of the notes.
- **One end [N].** All statements about one end hold at 25 stored right ends (17 different methods, orders 20 to 31).
- **Both ends [N].** The statements 2.1, 2.2, 2.4, 2.5 have exact analogs at orders 11 and 13, where methods with equality in the same count exist. They hold there.
- **I found no error and no gap that affects the result.** Section 3 has one simplification and two small remarks.

Labels: [P] by hand here; [X] exact over Q or Z; [M] modulo a prime; [N] numerical; [Q] quoted, not proved again.
Notation of [N17], Section 1: E_k, F_k, d_k = dim F_k; T_k(s): columns of E_k that vanish on the stages 1..s; R_k(m), K_k(m), U_k(m), Q_j; J: integral from 0; Z = A^2-CA+AC; hats: spaces of rows; a prime marks the other (reflected) end, stage i = (33-i)'; e: last unit column. Pi: polynomials P of degree <= 9 with P(C)eta in F_9. S: polynomial of degree 8 orthogonal to P_7 for the weight t.
D = deg u0. "Coupled": a_(17,16) != 0. "Drop": the next stage reduces the dimension of a tail T_k.

## 1. Statement by statement

| statement in [N17] | verdict | how |
|---|---|---|
| 2.1: bA = b(1-C); d_5..d_8 = 5, 7, 9, 11 at both ends; Ann(hat-F_8) = E_8+<e> | correct [P], lower bounds [Q] | 20+1+12 and 20+13 are both 33 if bA != b(1-C); otherwise 20+1+11 = 32. Analog [N] |
| 2.2: d_9 <= 14, Pi in <tS> | correct [P], [X] | E_9 is in Ann(hat-F_7), of dimension 23; S exists, is unique, S(0) != 0 (`algebra17.py`). Analog [N]: dim Pi = 1 |
| 2.2: d_9 >= 14 at p = 17 | correct, [Q] for the proof; range of p read [P] | Section 2 |
| 2.3: Piv F_9 = {2..14,16}, (2.1), x != y, dim Q_2(v0) = 6 | [Q]; range of p read [P]; all [N] | Section 2 |
| 2.4, table (T) | correct [P] | hat-F_9 is in Ann(E_7+<e>), and both have dimension 14. Analog [N] for all s |
| 2.5: nu is f1' up to a factor; (REC), k = 3..9 | correct [P] | lengths 9+7 = 16; stage 1' gives 0 for k >= 1; analog of the moments [N]; (REC) for f1(t^k) [N] |
| (3.1), Lemma 1 | correct [P], [X], [N] | all ten values recomputed; no degree above 9 |
| Lemma 2 | correct [P], [N] | uses x != y and dim Q_2(v0) = 6 |
| Lemma 3 | correct [P], [N] | K_7(16) = 0 follows from (T). No uniqueness in E_9 is needed: ph is a functional on polynomials |
| Corollary 4 | correct [P] | tS is killed by f1, so it is in Q_1(U_8(16)). For u_16 != 0 see 3.1 |
| (R3), Zu = Z nu = 0, b = fz, (U) | correct [P], [X], [N] | |
| Proposition 5 | correct, complete [P], [M] | Section 5; also f, om not both 0 (uniqueness in E_8 only) |
| Section 5, systems Y1, Y2, D = 4..7 | correct [P], [X] | `validate17.py` starts from v0 and (U) |
| Section 6, table | confirmed [X] | Section 4 |

## 2. The range p = 17

At p = 17 a column of E_9 does not have a unique polynomial. This really occurs: dim Pi = 1 at both ends of five stored methods of order 17 with 35 and 37 stages [N] (`dims17.py`). So the quoted results, which are stated for p >= 18 or p >= 20, need a separate look.
I read the places where [N17] quotes `growth9`, `growth9b`, `growth12` (4.1 to 4.5, (5.1), the order of stage 16) and `order16_29b` (Lemmas 3, 4, (Mo)) for their use of uniqueness, but did not prove these results again:
- Statements about rows use r f(C)eta only, and no uniqueness. (M9) uses F_9 = F_8+AF_8+CF_8+<(9AC^8-C^9)eta>, which holds for every p.
- Statements about columns start from v in E_5 or from a plane in V_6 and use uniqueness up to E_8. In degree 9 only "a column of F_9 that vanishes up to the last pivot is 0" occurs. This is the definition of a pivot.
- `../growth9b/CHECK.md`, Section 5, says the same for d_9 >= 14 (p >= 16 is enough).
- (Mo) is used for nu in E_7, so it needs E_8.

All conditions on p in lem:two (k <= p-5) and lem:end (2*8 <= 16) hold.

## 3. Remarks (none affects the result) [P]

**3.1 u_16 != 0 also follows without tS.** Let u_16 = 0. Then B_16 != 0 and T_7(16) = T_7(17) = <u>, so u_17 = 0. (R3) at 16 gives c_16 = 0. T_8(16) = <u,Cu,AB,Au> must drop at 17, so (AB)_17 != 0. ZB = 0 at 17 gives c_17 = c_16 = 0, and (R3) at 17 is 0 = 2(AB)_17. Contradiction. So tS is needed only for the order 1 of v0. The enumeration shows the same.

**3.2 A second proof of the case c_17 = c_16, uncoupled.** [N17] uses dim T_8(17) = 3. Instead one can use that all statements hold for every tableau with 32 stages: for equal nodes a basis change of the stages 16, 17 that commutes with C makes u_17 = 0, and nu_17 = 0 stays. After an exchange of the two stages the new stage 16 does not drop T_7. The case "uncoupled, u_17 = 0" is excluded in the same way. So Proposition 5 does not depend on the T_8 row of (T).

**3.3 Number of rows.** For D = 4 my matrices have fewer rows than in [N17] (324, 1080, 4110 instead of 354, 1200, 4470), because one of the seven equations of (REC) depends on the others there. The ranks are equal.

## 4. The exact computation

**Argument [P].** M: the integer matrix of all products (monomial)(equation) of one multidegree, with n columns. (1) rank_Q M >= R = rank modulo a prime. (2) n-R independent rational vectors K with MK = 0, checked over Z, give rank_Q M <= R. (3) So a monomial is in the row space over Q exactly if its row in K is 0.
Setting the homogenizing variables to 1 gives: f (Y0, Y2) or fz (Y1) is in the ideal over Q, so it is 0 at every zero in every extension field. Y1 gives z = 0 or f = 0; z = 0 is Y0. But f != 0 by Proposition 5.
The inequalities used are available: w_D != 0 (definition of D), nu0 = t+... (Corollary 4), f != 0.

**Programs.** `exact17.py`: the equations (function `system`) are new, written from the text, with Beta integrals for (REC). The linear algebra is copied from `../order18_35b/exact35.py`, and `gauss.c` is an unchanged copy. The rank is computed modulo 2147483587, and MK = 0 is checked over Z for all rows. The unknowns of (REC) are e1, e2, eta', except for Y1, D = 7 (S, G^, H as in [N17]).

| case | multidegree | rows | n | R | n-R | bits in K | result |
|---|---|---|---|---|---|---|---|
| Y2, D = 4, 5, 6 | (2,2,1,0) | 324, 536, 750 | 240, 400, 600 | 222, 374, 567 | 18, 26, 33 | 23, 45, 71 | proved [X] |
| Y2, D = 7 | (2,2,2,0) | 3120 | 2100 | 2059 | 41 | 81 | proved [X] |
| Y0, D = 4, 5, 6, 7 | (2,2,2,0) | 1080, 1760, 2400, 3120 | 600, 1000, 1500, 2100 | 582, 974, 1467, 2059 | 18, 26, 33, 41 | 32, 56, 90, 84 | proved [X] |
| Y1, D = 4, 5 | (2,2,2,2) | 4110, 6760 | 2700, 4500 | 2516, 4265 | 184, 235 | 63, 266 | proved [X] |
| Y1, D = 6 | (2,2,2,6) | 25850 | 15750 | 15431 | 319 | 614 | proved [X] |
| Y1, D = 7 | (2,2,3,8) | 99600 | 56700 | 56218 | 482 | 680 | proved [X] |

These are the multidegrees of [N17]. *Other certificates [X]* (`logs/exact17_other.log`, prime 2147483549): Y1, D = 4, 5 with (3,2,2,2) and the target f, so without the split z = 0, z != 0; Y1, D = 6 with (2,2,3,4); Y2 and Y0, D = 7 with (3,2,1,0). Y1, D = 7 has only the certificate in the table.
For Y1, D = 7 the elimination stops after 56218 pivots; MK = 0 for all rows gives the other inequality.

**Tests**
- `validate17.py` [X]: in all 12 cases, in both coordinates, the equations span the same space over Q as those built from v0, G v0-mu u0 and (U).
- The same program [X]: rank over Q with fractions, without primes and without K, for Y2 and Y0 with D = 4, 5, 6. The ranks are those of the table, and the row of the target does not raise them. The row with w1 instead of f does.
- **Controls with zeros.** `control17.py` [N] finds zeros with f != 0, two in each case, when the last equation of (REC) is removed (Y1, D = 5, 6, 7) or the last two (Y2 and Y0, D = 6, 7): residuals below 1e-58 with 60 digits. One of the zeros for Y1 with D = 7 is real (f = 30.03, z = 0.627). For these seven systems the exact program says that the target is not in the row space [M] (`logs/control_exact.log`, `logs/member17.log`).
- A changed entry of K is noticed in each case. This control is weak: one entry was changed, and it occurs in one row only.

## 5. The stages 16 and 17 without the case list [M]

`window17.cpp` lists all data (c_16, c_17, a_(17,16), u, B at 16 and 17, ka, b, rh) modulo P, up to scaling. It uses only (R3), Zu = ZB = 0 at 17, dim T_7(15..17) = 2, 1, 1, dim T_8(15..17) = 5, 4, 3, u_16 != 0, and that f, om are not both 0. Only these two stages belong to both ends in the sense of this argument: T_7(15) is reduced at 16, and nu starts at 18 = 15'.

| hypotheses | P = 5 | 7 | 11 | 13 | patterns |
|---|---|---|---|---|---|
| all | 900 | 3822 | 25410 | 50700 | coupled, c_17 = c_16, om = 0 (Y1); uncoupled, c_17 != c_16, f = 0 (Y2); z = 0 or not |
| exchanges and basis changes instead of dim T_8 (3.2) | 900 | 3822 | 25410 | 50700 | the same |
| without u_16 != 0 | 900 | 3822 | 25410 | 50700 | the same |
| control: without dim T_7(17) = 1 | 6300 | | | | also f, om both != 0 |
| control: without dim T_8 and exchanges | 4500 | | | | also f, om both != 0 |

(Numbers of solutions; the controls for P = 7, 11, 13 are in `logs/window17.log`.)
*Both ends:* the coupling and the nodes are common, so only (Y1,Y1') and (Y2,Y2') fit together, and both occur. So the stages 16, 17 alone give no contradiction, and the exact computation is necessary.
*Limits:* (R3) and the spaces in Section 3 of [N17] are input. Nodes and couplings are in F_P. The proof is the one by hand, which is short.

## 6. Tests on stored methods [N]

**One end** (`ends17.py`, 110 digits; basic routines from `../order18_35b/ends35.py`). 25 right ends with d_5..d_9 = 5, 7, 9, 11, 14; 8 files are copies of the same methods in another file, so there are 17 different methods. nu is computed by elimination as the element of T_7(16), and (U) as the null space of C nu, A nu, Cu, u, Au, nu, without assumed coefficients. In all 25:
- Piv F_8 = {2..12}, Piv F_9 = {2..14,16}, dim T_7(15), T_7(16) = 2, 1, dim T_8(15..17) = 5, 4, 3; dim R_9(15) = 1; (2.1) is the only relation of its kind, x != y.
- Exactly one relation, with the coefficients 2 (A nu), 0 (nu) and -fz (u), so (U); Zu = Z nu = 0; nu, A nu, (C-z)u, Au span T_8(16); Lemma 3.
- nu0 has order 1 and is in <G v0, u0>, u_16 != 0, D = 7; (REC) for f1(t^k), k = 3..9.

All relative residuals are below 1e-44. Accepted pivots are at least 1e-25, rejected ones below 1e-43; the smallest gap within one file is about 22 orders of magnitude (`erk28_89_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md)).
*What does not hold there, as expected:* dim T_7(17) = 0, nu_17 != 0, f and om both != 0, f1(tS) != 0.

**Both ends** (`tight_odd.py`). For p = 2q+1 the count n = dim E_q+1+dim hat-F_q is an equality for the stored methods of order 11 with 17 stages (q = 5; 35 digits) and order 13 with 22 stages (q = 6; one method, the two files in the log are identical). At both ends of each:
- e is not in E_q; dim Pi = 1 and Pi = <tS> (errors below 1e-26 and 1e-98); d_(q+1) = d_q+3.
- hat-F_(q+1) = Ann(E_(q-1)+<e>); both formulas of 2.4 hold for all s <= n-1.
- The last column of T_(q-1) is a row of the other end orthogonal to F'_(q+1), with the moments int h0 (1-t)^k, k = 1..q+1 (errors below 1e-30).

**Cannot be tested at one end, because it uses 32 stages:** 2.1, 2.2 (upper bound, Pi), (T) for s = 17, 2.5, the use of tS in Corollary 4, nu_17 = 0, Proposition 5. The analogs above test 2.1, 2.2, 2.4 and 2.5, not Proposition 5.
**Order 17 itself:** d_9 = 16, 17, 18 at the stored methods with 35 and 37 stages, in agreement with d_9 >= 14.

## 6b. Would the argument exclude something that exists?

I see no sign of it. Section 3 of [N17] and (U) describe ends that exist (Section 6). The contradiction needs 32 stages in these places:
1. The equality 32 = 20+1+11 gives d_8 = 11 at *both* ends, and then d_9 = 14 and tS(C)eta in F_9.
2. **dim T_7(17) = 1.** T_7(s) contains the rows of hat-F_9 that are 0 after stage s; these belong to pivots of F'_9 larger than n-s. The last pivot is 16, and 16 > n-17 holds only for n <= 32. With 33 stages nothing forces a column in T_7(17).
3. The pivots of F'_9 have a gap at 15. At the existing tight methods of orders 11 and 13 the pivots of F'_(q+1) are {2..9} and {2..11}, without a gap. So T_(q-1) drops at every stage until it is 0, there is no stage like 17, and the argument does not start.

Without point 2 the enumeration leaves f, om both != 0, which is what the stored ends show. Without the last one or two equations of (REC) the systems have zeros. So neither part gives a contradiction if one of its hypotheses is weakened in this way.

## 7. Quoted, and not checked

- **Quoted [Q]:** `writeup/proof/short_proofs.tex`; dim hat-F_5 >= 6 if bA != b(1-C), and lem:two for k = 4 without an end column; d_9 >= 14 (growth9, growth9b); growth12, 4.1 to 4.5, (5.1), stage 16, with the corrections in `../growth12a/CHECK.md`; order16_29b, Lemmas 3 and 4. For these I only read where p and uniqueness enter (Section 2).
- The programs of [N17] were not run and not imported. I read `prove17.py`, the first part of `direct17.py`, and the ranks in `logs/prove17.log` after my own computation was finished: same equations, same 12 ranks. The runs with msolve and `stored17.py` were not repeated or read.
- The remarks on order 15 and on higher odd orders in [N17], Section 9.
- The dimension count and the two patterns were derived before [N17] was read, but after the notes on order 18, which have the same structure. The other derivations are recomputations.

## 8. How to reproduce

Laptop, one thread, each run under 2 minutes; the largest resident memory that I measured was 0.37 GB (Y1, D = 7). Build outside the repository; SO = path of gauss.so, CA = an empty scratch folder.

    clang -O3 -march=native -shared -o SO gauss.c;   export GAUSS=SO
    python3 -B exact17.py Y1 6 2,2,2,6 coord=e          (other cases: table in Section 4)                   logs/exact17.log
    python3 -B exact17.py Y1 7 2,2,3,8 coord=S cache=CA sec=80 want=56218     repeat until it prints RESULT (two runs)     logs/exact17_D7.log
    python3 -B exact17.py Y1 5 3,2,2,2 target=f coord=S p=2147483549                                        logs/exact17_other.log
    python3 -B validate17.py;   python3 -B control17.py;   python3 -B algebra17.py                          logs/validate17.log, control_zeros.log, algebra17.log
    python3 -B exact17.py Y2 7 2,2,2,0 drop=2 coord=e modonly;   python3 -B member17.py Y1 7 2,2,3,8 1      logs/control_exact.log, member17.log
    clang++ -O3 -std=c++17 window17.cpp -o window17;   ./window17 5   (7, 11, 13)                           logs/window17.log
    sh realization/checks/order17_32b/run_ends.sh       (from the root of the repository)                   logs/ends17.log
    python3 -B tight_odd.py 11 15 FILE;   python3 -B tight_odd.py 13 35 FILES;   python3 -B dims17.py FILES      logs/tight_odd.log, dims17.log

An error of my own on the way: a first version of `member17.py` read membership from the pivot list, which is wrong because the elimination takes the one-entry target row first. It now compares ranks.
