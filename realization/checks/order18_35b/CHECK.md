# Check of the proof that order 18 needs more than 35 stages

Date: 2026-12-09. One AI agent that wrote none of the notes. Not peer reviewed, not formalized. `../order18_35a/` was not read.
Checked: [N35] = `../../one_more/order18_35/NOTES.md` (reduction to the systems X1, X2, X3) and [N35b] = `../../one_more/order18_35b/NOTES.md` (the systems have no zero in characteristic 0).

## Verdict

**The proof is correct, given the quoted results in Section 7: no explicit Runge-Kutta method of order 18 has 35 stages, already for linear problems y' = M(t)y, over every field of characteristic 0. Order 18 needs at least 36 stages.**

- **X1, X2, X3 are empty in characteristic 0 [X].** I proved all 12 cases again with my own programs, another prime for the rank, other coordinates and another elimination. All 12 ranks agree with the table of [N35b].
- **The reduction by hand [P]:** I derived every statement of [N35], Sections 2.1, 2.3, 2.4 and 3 to 6, again. No error in a conclusion. One case is missing in the text of 6.3; [N35b], Section 4, has a correct proof of it. Other omissions are small (Section 3).
- **The logic of the two ends** (Sections 4 to 6 of [N35]) was also checked by an exhaustive enumeration modulo 5 and 7 that knows none of the types in the notes [M] (Section 4). It finds the same types and no further case.
- **The statements about one end** hold at the right ends of 17 different stored methods of orders 20 to 31 [N] (Section 5).

Labels: [P] by hand here; [X] exact over Q or Z; [M] modulo a prime; [N] numerical; [Q] quoted, not proved again.
Notation of [N35]: E_k, F_k, d_k = dim F_k, V_k (polynomials of degree <= k that vanish at 0), J (integral from 0), T_k(s) (columns of E_k that vanish on the stages 1..s), R_k(m), K_k(m), U_k(m), Q_j, Z = A^2-CA+AC; a prime marks the other end; stage i is the stage (36-i)'. "Coupled": a_ij != 0. "Drop": the next stage reduces dim T_8 by one.

## 1. Statement by statement

| statement | verdict | how |
|---|---|---|
| 2.1: d_5..d_9 = 5, 7, 9, 11, 14 at both ends, e in E_9, polynomial of e = const K, K of order 1 | correct [P], given d_9 >= 14 and the bound dim hat-F_8 >= 12 for bA != b(1-C) [Q] | count 10+14+11 = 35; analog at order 12 with 19 stages [N] |
| 2.2: orders 8, 8, 9, 8 of the stages 13 to 16, K_6(14) = 0, Piv F_9, (2.1) | correct; the stages up to 12, 4.2 and 4.3 of growth12 are [Q]; 4.4, the normal form (5.1) and the use of Proposition 4 of growth9 derived again [P] | none of these steps uses d_10 or p >= 20; all conclusions [N] |
| 2.3, table (T) | correct [P] | pivots of F'_9 that are > 35-s; T_8(20) != 0 because 35-20 = 15 < 16; analog [N] |
| 2.4, h and (REC) | correct [P], one step added (3.2) | degrees 8+9 = 17; k = 3..9; analog [N]; (REC) for M_k = f1(t^k) [N] |
| Lemma 1 | correct [P], [N] | all ten values computed; the largest degree is 9 |
| Lemma 2 | correct [P], [N] | uses x != y, dim Q_2(v0) = 6 |
| Lemma 3 | correct [P], [N] | uses K_7(16) = 0 and (M9) of growth12 |
| Corollary 4 | correct [P] | uses K, so 35 stages; its conclusion is also seen at all stored ends [N] |
| (R3), (R4), ZB = Zu = 0, (4.1) | correct [P], [N] | |
| (e) | correct [P] | uses K (35 stages) |
| (SC) | correct [P], [N] | the moments 0, 1, 2 of the weights w_i at the nodes z_i and c |
| Proposition 5 | complete [P], [M] | Section 4 |
| Stage 19 after (Ch), (A) | correct [P] | also for c_19 = 0 |
| Section 5, all pairs, exchanges for (O'') | complete [P], [M] | Section 4 |
| (X1) | correct [P] | 2mu-rh = ka-mu = b/c |
| 6, om != 0; 6.2 | correct [P] | |
| **6.3, list of types** | **list complete [P], [M]; one case missing in the text** (3.1) | |
| 6.4, 6.5 | correct [P], [M] | |
| Section 7, the systems | correct [P], [X] | `validate.py` |
| [N35b], 2.3 (why a rank modulo a prime suffices) | correct [P] | Section 2 |
| [N35b], table in 2.2 | confirmed [X] | Section 2 |

## 2. The exact computation

**The argument is valid [P].** M is the integer matrix of all products (monomial)(equation) of one multidegree, with n columns.
1. rank_Q M >= R = rank of M modulo p. 2. n-R independent rational vectors K with MK = 0, checked over Z, give rank_Q M <= R. 3. So the row space over Q is the orthogonal complement of K, and a monomial is in it exactly if its row in K is 0.
- *Zeros at which a group of unknowns vanishes* play no role: nothing is concluded about multiprojective zeros. The result is the membership of one monomial in the ideal. Setting n2 = w1 = w2 = w3 = 1 and b = fc gives "f (X2, X3) or fc (X1) is in the ideal of the original equations over Q". So f = 0 or fc = 0 at every zero in every extension field. But f = om != 0 (X2, X3), and fc = b != 0 (X1).
- *The inequalities used are available:* r_D != 0 (definition of D, needed for the formula for m), n2 = 1 (nu0 has order 1, Corollary 4), D in 5..8 (v0 in V_5; D = 4 gives v0 = const t and dim Q_2(v0) = 3).

**My programs** (`exact35.py`, `gauss.c`). The equations are written from the text of [N35], Section 7. (REC) is used in its definition, with Beta integrals, not with the orthogonal polynomials of [N35b]. The unknowns are e1, e2, eta' themselves for 10 cases, and S, G^, H of [N35b] for D = 8. The elimination has its own pivot rule and column order. The rank is computed modulo 2147483587. MK = 0 is checked over Z for **all** rows.

| case | multidegree | rows | n | R | n-R | bits in K | result |
|---|---|---|---|---|---|---|---|
| X1, D = 5, 6 | (2,2,2,2), (2,2,2,4) | 4110, 12720 | 2700, 7500 | 2516, 7255 | 184, 245 | 66, 170 | proved [X] |
| **X1, D = 7** | (2,2,2,6) | 25850 | 15750 | 15431 | 319 | 630 | proved [X] |
| **X1, D = 8** | (2,2,3,8) | 99600 | 56700 | 56218 | 482 | 690 | proved [X] |
| X2, D = 5, 6, 7, 8 | (2,2,1,0) three times, (2,2,2,0) | 324, 536, 750, 3120 | 240, 400, 600, 2100 | 222, 374, 567, 2059 | 18, 26, 33, 41 | 26 to 76 | proved [X] |
| X3, D = 5, 6 | (2,2,2,2), (2,2,2,6) | 2760, 11200 | 1800, 7000 | 1717, 6875 | 83, 125 | 47, 142 | proved [X] |
| **X3, D = 7** | (2,2,2,10) | 25000 | 16500 | 16331 | 169 | 555 | proved [X] |
| **X3, D = 8** | (2,2,3,10) | 73680 | 46200 | 45983 | 217 | 694 | proved [X] |

Multidegrees and target monomials are those of [N35b], so this is a second computation of the same certificate, not a different one. For X1, D = 8, the elimination stops when 56218 pivots are found; MK = 0 for all rows gives the other inequality.

*Controls.*
- `validate.py` [X]: in all 12 cases, and in both coordinates, the dehomogenized equations span the same space over Q as the two differential equations and (REC) written with sympy.
- Four explicit rational zeros with f != 0 of X2 and X3 (D = 5) with only three equations of (REC): all my equations vanish there. For these systems the program says "not in the row space" (`logs/control.log`).
- Without the last equation of (REC), X1 and X3 with D = 7, and without the last two, X2 with D = 8: "not in the row space" [M]. X1, D = 8, without the last equation: the rank falls to 54960; the membership was not decided (the null space is too dense for the limit of my program).
- One changed entry of K is noticed by the check MK = 0 in every case.

## 3. Gaps and repairs

**3.1 [N35], 6.3 (already found in [N35b], Section 4).** b = 0, c_16 = c_17 = c_18 = 0, the stages 17 and 18 both coupled to 16 and not to each other. The text of [N35] does not treat stage 18 here. The repair in [N35b] is correct; I checked it line by line [P]: e_17 = e_18 = 0 gives x_18 = sg p_18, so the three columns of T_8(17) are 0 at stage 18, and there is no drop.
 In the enumeration of Section 4 this case is absent, and it appears when condition (E) (= the use of e) is removed, as it should.

**3.2 Small omissions in [N35], closed here [P].** None affects a result.
- *2.4, "So it is f1' up to a factor":* one needs h != 0 on the stages 21..34. Otherwise h is a multiple of e, whose polynomial has degree 9, but h is in E_8 and polynomials are unique in E_9.
- *Section 6, "one number ta":* if c_16 = z != 0, e also contains the column (C-z)u, which is -z u at a node 0. So ta is the quotient of two coefficients of e. The claim is right, because the same e is used for all stages.
- *Section 6.1:* (X2), (X3) are properties of the column h and of B, u. They do not change if stages among 16..20 are exchanged. This is needed in 6.4.
- *Section 4, stage 19 after (A), c_19 = 0, uncoupled:* excluded by (4.1) and (e); the text does not say this.

## 4. The two ends on the stages 16 to 20

**Compatibility [P].** The numbers x, y, ka, b, rh and the columns v, B, u of one end are determined by its stages 1..15. The exchanges concern uncoupled neighbors among the stages 16..20 only, which are the stages 20'..16'. So an exchange leaves b, b' and the columns (up to the permutation) unchanged and can change only the types. Each exchanged tableau is again a method with 35 stages, so the table (T) and all conclusions hold for it at both ends. [N35] never uses a normalization of one end in an order of the stages in which the type of the other end was not determined again: after each exchange it lists the possible types of the other end.

**Pairs for b, b' != 0 [P].** Types O, A, O'', Ch at each end: 16 pairs. (O''' denotes the type O'' at the other end.)

| | O' | A' | O''' | Ch' |
|---|---|---|---|---|
| **O** | excluded | reflection of (A,O') | to (any type, A') | **X1** |
| **A** | excluded | excluded | to (any type, A') | excluded |
| **O''** | to (A, O' or O''') | to (A, A' or Ch') | to (any type, A') | to (A, A' or Ch') |
| **Ch** | **X1 at the other end** | reflection of (A,Ch') | to (any type, A') | excluded |

 "To (any type, A')" ends because (O,A'), (A,A'), (Ch,A') are excluded and (O'',A') goes to (A, A' or Ch'). There is no circular reduction. If b = 0 at one end, Section 6 of [N35] treats that end, with any type at the other one.

**Enumeration [M]** (`window.cpp`, exhaustive modulo 5 and 7, up to scaling of the stages). For one end it lists *all* data (nodes, a_ij, u, B, ka, b, rh) on the stages 16..20 that satisfy only: (R3), Zu = ZB = 0, u_16 != 0, om != 0 if b = 0, the dimensions (T), and (E): some combination as in Lemma 3, with a coefficient != 0 at the element of order 1, vanishes at 17..20. No type, no (SC), no Proposition 5 is built in. Then it looks for pairs (nodes, set of couplings) that occur at both ends without h or h' having one of the forms X1, X2, X3, and such that the same holds after all exchanges.

| | P = 5 | P = 7 |
|---|---|---|
| solutions at one end | 5692600 | 96268956 |
| of these X1 / X2 / X3 / none | 48240 / 542160 / 1636380 / 3465820 | 801360 / 10126620 / 27357918 / 57983058 |
| patterns at both ends without an X-form, before exchanges | 840 | 3840 |
| **after the exchanges** | **0** | **0** |
| control: X-forms allowed, after the exchanges | 192 | 2880 |

- The patterns of the stages 16, 17, 18 for b != 0 are exactly O, O'' (two orders), A, Ch (c_18 = 0 or not; 16, 18 coupled or not). For b = 0 all 24 patterns belong to type I (possibly after exchanges), V1, V2 or V3.
- *Controls (P = 5):* without the exchanges 840 patterns remain, so the exchanges are needed. Without T_8(20) != 0, 3255 remain, so the tightness is needed. Without (E) still 0 remain: modulo 5, e is not needed in Sections 4 to 6 (it is needed for Corollary 4).
- *Limits:* only two small primes. A case that exists only over larger fields would not be seen. The proof is the one by hand.

## 5. Tests on stored methods [N]

`ends35.py` (110 digits, own code: E_k from pairs (column, polynomial), T_k(s) by elimination in the order of the stages). 79 files, both ends of each. At one end (the left end of `s49-p20.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), largest node 5e5) the ranks could not be decided; the program says so.
**25 right ends have d_5..d_9 = 5, 7, 9, 11, 14; they belong to 17 different methods** (8 files are refined copies; orders 20 to 31). No left end has these dimensions. In all 25:
- Piv F_8 = {2..12}, Piv F_9 = {2..14,16}, F_7 exhausted at 11 or before; dim T_5(11) = 1; Zv = ZAv = ZCv = 0; dim Q_2(v0) = 6; psi kills Q_2(v0); dim R_9(15) = 1; (2.1) as the *only* relation between f1C^2, f1C, f1, f1A^2; x != y, both nodes of 12..15; (REC) for f1(t^k), k = 3..9.
- Lemmas 1, 2, 3; dim T_7(16) = 1; (R3) with the coefficients 0 of B and 2 of AB; (R4); ZB = Zu = 0; (4.1); (SC) wherever its hypotheses hold.
- Order 1 of v0, xy != 0, u_16 != 0, b != 0 (observed; not implied by the proof for these methods).
- dim T_8(15..21) = 5, 4, 3, 2, 1, **0**, 0. Types of the 17 methods: 13 times O, always with stage 19 coupled to 16, 17 and 18 and a new node, as (SC) says; 4 times O''.

Worst relative residual 1e-44. Pivots: in each case the smallest accepted one is at least 1e-25 and the largest rejected one at most 1e-45; the smallest gap within one method is 24 orders of magnitude.
*Control:* with a wrong value of x+y, B does not vanish on 1..15 (1e-2), and the six columns of Lemma 2 have rank 6.
*Exchanges* (`-x`, 5 methods): every admissible order of the stages 16, 17, 18 gives again the same dimensions, pivots and relations; O'' becomes A as described.

**What uses 35 stages and cannot be tested at one end:** 2.1 (e in E_9, K), the last columns of (T) (dim T_8(20) = 1), the identity of h with f1', Corollary 4, (e), everything about stage 20, Sections 5 and 6.
**Substitute** (`tight12.py`): at order 12 with 19 stages the count dim E_6+dim hat-F_5 = 19 is also an equality. For 8 files (6 different), both ends: e_19 is in E_6 with the polynomial K; dim T_5(s) is given by the formula of 2.3 for all s <= 18; the last T_5(s) consists of rows of the other end orthogonal to F'_6; and row(t^k) = int h0 (1-t)^k dt for k = 1..6 (errors below 1e-55). So the mechanism of 2.1, 2.3 and 2.4 is right on methods that exist.
**Not seen in data:** b = 0, Ch, V1, V2, V3, type A other than by an exchange. For these only Section 4 and the proof by hand.

## 6. Would the argument exclude methods that exist?

No. Sections 2.2 to 4 of [N35] describe ends that exist, and they hold there (Section 5). The contradiction needs the equality 35 = 10+14+11 in three places:
1. It forces the dimensions 5, 7, 9, 11, 14 at *both* ends. In the 79 files no method has them at both ends.
2. It gives Ann(F_8) = hat-E_9, so e is in E_9 (Corollary 4).
3. dim T_8(20) = 1. In general dim T_8(20) is the dimension of the space of rows orthogonal to E_8 that vanish after stage 20. With n stages these are the reflected stages >= n-19. F'_9 has its last pivot at 16, so hat-F_9 contributes one row for n = 35 and none for n >= 36.

*Order 20 with 47 stages:* the count there is 42 at least, so nothing is tight; the right end satisfies all local statements, and T_8(20) = 0, so there is no column h, no second condition at stage 20 and no (REC). *Order 16 with 31 stages:* the count is 29, the dimensions are not forced, and at p = 16 polynomials are unique only up to E_8, so the statements on F_9 are not available.
Without point 3 the enumeration of Section 4 leaves 3255 patterns (P = 5), so the argument stops at once.

## 7. Not checked, quoted

- **Quoted [Q]:** the results of `writeup/proof/short_proofs.tex`; d_9 >= 14 (growth9, growth9b); dim hat-F_5 >= 6 and dim hat-F_8 >= 12 if bA != b(1-C); growth12, 4.1 to 4.3 (stages up to 13), which rest on growth9b, order16_29b (Lemmas 3, 4) and `../order16_end/CHECK.md`; (M9). I read growth12, 4.1 to 4.6, for the question whether d_10 or p >= 20 is used: it is not before the part of 4.6 that begins with stage 17.
- `prove.py`, `elim.c`, `rank2.py`, `normal.py`, `systems.py`, `stored35.py` were neither read nor run. My programs replace them.
- The runs with msolve and Singular in both notes were not repeated.
- I had read the proofs of [N35] before I derived the statements again, so the derivations are recomputations, not independent discoveries. Section 4 is the part that does not depend on the text.

## 8. How to reproduce

Laptop, one thread, each run under 2 minutes and 1 GB. Build outside the repository; SO = path of gauss.so, CA = an empty scratch folder.

    clang -O3 -march=native -shared -o SO gauss.c;   export GAUSS=SO
    python3 -B validate.py                                                                                  logs/validate.log
    python3 -B exact35.py X1 7 2,2,2,6 coord=e          (other cases: table in Section 2)                   logs/exact.log
    python3 -B exact35.py X1 8 2,2,3,8 cache=CA sec=80 want=56218     repeat until it prints RESULT         logs/exact_D8.log     (X3 8 2,2,3,10: the same, without want)
    python3 -B exact35.py X1 7 2,2,2,6 drop=1 modonly                                                       logs/control.log
    clang++ -O3 -march=native -std=c++17 window.cpp -o window;  ./window 5;  ./window 7;  ./window 5 noexch | noE | no20       logs/window*.log
    python3 -B ends35.py FILES   (-r right ends only, -x exchanges, -c control)                             logs/ends35.log (all files, without the line for (REC)), ends35_right.log, exchange.log, ends_control.log
    python3 -B tight12.py FILES                                                                             logs/tight12.log

The D = 8 proofs took two (X1) and four (X3) runs of at most 2 minutes (47 primes). Errors of my own on the way: a wrong assertion that (REC) always gives seven independent equations (for deg h0 <= 5 there are six); a first elimination order that was too slow for D = 8 (that run was stopped after about 2 minutes).
