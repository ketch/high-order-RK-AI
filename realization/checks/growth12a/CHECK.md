# Check of `../../growth12/NOTES.md`: d_10 >= d_8+5 and d_10 >= 17

Date: 2026-12-08. Line-by-line check by one AI agent that did not write the notes. Not peer reviewed, not formalized. `../growth12b/` was not read.

## Verdicts

- **Theorem 2 (d_10 >= d_8+5 at every end, p >= 18): correct**, given the quoted results in Section 5.
- **Case A (d_5, ..., d_10 = 5, 7, 9, 11, 14, 16 is impossible, p >= 20): correct**, given the same results. One formula in (5.1) has a wrong reference and no proof; it is true and is proved in 2.1.
- **Theorem 1 (d_10 >= 17 at every end, p >= 20): correct.** It needs both parts: case A excludes sequence A, Theorem 2 excludes B to E and treats the right end if bA != b(1-C).
- **Bounds: correct**: 42, 46, 48, 54, 58, 60, 66, 70, 72 at orders 20, 21, 22, 24, 25, 26, 28, 29, 30, no change at the other orders from 18 to 100.
- **From Theorem 2 alone no bound changes** (the sequence A stays possible and has the same dimensions as before). Case A alone changes nothing either, since B to E also have d_10 = 16.

**I found no error that affects a result.** There are one wrong reference with a missing step, and four short omissions or imprecise sentences (Section 2); all are closed. The repairs are mine and were checked by nobody else.

Labels: [P] by hand here; [X] exact over Q or integers; [M] modulo a prime; [N] numerical; [Q] quoted, not proved again.
Notation of the notes. d_k = dim F_k; R_k(m): rows on the stages <= m (without stage 1 for the method) orthogonal to F_k; V_k: polynomials of degree <= k that vanish at 0; K_k(m): rows of R_k(m) that act as 0 on V_k; U_k(m): elements of V_k killed by R_k(m); la(r): last stage of r; S, T: action of A, C on functionals; J: integral from 0; e_j: coefficient of t^j; I_m(X): m-fold integral up to X; Q_j(W): words of length <= j in J, t applied to W; Z = A^2-CA+AC.
(D): r(C-c) is 0 at all stages with the node c. (K0): rA = 0, rC = la r imply r = 0. (F), (Inj), (L1), (L2), (M9), (NG): as in the notes.
[G9], [G9b], [G10], [C10], [C11], [16b], [S2] as in the notes. CE = `../order16_end/CHECK.md`.

## 1. Statement by statement

| statement | verdict | what was checked |
|---|---|---|
| **Section 1, five sequences** | complete [P] | d_9 >= 14 and steps >= 2 give d_9 = 14, d_8 = 11 or 12. d_8 = 11 forces A (d_5 >= 5). Every sequence with d_8 = 12 is excluded by Theorem 2, so the list B to E is not even needed. d_4 = 3 and 4 are both covered in 4.1 |
| (M9) | correct for all types [P] | F_(j+1) = F_j+AF_j+CF_j+<((j+1)AC^j-C^(j+1))eta>; the proof uses only E_(j+1) = E_j+AE_j+CE_j (2.3) |
| **Lemma 3** | correct [P], [X] | Annihilators I_2..I_(N+1) derived again. The N+1 points d+1..D and the N+2 points d..D suffice. No index or degree is missed: F is used up to t^(D+2) only |
| **Lemma 4** | correct [P], [M] | Every division (by P_n, h, n+1-mu') is by a nonzero number. Three equations for j0 <= k-3, k >= 5. For j0 = k-2: n = k-3 gives a2 = 0, and n = k-2, k-1 give a1 = (j0+1)rho, w = h. (M9) at t^k is the equation for psi C at t^(k-1) |
| **Section 3, facts (a), (b), (c)** | correct [P] | (Q6) and the injectivity of A on R_10(s8) when s8 is a rho. (c) is Lemma 6' of [C10], valid for k >= 5 |
| **Section 3, list of cases** | complete [P], [X] | `cases12.py`. Only r = 6, s8 = rho, x = 2 survives, in five sequences of events. In case 3, r = 1 (s8 the first beta) is excluded by x = 7 > 6 |
| Section 3, U special, e0 = 1 | correct [P] | Lemma 3 (a) of [G9] proved again with columns: uniqueness in E_9 only, so p >= 18 |
| **Section 3, (4.3) when the last row is the down stage** | correct [P] | 1.1 |
| Section 3, last step | correct [P], [M] | FS^3 and FTS^2 at t^D are not determined by F on V_10, but they kill U, which has an element of degree D |
| **4.1, stage 12 [Q]** | correct [P] | Reread in [G9b], [16b], CE: no step before (P5) uses d_9. Proposition 2 uses Piv F_7, (L1), (L2) with F_8 exhausted at 12 |
| **4.1, opening II, gamma, q_9 = 0 is empty** | correct [P] | 1.2 |
| 4.2 | correct [P], [M] | Type A: five independent elements of Q_1(U). Type B: level 1 of [G9], Proposition 4, with k = 6 needs K_5(11) = 0, the row gZ is in R_6(12), K_6(12) = 0. K_6(13) = 0 is not used |
| **4.3, special gamma** | correct [P] | (1), (2) in (S1) and (S2); f'(x), f(x), (Jf)(x), f'(0) are independent on V_6; w = x, ka = 0 (as x != 0), then psi is not 0 at stage 10 |
| 4.4 | correct [P], [N] | Both cases recomputed. Zv = 0 and ZAv = 0 need F_8 exhausted at 12 only |
| **4.5, stage 15** | correct [P], [M], [N] | (S1), (S2), both uses of (M9), and the list h != 0: j0 <= 5, 6, 7; h = 0: n0 <= 5, 6, 7. No scaling of rho is used |
| **(5.1)** | correct; **one formula not proved in the text** (2.1) [P], [N] | |
| 4.6, (NG) | correct [P], [N] for stage 16 | Lemma 3 (b) of [G9] with j = 7, m = 17, F_10. Level 2 of Proposition 4 with f2 at 17 instead of 16 needs K_7(15) = 0, K_9(17) = 0 |
| 5.1, (5.2), (5.3) | correct [P] | |
| **5.2, h1 = ep on V_8, ep A = f1 as rows** | correct [P] | (h1-ep)A = f1-ep A is in R_7(16), because f1 ends at 15 and ep A at 16 or before; it acts as 0, and K_7(16) = 0 |
| **5.3** | correct [P], [M]; one imprecise word (2.2) | All coefficients recomputed: (c-x)(c-y) = 0, al = 2/(c-z), m2 = al+2be |
| 5.4 | correct [P] | |
| **5.5, stages 19, 20** | correct [P], [M] | (z1-z)^2 = (x-z)(y-z). A division by 3 occurs |
| **5.5, e_1 at stages 20, 21** | correct [P] | K_8(18) = <h1-ep>. The row h3 of an uncoupled stage 20 has no h2-part in h3A, because h3(J nu) = 0 and h2(nu) != 0; subtract a multiple of h2 first |
| **5.5, exchange at stage 21** | correct [P] | 1.3 |
| Right end | correct [P] | 2.3 |
| Table | confirmed [X] | Section 3 |

**1.1 (4.3) with the down stage last [P].** R_10(s8) has dimension 3 (e0 = 0). Modulo G = R_9(M) the actions satisfy A^2 = 0, AC = CA, and C is diagonalizable. So K1' = {f in R_10(s8): fA in G} has dimension >= 2; it is exactly 2, and K1'A = G, by the injectivity on R_10(s8).
A is *not* known to be injective on R_9(s8). So "gA = fA implies g = f" is available only if f ends before s8. The notes see this and treat the other case (f1, f3 before s8, f3A = f1+...) by Lemma 4.
I checked that level 1 of [G9], Proposition 4, applies with k = 9 (psi, chi the two beta): its identities are in R_8(s8-1), which is faithful. (1), (2) have the form that Lemma 4 needs, with h the node at la(psi).
The remaining psi (j0 = 8, 9; h = 0 with n0 <= 7, 8, 9) are excluded as stated. With this, (4.1), (4.2), the entries at e, e' and (4.3) of [G10] use only (Q6) and (D), also for the row that ends at s8.

**1.2 The empty case [P].** At the stages 10, 11 all words with A are 0 on q, {c_10,c_11} = {0,z}, q_10, q_11 != 0. So some row r != 0 of R_7(11) gives 1 on q and 0 on tq, t^2q, t^3q and all words with J. These elements have order >= 2 and q has order 1, so r acts on Q_3(q) = V_7 as a multiple of e_1.
rA is in R_6(10) and acts as 0; rC is in R_6(11) and acts as 0. K_6(10) = K_6(11) = 0 ([G9b], 4.1, before (P5)), so r = 0. Contradiction.

**1.3 Exchange of stages [P].** nu_19, nu_20 != 0, so s_j = 0 means a_(21,j) = 0. If 21 is coupled to 19 only, exchange 20 and 21. If it is coupled to 20 only, exchange 19 and 20 (a_(20,19) = 0), then 21 and the old 19.
Each time the exchanged stages are neighbors and not coupled. The new tableau has the same order, the same number of stages, the same dimensions d_k and the same stages 1 to 18, so all earlier statements hold for it. The node of its stage 19 is z1 or z2, and the case (A nu)_20 != 0 was excluded for both.

## 2. Omissions, closed here (mine) [P]

**2.1 (5.1), case (S2): the formula for m2.** The notes take m2 = ta1 psi-si1 chi from [G9]. [G9] has a different formula, m2 = -(1+si)chi-si' psi. It is derived there from a second row f2 and belongs to the contradiction, so it cannot be quoted. The formula needed here is true:
 in (S2) x = w, so s = f1(C-w) = si1 g1+(y-w)g2' is 0 at stage 12 by (D). g1(C-y) = mu psi+(y-w)chi gives g1 = -chi at stage 12. So g2' = si1 chi/(y-w) there, and m2 = g2'(C-y) = -si1 chi there. Hence m2+si1 chi ends before 12, so it is a multiple of psi.
 With mu = si1-1 this gives g2C = y g2+[si1(si1-1)+(y-w)ta1] psi, as claimed. (l2 = g2A has a g1-part in (S2); the five rows are still a basis.)
 The same argument is needed one level lower in 4.2.

**2.2 5.3, "ph is unique modulo h1".** For c = 0 also e_1 satisfies the conditions, so this holds only modulo <h1,e_1> in that case. Uniqueness is not used: 5.5 applies the equations to the rows themselves. (If x or y is 0, no ph with a = 1 and c = 0 was found [M].)

**2.3 Right end with bA != b(1-C) (types II, III).** The notes say only that Theorem 2 holds "for all types of [G10]". The new ingredients have to be checked for these types. Level 1 of Proposition 4 and Lemma 4 use (K0), (D), faithful spaces and (M9). (K0) is (F2) of `growth/PROOF.md`. (M9): the additional column Az-Cz (z the starting column) is in F_1, so the argument is unchanged.
 Lemma 3 (a) of [G9] needs uniqueness of polynomials that vanish at 0 in E_9. At p = 18 this holds: f = tg, g of degree <= 8, orthogonal to 1, ..., t^8, is 0. lem:two gives dim hat-F_8 >= 12 from 6 in degree 5, and 13 from 7 (no end column), so dim hat-F_10 >= 17 and 18.

**2.4 Section 3, case 3.** "With two beta before s8, F_10 is exhausted" is a correct way out, but the situation cannot occur: the last beta comes after the last alpha ([C11], 2.2). This fact is also needed in case 2 (F_10 is exhausted as soon as both beta have come).

**2.5 4.2, type B.** The injectivity of A on R_8(13) and (E) on R_7(12) are used and not mentioned. They follow from K_6(12) = 0.

## 3. Programs (all own; no import from the repository)

- **`bounds12.py` [X].** Propagates all reachable pairs (dimension, last growth). Equal to the published table without the new facts, and to `count12.log` with them, at all 83 orders. Theorem 2 alone: no change. With d_10 >= 17 but without the exclusion of growth 2, 2 at k = 8, orders 21, 25, 29 would be 45, 57, 69: the rows without an end column need Theorem 2.
- **`cases12.py` [X].** Sequences of events for k = 8, from the statements only. *Controls:* without (a), (b) or (c) more cases survive; k = 9 gives none, as in [C10].
- **`lemma3_exact.py` [X].** All 28 special planes with n <= 10: annihilators, no monomials, dim Q_1 = 4, and no F with x != x' (Groebner bases over Q). *Control:* with x = x' allowed, all 35 systems have solutions.
- **`planes_back.py` [M]** (P = 29, 37 for j = 6; P = 29 for j = 8). All F modulo P, then the common kernel U of the rows. No U is a special plane. *Planes without monomials that are not special do occur (112, 144, 3248 functionals F).* **So Lemma 3 (a) of [G9] is essential** in Section 3 and in 4.2; this is why I proved it again.
- **`lemma4_mod.py` [M]** (P = 17, 23; exhaustive). k = 7: every solution has chi' of order >= 8 or is excluded by v0. k = 9: the only solutions left have h != 0, j0 = 8, which the notes exclude with the row f1.
- **`tail5.cpp` [M]** (P = 13, 17, 19, 23; exhaustive up to scaling). Sections 5.2 to 5.5 with functionals, without the formulas of the notes. In all 20289 cases with dim Q_2(nu) = 6: dim Q_3(nu) = 9, nu has order 1, the node of a further row is x or y (or the row is e_1), and no row h3 is coupled to h2. *Control:* if h3(C-z1) may contain h2, h3 exists in every case, so (D) is what excludes it.
- **`stored12.py` [N]** (110 digits, right ends of 25 stored files of orders 20 to 31). 4.2 to 4.5, the order of stage 16 and (5.1) need only d_9 = 14, so they can be tested on existing methods. Ten ends have d_5, ..., d_9 = 5, 7, 9, 11, 14.
 In all of them the stages 11 to 16 have the orders 7, 7, 8, 8, 9, 8, the nodes have the pattern of (S1) (3 ends) or (S2) (7 ends), and f1(C-x)(C-y) = eta f1A^2 holds with relative residuals below 1e-60. *Control:* with another y the residual is 1e-7 to 1. The smallest d_10 at the 25 ends is 18.

The programs `count12.py`, `algebra.py`, `planes12.py` of the notes were run again: same output as the logs.

## 4. Not checked

- The enumeration with `grow.cpp` (Section 6 of the notes) was not repeated; one log was read. It is not part of the proof.
- No complete opening with d_10 = 16 was searched with my own programs. 4.2 to 4.4 and the arguments at stage 21 rest on the proof by hand (and 4.4 on the dimensions in the logs of `../growth9b/`).
- I read the notes before I checked the proofs, so the proofs were recomputed, not found independently.

## 5. Quoted results used [Q]

lem:min, lem:sep, lem:growth, lem:two, lem:opening, lem:six, lem:onestep, lem:typezero; d_9 >= 14; dim hat-F_5 >= 6 (7 without an end column) if bA != b(1-C); [G9b], Sections 2 to 4, with its exact computation for opening II; CE, Section 3; [16b], Lemma 3 (= (L2)) and 3.2 (a), 3.3; [G9], Proposition 4 and Lemma 3 (b); [S2], Lemmas 2 to 4; [G10], Lemmas 4, 5, 6 with the repair 2.1 and Lemma 6' of [C10]. For the table also growth10, growth11 and `superlinear/PROOF.md`.
Level 1 of Proposition 4, Lemma 3 (a) of [G9], (4.1) to (4.3) of [G10] and Lemma 3 of [S2] were derived again for the hypotheses that hold here. No statement that was proved under d_9 = 13 is used: (P5) and the part of Proposition 5 after its first step do not occur.

## 6. How to reproduce

Laptop, one thread, each run under one minute. Build `tail5.cpp` outside the repository (`clang++ -O2 -std=c++17 tail5.cpp -o tail5`).

    python3 -B bounds12.py ../../growth11/lower_bounds_161.txt ../../growth12/logs/count12.log      logs/bounds12.log   (control line needs the table of growth11)
    python3 -B cases12.py;  python3 -B lemma3_exact.py 10                                          logs of the same names
    python3 -B lemma4_mod.py P k        (17 7), (23 7), (17 9), (23 9)                              logs/lemma4_mod.log
    python3 -B planes_back.py P j       (29 6), (37 6), (29 8)                                      logs/planes_back.log
    ./tail5 P                           13, 17, 19, 23                                             logs/tail5.log
    python3 -B stored12.py FILES                                                                   logs/stored12.log

Errors of my own on the way: the first version of `planes_back.py` did not test whether U is special, and then compared it with planes whose index was shifted by one; it also forgot the free value F(t^11) for j = 8. The log is from the corrected program.
