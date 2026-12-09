# Check of the proof that order 18 is impossible with 35 stages (hand part, line by line)

Date: 2026-12-09. One AI agent that wrote neither `../../one_more/order18_35/NOTES.md` ([N35]) nor `../../one_more/order18_35b/NOTES.md` ([N35b]). Not peer reviewed, not formalized. `../order18_35b/` was not read.

## Verdict

**The reduction by hand ([N35], Sections 2 to 6) is correct, given the quoted results in Section 5 below.** A generalized tableau of order 18 with 35 stages would give a zero of X1, X2 or X3 in characteristic 0, with f != 0 (and c != 0 for X1), possibly after reflection and exchanges of stages.
**The equations in `prove.py` are the equations X1, X2, X3 of the text**, for all 12 cases [X].
So, *if the exact computation of [N35b], Section 2, is correct (another check; not repeated here), order 18 needs at least 36 stages*, already for y' = M(t)y, over every field of characteristic 0.

I found no error that affects the result. One step was really missing (6.3; its repair in [N35b], Section 4, is correct). The other omissions are small and are closed in Section 2.

Labels: [P] proved or recomputed by hand here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted, not proved again.
Notation of [N35]. [SP] = `writeup/proof/short_proofs.tex`; [G9], [G9b], [G12] = `../../growth9/`, `../../growth9b/`, `../../growth12/NOTES.md`; [C12a], [C12b] = `../growth12a/`, `../growth12b/CHECK.md`; [16b] = `../../one_more/order16_29b/NOTES.md`.
(D): r(C-c) is 0 at every stage with node c. (M9): criterion for a row of order 8 to have order 9 ([G12], Section 2). "Drop": stage j reduces dim T_8 by one.

## 1. Statement by statement

| statement in [N35] | verdict | what was checked |
|---|---|---|
| **2.1** bA = b(1-C); d_5..d_9 = 5, 7, 9, 11, 14 at both ends | correct [P], [Q] | 10+14+12 = 36 if bA != b(1-C). Otherwise 10+14+11 = 35, all equalities; the reflected tableau also has the fewest stages, so the same count holds there |
| 2.1 e in E_9 with polynomial K = tL of order 1 | correct [P] | hat-F_8 kills e (lem:end (b)). int t^i K is the same for i = 0..8, so L is orthogonal to P_7 for t(1-t). The polynomial is not 0, because be != 0. L(0) != 0 |
| **2.2** which parts of [G12] are used | correct [P], [Q] | 1.1 |
| **2.3** table (T) | correct [P]; one reference missing (2.1) | Pairings have length 9+8 = 17 = p-1. dim T_8(s) = 35-s-15+#(pivots of F'_9 above 35-s); all seven values recomputed. Only Piv F'_9 is used, so (T) holds after every exchange |
| **2.4** h = f1' up to a factor | correct [P] (2.2) | h on 21..34 is a row on 2'..15', orthogonal to F'_9; R'_9(15) has dimension 14-13 = 1 |
| **(REC)** | correct [P], [X] | f1'(t^k) = b(1-C)^k h, with no part from stage 35 for k >= 1; length 9+8 = 17. (2.1) on t^j, j = 1..7, gives k = 3..9. j = 0 is not available and is not used |
| **Lemma 1** | correct [P], [M]; range of w too small (2.3) | |
| **Lemma 2** | correct [P], [M] | x != y is used here (G has at most a simple zero at 0). dim T_7(16) = 1 does not need d_10 |
| **Lemma 3** | correct [P], [M] | It needs that stage 16 has order *exactly* 8 (2.4) |
| **Corollary 4** | correct [P] | If u_16 = 0, then u, Cu, AB, Au are four independent columns in T_8(16) with polynomials in t^2P, against K. The step c_16 = 0 is not needed |
| (R3), (R4), ZB = Zu = 0, **(e)** | correct [P], [M] | Coefficient 2 from the terms of order 2; no B-term from order 1 |
| (4.1), **(SC)**, **Proposition 5** | correct, complete [P], [M] | All formulas recomputed, also for c = 0 and coinciding nodes |
| Stage 19 after (Ch) and (A) | correct [P], [M] | |
| **Section 5**, pairs of O, A, Ch | correct [P], [M] | Each contradiction recomputed. Only (O,Ch') and its reflection remain; there 3mu(c) = ka+rh and (X1) follow, c != 0 |
| **Section 5, (O'')** | correct [P], [M] | 1.2 |
| Section 6, om != 0, (6.1), ta | correct [P]; one detail (2.5) | |
| 6.2 | correct [P], [M] | c = 0 is allowed in X3, and the systems allow it |
| **6.3** | **one case missing in [N35]**; with [N35b], Section 4, complete [P], [M] | 1.3 |
| 6.4, 6.5 | correct [P], [M] | In 6.4 the new stage 19 is uncoupled to 18, so only h = A nu or C nu is left. 6.5 uses only that 16, 17 are coupled and 18 is uncoupled to both |
| **Section 7**, normalizations | correct [P], [X] | 1.4 |

**1.1 [G12] with d_9 = 14 only.** I read [G12], 4.1 to 4.5, (5.1), and the order of stage 16 for their hypotheses. d_10, F_10 and p >= 20 occur only from "Stage 17 has order 9" on, and [N35] uses nothing after that point; its K_7(16) = 0 comes from Lemma 2.
 What is used: three stages of order 8 (d_9-d_8 = 3), polynomials unique in E_9 (p >= 18), (M9) for F_9.
 Derived again [P]: 4.2 for type A, 4.4, 4.5 for (S1) with m3 = 0, all of [G9], Proposition 4 (for k = 7, with K_6(13) = K_7(15) = 0), and (5.1) in both cases with the repair of [C12a], 2.1. So stage 16 has order 8, Piv F_9 = {2..14,16}, and (2.1) holds with x != y.
 The rest (4.1, 4.2 type B, 4.3, the other cases of 4.5, Lemma 4) is quoted; [C12a], [C12b] checked it. The searches in [C12b] and the ten stored ends in [C12a] (d_10 >= 18 there) show the same orders 7, 7, 8, 8, 9, 8.

**1.2 Exchanges at both ends at the same time.** They are allowed. Every exchange is of two neighboring uncoupled stages, and the result is a method of order 18 with 35 stages, so *all* statements for both ends hold for it. An exchange at one end can change the type at the other end through stage 18; the text takes this into account (it uses only whether 19, 20, or 16, 17, remain coupled).
 All exchanges concern the stages 16..20. They do not change v, f1, x, y, B, u (stages <= 15 fix them), nor v', f1', x', y'. So b, ka, rh, b', ... and the column h are the same before and after, and the cases b = 0 and b != 0 are not mixed.

**1.3 The missing case of 6.3** (c_16 = c_17 = 0, both coupled; 18 coupled to 16 only, c_18 = 0). Recomputed: at 17 and 18 all words of length 1 applied to T_8(16) = <x, Cu, A nu, Au> are 0; e_17 = e_18 = 0 then gives x_18 = sg p_18, so stage 18 does not drop. Correct.
 The list is complete: 17 coupled to 16 with c_16 != 0 gives type I or (V1), with c_16 = 0 (V2), (V3) or the missing case; 17 uncoupled gives type I, (V1) or (V2), after exchanges of 16, 17, 18. The alternatives for stage 19 are also complete.

**1.4 Normalizations.** v0 has order 1 and degree <= 5, so q = J^3v0 has order 4 and degree D <= 8; D = 4 gives dim Q_2(v0) = 3, not 6. nu0 has order 1 (xy != 0), so N = t^2+... is a scaling. The nodes are not scaled (0 and 1 are both fixed).
 f = b/c or om is not 0 in all cases where the systems are used, and for X1 fc = b != 0. The computation needs exactly n2 = 1, r_D != 0, f != 0, and b != 0 for X1. No other condition on x, y, x', y', c or g is assumed.

## 2. Omissions in the text, closed here [P]

1. **2.3, weights of rows in hat-E_9.** lem:sep for rows needs 2k <= p-1, which fails for k = 9, p = 18. Uniqueness follows from lem:sep for the *columns* of the reflected tableau (2k <= p). It needs bA = b(1-C), which is known.
2. **2.4, h is not 0 on 21..34.** Otherwise h is a multiple of e. But e has the polynomial K of degree 9 in E_9, where polynomials are unique, so e is not in E_8.
3. **Lemma 1.** f1(Gw) = 0 and f1(J^2w) = 0 are stated for w in Q_1(v0). For l2 one needs w = t o0, which is in Q_2(v0) only. The same proof works for all w in Q_2(v0), since psi kills Q_2(v0).
4. **Lemma 3 and the order of stage 16.** With functionals alone the lemma is false: if c_16 is x or y, there are entries of stage 16 for which a second functional of order 9 exists (`sec3.py`). Such a row is excluded by (D) at the stages 13, 14, 15 ([G9], Proposition 4). The proof uses this in "R_9(16) = <f1>", so it is correct.
5. **Section 6, "one number ta".** If be1 is the coefficient of (C-c_16)u and al that of nu-(nu_16/u_16)u in e, then nu_j = ta u_j with ta = nu_16/u_16+be1 c_16/al at all uncoupled stages with node 0. After an exchange ta is the same number as soon as one such stage has u != 0, and only such stages are used.
6. **The objects.** The proof is for generalized tableaux with the fewest stages. This is enough: a method with at most 35 stages gives such a tableau with exactly 35 stages (the bound 35 is known).
7. **6.3:** the missing case, closed in [N35b] (1.3 above).

## 3. Programs (own; only `equations.py` imports `prove.py`, to compare)

- **`local.cpp` [M]: Sections 4 to 6 tested without their cases.** Input: (R3), (R4), Zu = ZB = 0, om != 0, u_16 != 0, the values of (T) for s = 16..20, and the condition from e, for *every* order of the stages 16..20 that the couplings allow, at both ends. The program lists all nodes and couplings modulo P (up to scaling of the stages) and asks whether h or h' has one of the forms X1, X2, X3. It does not know the types.

| run | configurations that satisfy both ends | without the form X1, X2, X3 at either end |
|---|---|---|
| P = 5, all (two versions of the search) | 240 | **0** |
| P = 7, all | 5040 | **0** |
| P = 11, 1/150 of the configurations of 16..19 | 810 | **0** |
| control: no exchanges, P = 5; P = 7 | 4356; 36990 | 2472; 18600 |
| control: without dim T_8(20) = 1, P = 5 | 21162 | 10335 |
| without the condition from e, P = 5 | 840 | 0 |

 So the conclusion of Sections 4 to 6 holds modulo 5 and 7 in all cases, it is not empty, and the exchanges and dim T_8(20) = 1 are necessary. The last line suggests that the condition from e is not necessary for the conclusion; modulo 5 only, and not used.
 *Limits:* nodes in F_P only; P = 5, 7 have few different nodes. This is a test, not a proof.
- **`sec3.py` [M]: Section 3 with functionals.** All pairs (f1,v0) with (2.1), x != y, dim Q_2(v0) = 6, modulo 13 and 17, and half of the values modulo 19. Lemmas 1 and 2 and the form of (R3) hold in all 1620, 4176, 2807 cases where R_7(15) has rank 5; Lemma 3 holds for all stages 16 except those of Section 2, item 4, and these all violate (D).
- **`equations.py` [X]: X1, X2, X3, deg q = 5..8**, derived again from the text (integration of v0, (REC) with M_k as integrals). In all 12 cases the equations and `generators` of `prove.py` (with n2 = w1 = w2 = w3 = 1, b = fc) span the same space over Q. The coefficient formula (L) and the integration by parts of (REC) in [N35b], Section 1, were also checked by hand [P].

## 4. Not checked

- The exact computation of [N35b], Section 2 (ranks, kernel vectors), and the Singular and msolve runs.
- The quoted results in Section 5, beyond what is said in 1.1.
- `stored35.py` was not run; I read its log, which agrees with the statements of Section 3.
- I read the proofs before checking them, so they were recomputed, not found independently. `local.cpp` is the part that does not follow the proof.

## 5. Quoted results used [Q]

[SP]: lem:min, lem:sep, lem:growth, lem:end, lem:reflection, lem:two. dim hat-F_5 >= 6 if bA != b(1-C) (`../../order12/NOTES.md`, Section 2). d_9 >= 14 ([G9b], Theorem 1). [G9b] before (P5), and [G12], 4.1 to 4.5 with Lemmas 3, 4, as corrected in [C12a], Section 2. [16b], Lemma 4 (dim Q_2(v0) = 6) and (Mo); (Mo) was derived again for nu.

## 6. How to reproduce

Laptop, one thread, each run at most about 30 s and 300 MB. Build outside the repository.

    c++ -O3 -march=native -std=c++17 -DP=5 local.cpp -o l5      (also -DP=7, -DP=11)
    ./l5;  ./l5 fast;  ./l5 noEx;  ./l5 fast noEx;  ./l5 no20;  ./l5 noE       logs/local_P5.log
    ./l7 fast;  ./l7 fast noEx                                                 logs/local_P7.log
    ./l11 fast samp=150                                                        logs/local_P11_sample.log
    python3 -B sec3.py 13;  python3 -B sec3.py 17;  python3 -B sec3.py 19 2    logs/sec3.log
    python3 -B equations.py                                                    logs/equations.log     (python3 equations.py X2 5 show: prints the equations)

Errors of my own on the way: `sec3.py` first had a wrong index in psi, then asserted Lemma 3 without the order of stage 16 (this led to Section 2, item 4), and then compared a coefficient that depends on the normalization of ph. A first version of the search for P = 7 was too slow and was stopped after 110 s.
