# Check of `../../growth9/NOTES.md`: dim F_4 = 3 gives d_9 >= 14, except in case O1

Date: 2026-12-08. Check by one AI agent; not peer reviewed, not formalized.
(Added by the supervisor: O1 and O2 were closed afterwards in `../../growth9b/NOTES.md`, checked in `../growth9b/CHECK.md`. This file describes the state before that.)

**Verdict: the claim is correct.** For a tableau with the fewest stages, p >= 18 and dim F_4 = 3, d_9 = 13 is impossible outside case O1, over every field of characteristic 0. I found no wrong step in Sections 1 to 4.2.
There are five small omissions; all are closed below. O1 and O2 stay open, so **d_9 >= 14 is not proved for all ends and no lower bound changes.**

Labels: [P] by hand here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted. [SP] = `writeup/proof/short_proofs.tex`; CE = `../order16_end/CHECK.md`. Notation of the notes and of CE, Section 1. "Mine" marks additions of this check.

| statement | verdict |
|---|---|
| d_9 = 13 forces 5, 7, 9, 11, 13; two stages of each of the orders 5 to 8 | correct (lem:two for k = 5..8 needs p >= 13). Nothing is assumed about the sequence of the stages; every sequence that occurs is derived |
| (F), (Inj), (E), (Z0) | correct |
| tails, test (T), "the f_i span the dual space because 2k <= p" | correct: a polynomial in U_k(m) killed by all f_i has the zero column, so it is 0 by lem:sep. The largest k is 9, so p >= 18 is needed here |
| Lemma 1 | correct |
| Lemma 2 | correct; in the case q1 = 0 one equation is missing in the text (closed, 2.1) |
| Lemma 3 (a) | correct; gap in the case det = const t^2 (closed, 2.2) |
| Lemma 3 (b), dim Q_2(U) <= 6 also for singular B | correct (2.3) |
| Proposition 4, all cases | correct |
| "Uniform statement": two faithful spaces give d_(k+2) >= d_k+5 | not proved by Proposition 4, which also assumes the orders k, k, k+1, k+1 in this sequence. **True; gap closed** (2.4) |
| Proposition 5 | correct |
| 4.1, stage 10 of order 6, with [X] | correct; own computation agrees |
| 4.1, stage 10 of order 7, with [X] | correct; own computation agrees |
| 4.2, opening II and the bullet "stage 11 of order 6" | correct; "r_11A has no r_10-part" needs a normalization (closed, 2.5) |
| table, row "gamma, N_9(q) = 0, opening I, no row that acts as f'(0)" | true, but Section 4.2 does not prove it: it sends all of "stage 11 of order >= 7" to O1. **Gap closed** (2.6) |
| list of cases | complete: d_4 is 3 or 4; for d_4 = 3 K_5(9) is 0 or not; stage 10 has order 6 or 7 |
| Section 1, consequences | numbers correct, conditional on O1 and O2; one ingredient is not named (Section 4) |
| 4.3 (what is known about O1) | not checked, except: "act on V_7 as combinations of e_1, e_2, ..." says nothing as written, since every functional on V_7 is one |

## 1. Hypotheses at each use [P]

**Proposition 4.** K_k(b4) = 0 is contained in K_k(b5) = 0. K_(k+1)(b5) = 0 by (F). K_(k+2)(b6) = 0 because R_(k+1)(b6-1) = R_(k+1)(b5). If there are stages between b3 and b4, K_(k-1)(b4-1) = 0 is not known; it is not needed, because g2Z ends at b3 at the latest. In the same way f1Z and f2Z end at b4 and b5.
I recomputed (1), (2), (P), (Q) and all coefficients, including (S2)(O2): la = -1, s' = si' g1+si g2, m2 = -(1+si)chi-si' psi, g1 = -chi and g2 = (1+si)chi/(y-w) at b2, so s = chi there. No step divides by a number that can be 0.

**Proposition 5.** Dimensions: R_6(12) 4, R_7(13) 3, R_7(14) 4, R_8(15) 3. Lemma 3 (b) is used with j = 6, m = 14, Lemma 2 with j = 6, m = 14; both need F_9 exhausted at 14, which is where d_9 = 13 enters. Stage 16 exists since n >= 34.

**4.1.** Stage 10 of order 6: Lemma 3 (a) with j = 5, F_7 exhausted at 10. Jq is in V for alpha (b = 0) and gamma, (t-h)q for beta. An element of degree 5 gives the exponent 6 at infinity; a = 6 would make V one-dimensional. K_6(12) = 0: if not, R_7(12) kills v0, so v0 is in U_5(12), and Lemma 2 applies with j = 5, F_8 exhausted at 12.
Stage 10 of order 7: s = 0 would make rho act as 0, against K_6(9) = 0. The value dim Q_2(v0) = 6 [X] is not needed; Lemma 2 gives the contradiction. K_5(10) = 0 [X] is needed.

**4.2.** The exponents at x of the plane P_c are (0,e) for c = x and (0,e-1) for c = 0 (recomputed from B, A0, G). K_6(10) = 0 does not follow from (F) here, but from rho(q) = 0, r_10(q) != 0 and K_6(9) = 0. K_6(11) = 0 in both bullets follows in the same way, and K_7(12) = 0 by (F).
K_6(12) = 0 in the first bullet: K_5(11) != 0 holds anyway, so the sentence "as in 4.1" must be read with U_5(11) = <v>; then U_6(11) = <v,tv,Jv> and the rest is the same. dim Q_2(Jq) <= 5 is the J-image of the relation of q.

## 2. Omissions, closed here (mine) [P]

**2.1 Lemma 2, q1 = 0, third step.** g(tv) = c0 g(v)-g(w) alone allows c0 != 0. But g(tw) = c0 g(w)-g(u) reads 0 = c0 g(w), so c0 = 0, and then g(w) = 0.

**2.2 Lemma 3 (a), det = const t^2, A0 != 0.** "The third one stops" fails if G n0 = 0: on Q_2(U) alone a node c != 0 is then possible. But in this case m0 A0 = 0 and m0 G n0 = 0, so the component z2 of z satisfies t z2' = const z2. So U contains a monomial, and Lemma 1 excludes it. (If G n0 = 0, U is spanned by two consecutive monomials.)
In (b) the third step stops always: (T) for tJy gives c = 0, and then g(Jy) = 0.

**2.3 dim Q_2(U) <= 6.** A linear dependence between the six relations (R, tR and J of R) is (m1+t m1')(tB+A0) = 0 and m2B = -m1'G, m2A0 = -m1G. Since det(tB+A0) is not identically 0, m1 = m1' = 0, so m2(tB+A0) = 0 and m2 = 0. B need not be invertible. So dim Q_2(U) <= 12-6.

**2.4 The uniform statement.** *Let 5 <= k <= p-6, b1 < b2 < ... the stages that are not pivots of F_k, at least six, K_(k-1)(b3) = 0 and K_k(b5) = 0. Then d_(k+2) >= d_k+5.*
Suppose not. By lem:two there are exactly two stages of order k and two of order k+1. b1 has order k, b2 has order k or k+1.
- *b2 of order k.* b3 has order k+1 because R_(k+1)(b2) = 0. b4 has order k+1 by the argument for stage 14 in Proposition 5. This is Proposition 4.
- *b2 of order k+1*, row g, node x. As for stage 10 in 4.1: gA = psi, gC = xg, psi(C-x) = -psi A. A row of order >= k+1 at b3 would give psi = const psi A (argument for stage 11 in 4.1), so b3 has order k, row chi. A row of order >= k+2 at b4 would have (x-y)g+(1-mu)psi = 0, so y = x, mu = 1, against the entry at b2. So b4 has order k+1, row h, node y:
 hA = al chi+be g, h(C-y) = mu g+nu chi+ka psi, and hZ = 0 is al chi(C-y)+be(x-y)g+(be-mu)psi+(al-nu)chi A-ka psi A = 0   (H).
 (i) *al = nu = 0 is impossible:* be != 0, so y = x from (H) at b2, mu = 0 since h(C-x) is 0 at b2, and be psi = ka psi A, a contradiction at b1.
 (ii) *No f in <f1,f2> has fA = l with an h-part, when fA is in G = <g,h>.* Its node is y and s = s0 g; (P) gives nu = -al. If al != 0, (H) at b3 gives c_(b3) = y, so nu = 0. So al = nu = 0, against (i).
 (iii) So f2A = f1+l' (otherwise fA would run through G), and f1A = g, s = s1 g+s2 h. (P): (x-x1)g+(1-s1)psi = s2(al chi+be g), so s1 = 1, s2 al = 0. s2 = 0 gives x1 = x and s = g != 0 at b2, a contradiction. So s2 != 0, al = 0. With l' = la h, (Q) has the h-coefficient s2+la(y-x1) = 0, so la != 0, and the chi-coefficient la nu = 0. So nu = 0, against (i). QED

 The notes use Proposition 4 only after the sequence has been proved, so the main claim does not need 2.4.

**2.5 4.2, opening II, stages 11 and 12.** r(C-c) is a combination of earlier rows, not 0, so (T) does not apply directly. rho kills Q_2(q). If c_11 != c_10, subtract a multiple of r_10 from r_11; if c_11 = c_10, the entry at stage 10 is 0. So r_11(C-c_11) acts as 0 on Q_2(q), and the computation of Lemma 2 (second step) applies: an r_10-part of r_11A would need l(x) = 0, that is e = 1.
Then r_11 acts on Q_3(q) = V_7 as a multiple of the functional f_c: t^i q -> c^i, J(.) -> 0, c in {0,x}. K_7(11) = 0 gives c_11 != c_10. For stage 12 remove first the r_11-part, then the r_10-part, in the same way; a third row of order >= 7 would depend on r_10, r_11 on V_7, against K_7(12) = 0.

**2.6 Opening I without a row that acts as a multiple of e_1.** Here rows means rows of R_7(m), with m before the second stage of order 6. Let stage 10 have order 7. r_10(q) = 0 would make r_10 such a row, so r_10(q) != 0. Suppose that stage 11 has order >= 7. As in 2.5 (e = 4) r_11A has no r_10-part, so r_10 and r_11 kill J(Q_2(q)) = t^3P_4, which contains tq. So r(tq) = 0 = c r(q), and r(q) != 0 only for the node 0.
So some combination of r_10, r_11 that ends at stage 11 kills q, hence Q_3(q) = t^2P_5, and acts as a multiple of e_1. Contradiction. So stage 11 has order 6, and this bullet is proved in 4.2.

## 3. Consistency with the stored methods [N]

`stored.py` computes the orders of the stages and the spaces K_k(m) (`logs/stored.log`).

| ends | orders of the stages 9, 10, ... | result |
|---|---|---|
| right ends of orders 20 to 23, d_5..d_9 = 5, 7, 9, 11, 14 | 6 6 7 7 8 8 9 **8** | F_7 and F_8 are exhausted at 10 and 12, K_6(12) = K_6(13) = K_7(15) = 0. **First step that fails: "F_9 is exhausted at 14"** (Proposition 5); the last pivot is 16. Proposition 4 with k = 7 applies and is satisfied: stage 16 has order 8. At orders 21 to 23 the nodes are those of (S2)(O2): c_13 = c_14, c_15 = c_12 |
| the same ends, Proposition 4 with k = 6 | 6 6 7 7 8 8 | d_8 = d_6+4. Not excluded, because K_5(11) has dimension 1 (type A) |
| both ends of order 12, 19 stages, 5, 7, 10, 12, 14 | 6 6 6 7 7 8 8 9 9 and 6 6 7 6 7 8 8 9 9 | fails at the start: p = 12, and three stages of order 6. Proposition 4 with k = 7 is not contradicted, although the orders are 7 7 8 8 9 9: K_6(14) has dimension 1. **So K_(k-1)(b3) = 0 cannot be dropped** |

**Theorem 2 of CE follows from Proposition 4 with k = 6 [P, details mine].** Type B means K_5(11) = 0. So K_5(10) = 0, and stage 12 has order 7 (argument in 4.1); the orders are 6, 6, 7, 7. If K_6(13) != 0, then U_6(13) = U_6(12) = U and the three rows of R_7(13) kill Q_1(U), so dim Q_1(U) <= 4. The hypothesis dim Q_1(U) = 5 excludes this. Order p >= 12 is enough.

## 4. The count in Section 1, if d_9 >= 14 held at all ends [P]

hat-d_k = dim hat-F_k. lem:two gives d_(k+1) >= d_k+2 for 5 <= k <= p-5, so d_k >= 2k-4 for 9 <= k <= p-4, and the same for hat-d_k. It is used for d_q, and for hat-d_(q-1) (p = 2q) or hat-d_q (p = 2q+1). All these indices are <= p-4.

| p | count | bound |
|---|---|---|
| 18 | 10+14+11 (hat-d_8 >= 11 is the old bound) | 35 |
| 2q >= 20 | (q+1)+(2q-4)+(2q-6) | 5q-9: 41, 46 at p = 20, 22 |
| 2q+1 >= 19, with an end column | (q+1)+(2q-4)+1+(2q-4) | 5q-6: 39, 44 at p = 19, 21 |
| 2q+1 >= 19, without an end column | (q+1)+(2q-4)+(2q-3) | 5q-6 |

- *bA = b(1-C):* the right end is the left end of the reflected tableau, which also has order p and the fewest stages.
- *bA != b(1-C), with an end column:* the argument of the notes is not made for this situation (F_1 != 0). One needs hat-d_5 >= 6 [Q, `../../order12/NOTES.md`, Section 2; reread], which gives hat-d_k >= 2k-4 for k >= 5. **The notes do not mention this.** With [SP] alone (hat-d_5 >= 5) the count is one smaller.
- *Without an end column:* hat-d_k >= 2k-3 for k >= 5 needs lem:two for k = 4 in situation (iii) (CE, Section 6). I redid it: with moments from j = 0 the equations (rec), (quad), (cubic) hold for j = 1..4, 2..4 and 1..4, which is as many as in [SP]; fact (d) needs p >= 9. Correct.

The numbers 35, 39, 41, 44, 46 for p = 18, ..., 22 are right. They are conditional.

**What the proved part gives now [P, mine].** A method of order 18 with 34 stages would have bA = b(1-C) and d_9 = 13 at both ends, so both ends would be O1 or O2. To get 35 at order 18 it is enough to exclude these at one of the two ends.

## 5. Computations

**Exact [X]**, own programs. `exact_planes.py`: for a = 2..5 the planes of Lemma 3 (a) with JV of degree 6, from their differential equations; Jq or (t-h)q in V together with N_7 V = 0 has no solution, for both openings, all x != 0, all h, d, and k not 0, 1 (Groebner bases over Q, so over every extension field). Without N_7 there are solutions in 6 of the 16 cases, so the condition on N_7 is needed.
`exact_fields.py` (own arithmetic in Q[k]/(P)): the resultant 1/317520000; the quartic; rank 4 of N_7, I_2, I_1, I_0; the cubic; dim Q_3(q) = 6 and 7; e = 4 and e = (-179+492k-252k^2)/17, not 0 or 1; (J^2q)(x) != 0. All agree with the notes.

**Proposition 4 [M]** (`block.cpp`): explicit rows, diagonal C and strictly lower triangular A, r stages before b1, only the conditions that the proof uses. P = 3, r = 1 and 2, exhaustive up to changes of basis: 310392 blocks b1..b4 for r = 2 (13320 with al != 0), 209232 continue with f1, **none with f1 and f2**. P = 5, r = 1 and 2, partial (time limit): none.
*Controls:* violations are found when f1Z = 0, f2Z = 0, g1Z = 0, g2Z = 0, the injectivity on <f1,f2>, or "s is 0 at x-nodes" is dropped. No violation was found without (E) or without the other two injectivity conditions; these searches are exhaustive only for (E) on <f1,f2>, so I do not claim that the conditions are superfluous. INTER=1: the sequence of 2.4; none.

**Lemmas 1 to 3 [M]** (`tails.cpp`): all polynomials in V_3 (P = 11), V_4 (11, 13), V_5 (11, 13, 17, 19), V_6 (11), and all planes in V_3 (11), V_4, V_5 (11, 13), nodes in F_P. No violation. The largest closure with dim Q_2(v) <= 5 is 3, as in the proof. For planes with dim Q_1 <= 4 every complete closure has the form (a).
*Control:* for dim Q_2(v) = 6 complete closures exist (48290 polynomials in V_6). The control for planes with dim Q_1 = 5 found no complete closure in its samples from V_4 and V_5, so it shows nothing.

**Openings [M]** (`openings.cpp`): stages built from the definition of F_k, d_2..d_9 = 1, 2, 3, 5, 7, 9, 11, 13; random up to stage 8, then a randomized search (not exhaustive) up to stage 16; P = 17, 19, 23, 29, also with k at the roots of the cubic and the quartic. No claim on rows in 4.1, 4.2 and Proposition 5 is violated. The test (T) is not applied, so the statements with K != 0 can be seen to be needed:
stages 15 and 16 of order >= 9 do occur, always with K_6(13) != 0; a stage 12 of order >= 8 and orders 8, 9 of the stages 13, 14 occur, only with K_5(10) != 0 and K_6(12) != 0. With all K = 0 a stage 15 of order >= 9 exists (P = 29, c_6 = c_7 = 7, the opening of the known methods), and no stage 16.

**Programs of the notes, rerun.** The six Python programs and `grow` for P = 17 and 23 (alpha, beta) and the control II alpha at P = 29 reproduce the stored logs (long lines in the stored logs are cut). `grow` used 1.05, 0.92 and 1.24 GB.

## 6. Not checked

- The runs of `grow` for gamma, for dim F_4 = 4, the control I beta and P = 19. The notes call them undecided or do not use them in the proof.
- Section 4.3 and the count of "54 ends".
- [SP] and Sections 1 to 3 of CE are used as they stand; I read the lemmas used (lem:min, lem:sep, lem:growth, lem:opening, lem:six, lem:onestep, lem:two, lem:typezero) and found no problem.

## 7. An error made during this check

The first version of `stored.py` scaled rows of rounding errors to size 1 and so reported K_6(14) = 0 at the order-12 ends, which looked like a counterexample to Proposition 4. The row g2Z is a nonzero multiple of the unit row at stage 14, where the starting column is 0 to working precision, so it is in K_6(14). The log is from the corrected program.

## 8. Programs (laptop, one core, each run about 1 minute or less)

    python3 exact_planes.py;  python3 exact_fields.py            2 s, 1 s
    clang++ -O2 -std=c++17 block.cpp -o block                     (build outside the repository; also tails, openings)
    ./block 3 2 none 30;  ./block 3 2 Zf2 8;  INTER=1 ./block 3 2 none 25          arguments: P, r, dropped condition, seconds
    ./tails 11 5;  ./tails 11 5 p                                 polynomials; planes
    SLICE=0.5 ./openings 17 1 25;  SLICE=5 ./openings 29 2 25 7;  GAMMA=1 SLICE=1 ./openings 23 4 25 3        (also 17 3 25 16; 19 5 25 8; 23 6 25 13; SLICE=0.3: 19 7 25)
    python3 stored.py FILES                                       stored methods of orders 12, 20 to 23
