# Check A of `../../one_more/order16_29b/NOTES.md`: no method of order 16 with 29 stages

Date: 2026-12-08. Check by one AI agent; not peer reviewed, not formalized. A second check is done separately; I have not seen it.

**Verdict: the proof is correct. I found no wrong step and no open gap.** Every step was derived again by hand. Four places needed a small addition (Section 3); all are closed here, and none changes the argument.
**Consequence: order 16 needs at least 30 stages**, already for linear problems y' = M(t)y, over every field of characteristic 0, given the quoted facts in Section 5.

Labels: [P] by hand; [X] exact over Q; [M] modulo a prime; [N] numerical. [SP] = `writeup/proof/short_proofs.tex`; [CE] = `../order16_end/CHECK.md`; "notes" = the checked file.

## 1. Notation

As in the notes. A: strictly lower triangular matrix of the method, C: diagonal matrix of the nodes c_i, eta: starting column (ones), b: weights, n = 29. E_k: span of the columns w eta, w a word in A, C of length <= k; F_k: those with polynomial 0; hats: the same for rows bw. J: integral from 0.
Z = A^2-CA+AC. A pivot of a space of columns: a stage where one of its columns has its first nonzero entry. ze_k: last pivot of F_k. T_k(s): columns of E_k that vanish on the stages 1..s. R_k(m): rows on the stages 2..m orthogonal to F_k; *faithful*: only the row 0 acts as 0 on polynomials of degree <= k that vanish at 0. U_k(m): polynomials killed by R_k(m).
nu_j(r) = r(t^j)/j!. (K0), (D), (Fa), (KK), (Mo), (*), (H): as in the notes. A prime ' denotes the reflected method. K: polynomial of e_29, scaled.

## 2. Verdicts

| statement | verdict | remarks |
|---|---|---|
| Section 1: formulas for nu_j, (Z), (D), exchange of stages | correct | a method with exchanged stages is again a minimal tableau with bA = b(1-C); so every result for all 29-stage methods holds for it |
| 2.1 | correct | Proposition 1 rederived, including "bA != b(1-C) gives dim hat-F_5 >= 6" (steps (i)-(iv) of `realization/order12/NOTES.md`, and lem:typezero without end column) |
| 2.2, E_8 | correct | 20+9 = 29. Formula valid for all s |
| 2.2, E_7 | correct | hat-E_8 = Ann(F_7) (both have dimension 20); pairing of hat-E_8 with C^a eta, a <= 7, has length 15; last entry = weight(1) b_29, Legendre value at 1 is 1. Needs s <= 28, as stated |
| 2.2, Ann(hat-E_6), Ann(hat-E_5) | correct | 29-14 = 15, 29-11 = 18 |
| (T) | correct | ze'_7 <= 11 gives s <= 18; ze'_8 <= 13 gives s <= 16. The largest s used before Corollary 6 are 18 for T_8 and 16 for T_7 |
| Lemma 3, monomials; a1 = 0 (one or two powers); a1 != 0 with a2 = 0; with a2 != 0 | correct | equal nodes and nodes 0 cause no problem: contributions are grouped by node. Needs k+2 <= 8 (lem:sep); used with k = 4, 5 |
| 3.1 (quoted from CE, Section 3) | correct | all of CE, Section 3 rederived: stages 6 and 7, openings I and II, Piv F_6, states, equation (E), Piv F_7 |
| 3.2 (a) | correct | |
| (*) | correct | |
| 3.2 (b), opening II | correct | valid over every field that contains a root k: the computation is in Q[k]/(F), F irreducible [X] |
| 3.2 (b), opening I, al' = 1, al' = 0, ze_7 >= 13, ze_7 = 12 | correct | uses K only through K_1 != 0, so the scaling c_4 = 1 does not matter |
| 3.3, d_4 = 4 | correct | Step 1 of lem:two needs only that F_5 is determined at the stages 2..6; its range 5 <= k is not needed there |
| Summary of 3.1-3.3 | correct, complete | d_4 = 3 or 4; for d_4 = 3: q_8 != 0, or q_8 = 0 and q_9 != 0, or both 0 (excluded) |
| 3.4, ze_7 = 11 | correct | |
| 3.4, ze_7 = 10, (i) xi = 0, i = 1..7 | correct | f12(K) = 0 gives a_0 != 0 for every i |
| 3.4, (ii) i = 0..5, 6, 7 | correct | i = 6 is a real solution for the rows; it is excluded by Lemma 3 |
| Lemma 4, (Mo) | correct | (Mo): see 3.2 below |
| Proposition 5, Steps 1-5 | correct | see 3.1 below for extension fields |
| Corollary 6 (a), (b) | correct | |
| Corollary 6 (c) | correct | shorter proof in 3.3 below |
| Lemma 7 | correct | at stage 18 the row of W_16, W_17 is compared; independence needs T_7(17) = 0 |
| Lemma 8 | correct | s2 = 29 is allowed: the second relation holds at all stages because Ae_29 = 0, and the first is used only at j < s2 |
| Proposition 9, a = 0; a != 0 with c_18 != z; with c_18 = z | correct | dim T_8(18) = 2 is the last value in the range of (T) |
| Lemma 10, Cases i and ii, all sub-cases | correct | "z = y is the same" was done separately |
| (7.1) and the end | correct | see 3.4 below |
| Section 8 | correct, except for one remark on order 14 that is not used | Section 4 below |
| Section 9, remarks on other orders | not part of the theorem, not checked | |

**Order of the argument.** Section 3 uses no dimension from 2.2, so there is no circle: Section 3 -> (T) -> Lemma 4 -> Proposition 5 -> Corollary 6 -> Section 6 -> Section 7. Every statement is proved for all methods with 29 stages before it is used for a reordered or reflected one.
"Relevant" stages of [SP] are the stages 2..29 here (situation (i)); no stage has to be left out.

## 3. Additions (mine); all small

**3.1 Extension fields.** In Proposition 5, Step 2 an eigenvector of M1 may exist only over a larger field. The contradiction (Mo) is then used over that field. This is allowed: the dimensions of E_k, F_k, T_k, lem:sep and ZU = 0 are statements of linear algebra over the old field and stay true after the extension. The eigenvalue z itself is in the old field (it is minus the trace of M0).

**3.2 (Mo).** The proof gives Cx = 0. One still needs: the polynomial tf of Cx is 0, so f = 0, so x is in F_k and vanishes on 1..s, and x = 0 **because s >= ze_k**. This hypothesis is missing in the statement; it holds wherever (Mo) is used (T_6(13), ze_6 <= 9).

**3.3 Corollary 6 (c) is shorter.** The notes derive psi(C-xi) = -phi with phi = psi A, and phi(C-xi) = -2 phi A from psi Z = 0 (R_5(10) is faithful). phi is not 0. If phi ends at the stage e, the second equation gives c_e = xi. Then the first one gives phi_e = -psi_e(c_e-xi) = 0: contradiction.
This works for every e, not only e = 10, so the three cases d_4 = 4, q_8 != 0 and gamma are not needed. I checked them too; they are correct.

**3.4 The two permutations in Section 7.** The permutation of 12, 13, 14 changes the reflected stages 16, 17, 18. Lemma 10 for the reflected method speaks only about the reflected stages up to 15 and about T'_7(15), which depend on the stages 15..29. So both normal forms hold at the same time, and T_7(17) = 0 holds in the final order because it is proved for every method with 29 stages. The same remark covers Proposition 5: its exchange moves only 15 and 16, and T'_6(13) depends on the stages 17..29.

## 4. Consistency with known methods

**Order 12 with 19 stages (the count is an equality there too) [N]**, three methods, both ends (`logs/dims_order12.log`). The formulas of 2.2 with adapted numbers hold for *all* s: dim T_6(s) = 14-s+#(pivots of F'_5 > 19-s), dim T_5(s) = 11-s+#(pivots of F'_6 > 19-s).
The plane W = T_5(9) corresponds to T_7(15). As in Proposition 9, the seven columns e_19, W, CW, AW have rank 5, so there are two relations. **The proof stops at ZW = 0 (Corollary 6 (a)):** ZW lies in a space of dimension 19-10-8+dim T'_4(9) = 1, and **in all six cases ZW has rank 1**. So the named fact is false for these methods, and the proof does not exclude them.

In general (p = 2q, n = 5q-11, W = T_(q-1)(3q-9)) the dimension of this space is 7-q+dim T'_(q-2)(2q-3) if dim F_(q-2) = 2(q-2)-5 (the formula also covers q = 6 with dim F_4 = 3). The first part is 1, 0, -1 for p = 12, 14, 16. This explains why the argument begins to work at order 16.
At order 14 with 24 stages the analog of Lemma 7 has the dimension 24-15-dim hat-E_4+dim T'_4(9). This is at least 1 if dim hat-F_4 = 3. If dim hat-F_4 = 4 it is only at least 0, so "the dimension is >= 1" in Section 8 of the notes needs dim hat-F_4 = 3. This remark concerns order 14 only and is not used in the proof.

**Orders 14, 15, 16 with 25, 28, 31 stages [N]** (`logs/dims_higher.log`). The count is not an equality, so Section 2 fails: dim F_6, F_7, F_8 at the left end are 8, 10, 13; 7, 10, 13; 7, 10, 13, and dim F_8 at the right end is 13, 13, 12 instead of 11. At the right ends of orders 14 and 15 ZCv != 0 for v in T_5(11) (Lemma 4 needs ze_8 <= 13, and ze_8 = 14 there). At order 16 ZCv = 0, but Av vanishes at 14; this is possible because dim T_8(14) is 7 there and not 6.

**Orders 20 to 23 (47, 52, 56, 60 stages), right ends [N].** Dimensions 5, 7, 9, 11, ze_7 = 10, ze_8 = 12, dim T_7(11..17) = 6, ..., 0, dim T_6(11..14) = 3, 2, 1, 0, dim T_5(11) = 1, dim Q_2(v0) = 6, Zv = ZAv = ZCv = 0. The nodes and couplings of the stages 12 to 15 are those of Lemma 10. So the local statements describe ends that exist.
The contradiction needs e_n in E_8 and the same structure at the other end. Both are false for these methods.

## 5. What is quoted

- [SP]: lem:min, lem:sep, lem:growth, lem:end, lem:reflection, lem:prefix, lem:opening, lem:six, lem:typezero, lem:onestep, lem:two, facts (a) to (d). I read their proofs and found them correct; the ranges are respected (lem:two for 5 <= k <= 7, allowed up to 11; lem:sep for k <= 8; lem:onestep with k = 4). The version used is the working copy of 2026-12-08, which has uncommitted changes of wording.
- `realization/order12/NOTES.md`, Section 2, and O29, Proposition 1: rederived.
- CE, Section 3: rederived.
- Nothing else. No enumeration, no Groebner basis and no numerical fact is used in the proof. The exact computations are: K and its coefficients, gcd(K, JK) = t, Q_2(q) for the two openings, and the number field of the cubic.

## 6. Programs (own code, laptop, one core, each run under 1 minute)

| program | what it tests | result |
|---|---|---|
| `exact.py` (`logs/exact.log`) [X] | K, gcd(K, JK), resultant of K/t and JK/t^2, rank of Q_2(q) for openings I and II, the cubic, uniqueness of (xi, theta), theta != -1, the polynomial identities in Lemma 3, Corollary 6 and Section 7 | agrees with the notes |
| `chains.py P` (`logs/chains.log`) [M], P = 23, 29, 31, 37, 43, 47, 53 | Section 3 for functionals: all nodes, all coefficients, only (K0), (D) and K as exclusions | exactly the solutions named in the proof: r_8 with theta = -1; opening I with al' = 0, c_11 = 0 and no g_12; opening II with one row f and no g_11 (P = 23, 43, where the cubic has a root); in 3.4 only i = 6 with theta = 7, y = 0, mu = 8, nu = 0, and no f14 |
| `stages.py SEED SECONDS` (`logs/stages_*.log`) [M] | Lemma 3, (Mo), Lemma 8, Proposition 5 (Steps 1-4), Lemma 10: random stages built one after another from the linear equations, without the case distinctions of the proof | no violation in about 25000 (Lemma 3), 16000 (Lemma 8), 10000 (Proposition 5) and 27000 (Lemma 10) samples per run |
| `dims.py FILE STAGES ORDER KMAX DIGITS TOLEXP` (`logs/dims_*.log`) [N] | Section 4 | the gap between accepted and rejected pivots is at least 45 orders of magnitude |

*Controls in `stages.py`:* if one of the equations Zx = 0, ZAx = 0, ZCx = 0 is dropped, Lemma 3 fails in thousands of samples; the same for Lemma 8. Without the dimensions, Proposition 5 allows other nodes. Without K, or without ZCv = 0, Lemma 10 allows other couplings. So the hypotheses are needed, and the program can see violations.
*Limits:* these tests are random samples or finite fields; the proof rests on the derivation by hand. `stages_1.log` was made before a small change (in the test "M0 nilpotent" the entry m_22 was restricted to nonzero values); `stages_2.log` is from the final version. A first version of `chains.py` used K without the scaling c_4 = 1 in 3.2 (b); the log is from the corrected version.

    python3 exact.py
    python3 chains.py 23
    python3 stages.py 2 2
    python3 dims.py ../../one_more/order12_nonlinear/methods/s19_p12_first.txt 19 12 6 80 40

**Steps with the least margin for error**, where a third reader should look first: 2.2 for T_7; 3.4, case i = 6; Proposition 5, Steps 3 to 5. I have no specific doubt about them.
