# Check of the quoted inputs Q1-Q6 (order 14, 24 stages, linear problems): gamma ends, d_4 = 4, right-end tests, Levels

Date: 2026-12-13. One independent checker (AI agent); not peer reviewed, not formalized. Task A of
`../o14_quoted_inputs/INVENTORY.md` (items Q1-Q6). Derivations are in `NOTES.md`; programs in `code/`, output in `logs/`.
The other check of N3 Lemmas 1-2 (`../o14_qi_A_b/`) was not read. `../order14_lower_closed/CHECK.md` (LC) was read only
after this check was finished (comparison in Section 3).

Labels: [P] re-derived by hand here; [X] own exact computation over Q (sympy, `code/`); [Q] quoted (location given);
[R] author's program rerun (none here); [M], [N]: none used.
Sources: N1, N2, N3, N5 = `realization/one_more/order14_proof{,2,3,5}/NOTES.md`; E = `order14_enum/NOTES.md`;
SP = `writeup/proof/short_proofs.tex`; O16E = `../order16_end/CHECK.md`, Section 3; README = `cgpt/order14-24/README.md`.
Allowed quoted inputs: SP (lem:min, sep, end, growth, reflection, prefix, opening, six, onestep, two, (K0)), O16E Section 3,
README Section 1 (cut dimensions, the correspondence R'_7(24-s) <-> T_6(s), K), U_5(12) = 0 (N1 Theorem 1), all checked twice.

Notation (as in N5, Section 1): z, z' = last pivot of F_7 at the left / right end (counted from that end); (S): z = 10;
U_k(s), W_k(s) column / row spaces of a cut; R_k(m) rows on stages 2..m orthogonal to F_k, N_m the functional of the row
ending at m; q = t^2(t-1)^2 (I), t(t-1)(t-1/2)(t-k) (II), t(t-1)(5t^2-5t+1) (d_4 = 4), unit c_4 = c_5 = 1
(c_7 = c_8 = 1 for d_4 = 4); x_q = the column of q in E_4; Q_2(v) = <v, tv, t^2v, Jv, tJv, J^2v>; "cubic" =
18k^3-39k^2+25k-3; Fa = faithfulness lemma (O16E Lemma 1).

## 1. Verdicts

| item | statement | verdict | how |
|---|---|---|---|
| **Q1** | gamma end (d_4 = 3, N_8(q) = 0) is P4 or Gb | **correct, with the step order of Section 2 below** (same repair as LC item 14) | [P] + [X] |
| Q1a | "special q" (dim Q_2(q) <= 5) is impossible | correct | [X] `c1_special`: opening I always special (relation t(t-1)q = (6t-3)Jq - 6J^2q, eta = 1, be = -3, al eta + be = 3); II special iff cubic(k) = 0 (det Q_2(q) = -k^2 cubic/691200), and there eta, be, al eta + be are nonzero modulo the irreducible cubic. [P] the lemma (nodes 0, eta before i1; i1 = 10, 11, >= 12); [X] `c1_special`, `c1b_eta`: rank[J^2q, tJ^2q, J^3q, (t-w)Jq, t(t-w)Jq] <= 4 iff w in {0, eta} (I, II at the cubic) and never for II off the cubic (k != 0) |
| Q1b | I gamma impossible; points with q_9 = 0 are special | correct | [P]; q_9 = 0 needs dim U_6(9) <= 5, which follows from faithfulness of R_6(9) at the **same** end (Fa from R_5(8)), not from the other end (remark 1) |
| Q1c | II, k off the cubic, z >= 11 => P4, z = 11 | correct | [P] c_10 = c_9 = y, N_9 = int_0^y, N_10 = f(y), stage 11 of order 7 is a Jordan block or (K0)-trivial; [X] `c2_p4`: the five conditions give exactly 8y^4-48y^3+109y^2-105y+35 = 0 and 35k = -24y^4+104y^3-147y^2+70y (equal to both printed forms modulo the quartic); quartic irreducible; k != 0, 1, 1/2 and k off the cubic at all four roots |
| Q1d | z = 10, type A impossible | correct | [P]: v0 = Jq forces rank <= 4 above (impossible off the cubic); v0 = (t-y)q forces a_{11,10} = 0 or c_11 = c_10, both against dim(V+JV+tV) = 5 ([P] from dim Q_2(q) = 6; [X] `c1_special`) |
| Q1e | z = 10, type B: one node impossible, else Gb with U = <J^2q, mq> | correct | [P]; no change of basis needed (same as LC remark (i)) |
| Q1f | (S) at every non-gamma end | correct | [Q] O16E Section 3, Corollary (checked twice); N5 Section 4 / `classify.py` not needed |
| Q1g | step order (LC item 14) | **repair confirmed and completed** | [P] Section 2 below: every end reaches z <= 11 using only its own data; only then are the other end's dimensions used |
| **Q2** | strict cut inequality | correct | [P] re-derived (projection onto V, Gauss-Jacobi nodes of t(1-t), sign of int_0^a u); valid over any field of characteristic 0 |
| Q2a | dim U_7(s) = 17-s-[z>s], dim U_6(s) = 14-s+[25-z'<=s] (9 <= s <= 15) | correct | [P] from README Section 1 formulas [Q, twice] and T_k(s) cap F_k |
| Q2b | R_6(m) faithful iff z' <= 24-m | correct | [P] |
| Q2c | z + z' <= 25 when z >= 11 | correct for 11 <= z <= 14 [P]; for z = 15, 16 not derivable from the cut inequality (U_6(z-1) may be 0) | **unused**: Section 2 gives z <= 11 at every end directly (remark 2) |
| **Q3** | right ends available to a gamma left end: z' = 10 with type A or B, or P4 | correct | [P] from Q1 applied at the right end |
| Q3a | necessity of testA | correct **when U' is not contained in t^2P** | [P]; remark 4 |
| Q3b | necessity of testB (N3 Lemmas 1, 2 with N5 Section 8) | correct | [P] both lemmas re-derived, including x' = z' and the EXAMINE cases; B-block facts used: Z = 0 and A != 0 on the right block S (remark 3) |
| Q3c | necessity of testP | correct | [P] + [X] `c7_testP`: for a root Y of K/t, K/(t-Y) represents f -> f(1-Y) under B, and the roots of K/t are symmetric about 1/2 |
| **Q4** | P4 cases A' (b_11 = 0), B1 (a_{12,11} = 0), B2 (c_12 = c_11) are exhaustive and their conditions necessary | correct | [P]; [X] `c6_misc`: dim Q_2(b) = 6 at all 24 P4 points, so A' is the stated quadratic condition. Counts 48/72/144 not recomputed ([Q] FINDINGS 235, checked twice) |
| Q4a | Gb rank conditions give p = P/d, s = S/d; p = 0 impossible | correct | [X] `c3_gb`: Groebner basis with guards k(k-1) cubic p (s^2-4p) != 0 gives exactly d p = P and the linear relation for s; the README curve satisfies all minors; gcd(d, P) = 1; p = 0 (with b, Jb in t^2P, s != 0) gives (1) |
| **Q5** | d_4 = 4 impossible | correct | [P] + [X], by a route that does **not** need N1 Lemma 4 or N2 Proposition 2 (Section 2 of NOTES): N1 Lemma 1 re-derived ([X] `c5b_lemma1` for stage 9 of order 6); V = <Jq, (t-y)q>, y = c_9 not 0, 1; type A: v0 = Jq; A2 excluded (rank 4 for all w, [X] `c5_d4`), A1 forces {c_12, c_13} = {0, 1} ([X]) and then a node-1 row with an f''(1) term in R_7(12) (after exchanging 12, 13 if needed), excluded by E Section 6 [P, re-derived, also for a general such functional]; type B two nodes: (s, p) in {(2,1), (1,0)} only, both excluded ([X]); one node: as type A |
| **Q6** | Levels: alpha rows N_7, theta N_7, N_9; beta rows F, N, NJ with N = uA+vP, ue+vp = 0; common kernel U_5(9) | correct | [P]: theta N_7 = (g-1)N_7 + g_8 N_8 + c_9 N_9 on V_5 from r_9A = r_7; [X] `c4_levels`: N_7, theta N_7, N_9 independent except II with 6k^2-15k+10 = 0; [X] `c4b_alpha_sub`: there c_9 = k = c_7 and r_9(C-k) = r_7, excluded by diagonal C (the "missing alpha subcase" of N5 Section 3) |

**Overall: Q1-Q6 hold in characteristic 0, given the allowed quoted inputs. No statement was found wrong; nothing
circular was found once the steps are ordered as in Section 2.** Items Q1-Q6 can be counted as checked a second time
(LC was the first), except the counts 48/72/144 and the degree-66 orbit, which are checked twice elsewhere (FINDINGS 235, 239).

## 2. Order of the steps (Q1g; no circularity)

Phase 1, at each end separately, with only that end's data, SP, O16E Section 3 and the all-cuts statement (K in U_7(s), s <= 23):
1. d_4 = 4: Piv F_7 = {2..10} (N1 Lemma 1, re-derived), so z = 10.
2. d_4 = 3, alpha or beta: z = 10 (O16E).
3. d_4 = 3, gamma: R_4(7) faithful => R_5(8), R_6(9) faithful (Fa) => dim U_6(9) = 5 => q_9 = 0 is special. Special q is
   impossible (uses dim U_7(i1) = 17 - i1 - [z > i1] <= 5 for i1 >= 12, (S) at this end when i1 = 11 and z = 10, and
   faithfulness of R_7(10) when i1 = 11 and z >= 11). Off the cubic, q_9 != 0, so R_5(9), R_6(10), R_7(11) are faithful, and
   z >= 11 gives P4 with z = 11.

So z, z' <= 11 at both ends. Phase 2 then uses dim U_6(s) = 14-s (s <= 13), U_5(12) = 0, and the type A / B analysis.
This is the repair of LC item 14; Phase 1 also covers the point of LC item 11 (step 3 above).

## 3. Remarks and problems found (severity)

1. **(minor, wording)** N5 Section 5, "If q_9 = 0, the six generators of Q_2(q) lie in U_6(9), of dimension 5": the
   dimension 5 must come from faithfulness of R_6(9) at the same end (Fa), since the other end's z' is not yet known.
   LC item 11 makes the same point.
2. **(minor)** N5 Section 5, "z + z' <= 25 if z >= 11": follows from the strict cut inequality at s = z-1 only for
   z <= 14. Not needed: Phase 1 gives z <= 11 at every end.
3. **testB, which B-block facts (INVENTORY Task A).** N3 Lemmas 1-2 use: (a) Z = 0 on the right block S = 13..15, hence
   A^2 = 0 = [C,A] there (N2 Lemmas 1-2 reflected, needing (S) at the right end); (b) A != 0 on S (N5 Section 8: otherwise
   JU = U_7(15) contains K); (c) U_7(15) has dimension 2 and U_6(15) = 0 (left z <= 15, right z' = 10). README Section 5
   (checked twice) proves (a) and (b) by the same own-end arguments. README Section 5's further claim that the nodes on S
   are not all equal uses the mixed (A-B) exclusion; N3 Lemma 1 does not need it, since it treats x' = z' itself, and
   Lemma 2 applies only when the kernel is a line, which forces x' != z'. README Section 9 is not needed.
4. **(low; to confirm)** testA as written in the P4 notes ("v0' = (U' cap t^2P)'") is a necessary test only when
   U' cap t^2P is a line, that is, U' not contained in t^2P. The Gb certificate checks this at its place ("the linear
   coefficient is nonzero on U'"). For P4 I could not confirm that the code asserts it: the relevant part of
   `realization/one_more/order14_gamma_p4/p4lib.py` could not be inspected during this check (the tool output was not
   available). If U' is in t^2P at some P4 candidate, testA there must be replaced by a test over the pencil of v0'.
5. **(minor, d_4 = 4)** N2 Section 6a / N5 Section 7 say the type-B two-node case gives "only la = ka = 1". The rank
   condition alone also allows {la, ka} = {0, 1} (p = 0, s = 1); it is excluded only by the additional p = 0 conditions
   (b, Jb in t^2P), which give (1) [X]. The conclusion is right; the statement should mention the p = 0 step.
6. **(minor gap, filled)** N2 Section 6a, step 4: "after exchanging the two stages, a half of type D1". After the
   exchange the old row ending at 13 need not end at the new stage 12, and the D1 form of the stage-12 functional comes
   from N1 Lemma 4 (stated there as "necessary form only"). The fix (NOTES Section 2.5): in the new tableau,
   M_7(12) = Ann(U_7(12)) is a 2-dimensional subspace of <f'(0), f'(1), f''(1)>, so some row in R_7(12) with node 1 has a
   nonzero f''(1) coefficient, and the proof of E Section 6 works for any such functional.
7. **(wording)** N1 Lemma 1 writes "c_8 = x and m = 0"; with N1's stated convention (constant terms dropped) the
   s-coefficient of N_8 is x, not 0, because s N_7' contributes it. The series e^{xs} and all conclusions are right.

## 4. Comparison with LC (read after the check)

LC items 11, 14 and remark (i) agree with remarks 1, Section 2 and Q1e above. LC items 12, 13, 17-19 agree with Q6, Q1f,
Q1 and Q5. Differences: LC item 13 uses computer algebra (`facts*.py`) for (S) at non-gamma ends, here O16E's hand proof
is quoted; LC item 19 follows N1 Lemma 4, N2 Proposition 2 and E Section 6, here Q5 uses only own-end data (remark 6).
LC did not treat N3 Lemmas 1-2 or testA/testP; it found no error in the items above, and neither did this check.

## 5. Files

`NOTES.md` (derivations), `code/lib.py`, `code/c1_special.py`, `c1b_eta.py`, `c2_p4.py`, `c3_gb.py`, `c4_levels.py`,
`c4b_alpha_sub.py`, `c5_d4.py`, `c5b_lemma1.py`, `c6_misc.py`, `c7_testP.py`, `code/run_all.sh`; `logs/*.log`.
Rerun: `cd code && ./run_all.sh` (sympy, laptop, about 12 s in all).
