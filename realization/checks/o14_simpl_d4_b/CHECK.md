# Second check of the short d_4 = 4 route (order 14, 24 stages, linear problems)

Date: 2026-12-14. One independent checker (AI agent); not peer reviewed, not formalized. Route: `../o14_qi_A_a/NOTES.md`
Section 2.4-2.5 (CHECK.md row Q5, item 5). Everything was re-derived with own code before o14_qi_A_a's code was read.
Derivations: `NOTES.md`; programs `code/` (`./run_all.sh`, about 15 s); output `logs/`.
Labels: [P] argued by hand here; [X] exact computation over Q here (sympy); [Q] quoted (NOTES Section 0: N1 Section 2,
SP lemmas, README Section 1, z' <= 11 from Phase 1 at the opposite end, U_5(12) = 0; all checked twice).

## Verdicts

| step | statement | verdict | basis |
|---|---|---|---|
| 1 | d_4 = 4: Piv F_6 = {2..7, 9}, Piv F_7 = {2..10} (N1 Lemma 1), so z = 10 | **correct** | [P] + [X] `s1_lemma1`: stages 7, 8 (c_8 = c_7, th = -1), stage 9 of order 6 (second solution only at c in {0, x}: Jordan or (K0)), stage 9 of order 5 (N_9 = d_x + (1 - x/c_9) d_0, c_9 not 0 or x), stage 10 of order 7 (only c in {0, x}: (K0) or Jordan); special nodes found from gcds of minors |
| 2 | V = <Jq, (t-y)q>, q = t(t-1)(5t^2-5t+1), y = c_9 not 0, 1; (x_q)_9 != 0 | **correct** | [X] U_4(8) = <q>, N_7, N_8, N_9 kill Jq, (t-y)q; rank[q, Jq, tq] = 3 |
| 2' | dim(V+JV+tV) = 5 for y(y-1) != 0, so U_5 drops at stage 10 | **correct** | [X] gcd of 5x5 minors y(y-1); [P] dim U_6(10) = 4 |
| 3a | type A has v0 = Jq (v0 = (t-y)q impossible) | **correct** | [P] as in o14_qi_A_a 2.3: a_{11,10} = 0 in both subcases, then Ja in <b, tb, Jb> |
| 3b | A2 excluded: rank 4 for all w | **correct** | [X] gcd of 4x4 minors = 1 |
| 3c | A1 forces {c_12, c_13} = {0, 1} | **correct** | [X] unique solution (c_12 + c_13, c_12 c_13) = (1, 0); rank of Jv0, tJv0, J^2v0 is 3 |
| 3d | after exchanging 12, 13 if c_12 = 0: a row of R_7(12) with node 1 and nonzero f''(1) term exists | **correct** | [X] U_6+tU_6+JU_6 has dim 4, annihilator <f'(0), f'(1), f''(1)>; [P] M_7(12) kills K, K'(0) = 1 |
| 3e | E Section 6 for a general functional ga f''(1) + bt f'(1) + de f'(0), ga != 0 | **correct** | [P] steps (i)-(iii) re-derived; [X] the functional identities and p = 120(1-u), q = -60(1-u), t' = 13 - 12u; q != 0 as u = c_9 != 1 |
| **4a** | **type B: the block is stages 9..12, Z = 0 and A^2 = 0 = [C,A] there** | **correct** (answer to the supervisor's question) | [P] X_a, X_b (start at 10, invertible at 10, 11) give Z_{11,10} = Z_{12,10} = Z_{12,11} = 0; x_q (starts at 9, Z x_q = 0 because Piv F_6 = {2..7, 9}) gives Z_{10,9} = Z_{11,9} = Z_{12,9} = 0. Same block as in the gamma case, for the same reason; stage 9 is needed: the two-node case uses all four stages 9..12 |
| **4b** | **type B, two nodes: only (s, p) in {(2,1), (1,0)}, both excluded** | **correct** | [X] lex Groebner basis {s^2-2s+1-p, p(s-2), p(p-1)}; (2,1) has la = ka; (1,0): with mq the six polynomials have rank 5 for every s when p = 0. Second reason [P]: c_9 = y is la or ka, and both solutions need y in {0, 1} |
| **4c** | **type B, one node: "as in type A"** | **correct** | [P] change of basis on Q = 10..12 re-derived (a C-eigenbasis with zeta last that makes A strictly lower triangular always exists, since A_Q^2 = 0 = [C_Q, A_Q]); the new tableau is type A with v0 = Jq. [X] rank drops exactly at w in {0, 1}, so the change of basis is needed |
| 5 | o14_qi_A_a item 5 ("only la = ka = 1" omits the p = 0 step) | **correct as a wording remark** | [X] the rank condition alone allows {0, 1}. But N2 Section 3(b) states the p = 0 step and N5's `Dcheck.py` (header read, not run) computes it, so N2 6a / N5 7 are right by reference |

**Overall: the short route proving d_4 = 4 impossible is correct, given the quoted inputs. With o14_qi_A_a this is the
second check of the whole route, including the type-B part.** No mathematical error found.

## Remarks (all minor)

1. o14_qi_A_a Section 2.5 does not name the type-B block. It is 9..12 (row 4a); the draft wording "we argue on
   stages 9-12 as in the gamma case" is right. Suggested justification for the write-up: "x_q starts at stage 9 and
   Z x_q = 0 since Piv F_6 = {2..7, 9}; the columns of T_5(9) are invertible at 10, 11 in type B; so Z = 0 on 9..12."
2. The two-node case has a shorter exclusion than the p = 0 step: the nodes on 9..12 are la, ka, so y = c_9 is one of
   them, and the rank condition forces {la, ka} in {0, 1}, against y not in {0, 1} (row 4b).
3. The change of basis for one node is quoted in o14_qi_A_a from README Section 5; it is elementary and re-derived here
   (NOTES Section 4), so the write-up need not depend on README Section 5.
4. N1 Lemma 1 at stage 7 uses lem:two Step 1 with k = 4 (outside the range 5 <= k stated in SP); its proof is valid for
   k = 4 here (NOTES Section 0). With only three entries W_2..W_4, the argument for x != 0 needs the stage-7 equation
   at degree 1 as well ((2 - th) W_1 = 0 when x = 0); SP's "at most one of a_2..a_5" does not apply verbatim.
5. N1's "m = 0" at stage 8 (o14_qi_A_a remark 7): the value of r_8 on t is 12/x^3 times the scale here, nonzero; a
   notational point only.

## Files

`NOTES.md`, `CHECK.md`, `code/fl.py`, `code/s1_lemma1.py`, `code/s2_typeA.py`, `code/s3_typeB.py`, `code/run_all.sh`,
`logs/s1_lemma1.log`, `logs/s2_typeA.log`, `logs/s3_typeB.log`. No workstation jobs.
