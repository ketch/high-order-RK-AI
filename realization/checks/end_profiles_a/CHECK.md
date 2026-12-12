# Check A of `realization/end_profiles/NOTES.md` (d-sequences of both ends of the record methods)

Date: 2026-12-11. Independent checker A (an AI agent). I did not read `endprof.py` beyond its header and did not
reuse it; I did not read `../end_profiles_b/`. Not peer reviewed.
Labels: [N] numerical (high-precision floating point, rank from a gap in singular values); [X] exact; [P] short
argument written here; [Q] quoted from the project record.

**Notation.** A tableau (A, b, c), C = diag(c), 1 = vector of ones, h = bA - b(I-C) (zero iff D(1) holds).
Start end: E_k = span{w(A,C) 1 : |w| <= k}. Finish end: E'_k = span{w(A^T,C) b^T : |w| <= k} (the rows b w(A,C)),
which is the start end of the reflected method (A~, C~, eta~) = (P A^T P, P(I-C)P, P b^T), P = reversal of the
stages (`writeup/proof/short_proofs.tex`, eq. (reflection)); stage i of the original is stage i' = n+1-i of the
reflection. d_k = dim - (k+1). F_k (resp. hat-F_k) = the defect space, the columns (rows) of E_k (hat-E_k) whose
polynomial is 0. N(k) = least dim E_k of a system admissible at k (`../../growth_measure/NOTES.md`, Section 1).
The *order* h_m of a stage m of a system is defined in Lemma A there; d_k = #{m : h_m < k}.

## 1. Verdict: **holds with corrections**

- All d-sequences in the NOTES table for orders 17-32 are reproduced [N] by a method that keeps raw word vectors
  ((III) below) and, where the levels are reachable, by the singular values of the matrix of all word vectors
  ((II), k <= 9 or 10). The defect spaces computed directly from the simplifying-assumption defects (a third route,
  orders 20, 24, 28, 32, k <= 10) give the same numbers.
- **The main claim holds [N]:** the finish ends of the methods of orders 20-32 have d_8 = 11 and d_9 = 14, with gaps
  of at least 38 decades in the singular values (Section 3). The finish ends are admissible at k = 8 and 9
  (Section 5). So N(8) <= 20 and N(9) <= 24 [N].
- **Stronger form [N]:** the last 20 stages alone (24 stages for k = 9) of the methods of orders 20, 24, 28 and 32
  form a system with exactly 20 (24) stages that is admissible at 8 (9); with 19 (23) stages it is not (Section 6). So the bounds hold also with N(k) defined as a number of stages (`../../game_search/NOTES.md`,
  Section 0).
- **The low rank is structural (item 4).** For order 20 the finish orders of the stages are exactly the orders
  designed in `../../moderate/explicit20to22/NOTES.md` (E20), Sections 3-4, and the equal-node pairs are those of
  the exact opening of `../orders20_23_exact/` (Section 7). d_8 = 11 needs the opening with its two equal-node pairs,
  the node pattern w, p, w, p of the stages 12'-15', and equation (*) of E20 (the opening parameter at a root of a
  quintic). These are exact in the construction and in the exact 47-stage method (FINDINGS 146).
- Corrections 1-5 below concern an overstated conclusion, Observation 4, the conditions for admissibility at
  k = p/2, attribution, and the weakest entries of the table.

## 2. Corrections

1. **"With the proved bounds for tableau ends, the least dimension of a tableau end at k = 8 is 20" (Observation 1)
   is overstated.** The bounds d_8 >= 11 (`../../one_more/LEADS.md`, line 6, from `short_proofs.tex`) and d_9 >= 14
   (`../../growth9b/NOTES.md`, Theorem 1, p >= 18) are proved for tableaux **with the fewest stages** for their order
   (`short_proofs.tex`, Section "Generalized tableaux": "Fix p, and from now on let (A,C,eta,b) be a generalized
   tableau with the fewest possible stages"; growth9b: "Let a tableau of order p >= 18 have the fewest stages").
   At the finish end they need h = 0 (LEADS: "the same for dh_k if h = 0"; growth9b Section 6: with h != 0 the
   right-end bounds are different). The record methods are not known to have the fewest stages (order 20: 42 to 47).
   So what is established is: the ends of minimal tableaux (at the orders considered here) have dim >= 20 at k = 8 [Q], and an end
   of dimension 20 occurs in the (possibly non-minimal) record methods [N]. These are statements about different
   classes; the minimum over all tableau ends is not determined. The bounds are also not proved for all admissible
   systems (game_search Section 2 says so), so N(8) = 20 does not follow either (NOTES does not claim it).
   Also: the bound 14 at k = 9 is proved in `../../growth9b/` (checked twice); `../../growth12/count12.py` only
   reprints it. Cite growth9b.

2. **Observation 4 is wrong in its details.** From the NOTES table itself (my own values agree, Section 4):
   - the start end is worse already **from k = 4** at orders 9, 10, 20, 21 (d_4 = 4 against 3), and from k = 6 at
     orders 14, 27, 28;
   - the difference reaches **4**, not 2 (order 32 at k = 9 and k = 12-15; 3 at orders 20 and 28);
   - **order 18 is not an exception** (start 13, 17 against finish 12, 16 at k = 8, 9); only order 19 (and orders
     11-13) have equal ends throughout;
   - the ends are equal at order 22 for k = 10, at order 23 for k = 11 and at order 29 for k = 13, 14, and at
     **order 22, k = 11 the start end is better** (23 against 25).
   Suggested text: "The start ends are never better than the finish ends except at order 22, k = 11; from k = 7 on
   they are worse at most orders, by 1 to 4."

3. **Admissibility at k = p/2 of the finish end needs h = 0.** The NOTES cite lem:sep for k <= p/2 at both ends.
   lem:sep gives uniqueness of row polynomials only for 2k <= p-1. For even p and k = p/2 the finish end is covered
   by the reflection lemma (`short_proofs.tex`, lem:reflection), which needs D(1), i.e. h = 0. h = 0 holds in all
   files I ran: max|bA - b(I-C)| <= 5.3e-56 (orders 17-32; |b| up to 1.8e10), and on the last 25 stages of the
   methods of orders 20, 24, 28, 32 max|A~eta~ - C~eta~| <= 5e-70 [N]. So no number changes, but the reason should be
   stated. It concerns the last finish entry of every even order (for example k = 16 at order 32, the 53 in the
   comparison table) and k = 9 at order 18.

4. **Attribution.** The finish-end structure with d_8 = 11 was designed in E20, Section 3 ("So a combination of the
   rows of 13', 14', 15' has order 9 ..., and u_9 is in fact 8. This is d_8 = 11, the lower bound ..."), and the
   15-stage opening that carries it was verified exactly in `../orders20_23_exact/logs/exact_opening20.log` [X, Q].
   NOTES should cite both. What is new in NOTES is the comparison with the game search (20 < 21 at k = 8, 24 < 25 at
   k = 9) and the tables of both ends.

5. **The weakest entries of the table.** NOTES reports, for orders 31-32, a separation of at least 29 decades.
   With singular values the entries at the highest levels rest on directions of relative size 1e-31 to 1e-37:
   order 30, k = 15: start 45 (kept 8e-35, dropped 4.5e-60) and finish 44 (kept 2.3e-37, dropped 5.4e-52); order 31,
   k = 15, finish 44 (2.0e-31 against 3.5e-57); order 32, k = 16, finish 53 (1.7e-31 against 2.1e-58) [N, (III)].
   The values agree with NOTES, but they depend on the last 30-40 digits of 80- to 110-digit data, and a method
   that orthonormalizes the new directions at each level ((I) below) cannot decide them (it gives 50 and 43 at
   order 30 and 55 at order 32; Section 4). The comparison-table entries 44 (finish, k = 15), 45 (start, k = 15) and 53 (finish, k = 16) rest on
   them (44 and 45 also on order 31). None of this affects k <= 12.

## 3. The key numbers: finish ends, k = 8 and 9 [N]

d_8 = 11 and d_9 = 14 at every order 20-32, by all methods. Smallest kept and largest dropped singular value
(relative; (I): projected candidates; (II): all 511 / 1023 words):

| p | k = 8, (I) | k = 9, (I) | k = 8, (II) | k = 9, (II) |
|---|---|---|---|---|
| 20 | 0.073 / 6.7e-65 | 1.7e-5 / 2.7e-63 | 1.4e-7 / 1.2e-65 | 1.7e-8 / 3.1e-65 |
| 21 | 0.15 / 6.6e-66 | 3.0e-7 / 2.4e-64 | 2.9e-9 / 9.2e-70 | 2.2e-9 / 3.9e-69 |
| 22 | 0.3 / 1.5e-74 | 2.3e-6 / 1.4e-74 | 2.2e-7 / 2.1e-75 | 2.2e-8 / 1.2e-74 |
| 23 | 0.11 / 1.1e-56 | 1.4e-6 / 2.3e-56 | 6.1e-9 / 2.2e-59 | 2.2e-9 / 6.1e-59 |
| 24 | 0.045 / 1.8e-64 | 1.1e-5 / 3.7e-63 | 3.5e-8 / 2.4e-65 | 5.3e-9 / 4.8e-65 |
| 25 | 0.12 / 2.2e-49 | 2.3e-6 / 6.6e-49 | 7.0e-7 / 1.5e-52 | 2.2e-7 / 7.1e-52 |
| 26 | 0.11 / 1.1e-51 | 7.5e-8 / 5.4e-52 | 1.7e-7 / 1.0e-54 | 3.9e-8 / 1.2e-54 |
| 27 | 0.031 / 1.3e-57 | 1.4e-7 / 7.4e-57 | 8.9e-10 / 1.1e-59 | 1.1e-10 / 1.8e-59 |
| 28 | 0.0032 / 9.1e-69 | 3.8e-9 / 2.0e-67 | 4.9e-10 / 2.3e-68 | 7.0e-11 / 4.0e-68 |
| 29 | 0.022 / 3.1e-59 | 5.4e-12 / 5.9e-59 | 1.1e-11 / 3.1e-60 | 1.4e-12 / 4.6e-60 |
| 30 | 0.12 / 6.5e-49 | 3.2e-9 / 3.5e-48 | 1.7e-10 / 1.7e-50 | 1.6e-12 / 2.1e-50 |
| 31 | 0.038 / 5.1e-57 | 6.7e-9 / 5.8e-58 | 1.9e-9 / 3.2e-59 | 1.2e-10 / 1.6e-58 |
| 32 | 0.072 / 2.3e-50 | 1.7e-7 / 1.1e-51 | 1.7e-9 / 2.2e-54 | 2.3e-10 / 3.0e-54 |

The gap is at least 38 decades everywhere (smallest: order 30, k = 9: 1.6e-12 against 2.1e-50 in (II), 3.2e-9 against 3.5e-48 in (I)). The orders 18 and 19 give d_8 = 12, d_9 = 16 at the finish end, as in NOTES.

## 4. What I computed

Programs (all mine, mpmath 1.3 with the gmpy2 backend, 150 digits; Gram matrices in 300 digits), run on the
workstation (2 cores, at most 8 GB each; all runs together about 15 minutes):

- `endsvd.py` (I): E_k = E_(k-1) + A N + C N with N the new orthonormal directions of E_(k-1); the candidates are
  normalized and projected twice, and the rank is cut at the largest gap of the singular values (`mp.svd_r`) below
  1e-20 (kept values above 1e-45). (II), option KW: eigenvalues of the Gram matrix of all normalized word vectors of
  length <= k (k <= 9; k <= 10 at order 20). (III), option raw: SVD of the matrix of kept raw word vectors and their
  images under A and C (normalized columns, nothing projected or orthonormalized); the kept words are chosen greedily.
  The cut rule is printed in each log, together with the kept and dropped singular values at every k.
- `stageorders.py`: the defect spaces F_k = span{w mu_j 1}, mu_j 1 = A c^(j-1) - c^j/j, and hat-F_k =
  span{b muh_j w}, b muh_j = b C^(j-1) A - b(I - C^j)/j, built level by level (`short_proofs.tex`, Section 3), their
  dimensions (= d_k directly, without lem:sep), and the order of every stage at both ends from the pivots of the
  defect spaces (h_m < k iff m is a pivot of F_k; first nonzero entries at the start end, last nonzero entries at the
  finish end). Orders 20, 24, 28, 32, k <= 10.
- `truncsys.py`: the last m stages of the reflected method as a system; dim E_k and admissibility at k (rank of the
  word columns against rank of the columns stacked with their polynomials), all 511 / 1023 words.
- `summarize.py`: compares the logs with the NOTES table.

Results:

| method | orders | result |
|---|---|---|
| (I), all k <= p/2 | 17-32 | agrees with NOTES except order 30, k = 15 (start 50, finish 43) and order 32, finish k = 16 (55): no clear gap there, see correction 5 |
| (II), k <= 9 (10) | 18, 20-32 | agrees with NOTES at every k |
| (III), all k <= p/2 | 20, 24, 28, 30, 31, 32 | agrees with NOTES at every k, both ends |
| defect spaces | 20, 24, 28, 32, k <= 10 | dim F_k and dim hat-F_k agree with NOTES |
| zeroed weights, dead stages | 18, 20, 23, 24, 28, 30, 31, 32 | no change (Section 5) |

Why (I) fails at the top levels: once a level keeps a direction of relative size s (for example 3.5e-18 at order 30,
finish, k = 14), the orthonormalized direction carries an error of about (noise)/s, and the next level inherits it
(at k = 15 the spectrum has a value 1.1e-31 that (I) drops and (III) keeps as 2.3e-37 with the next at 5.4e-52).
(III) and (II) do not divide by small singular values.

Logs: `logs/p<p>.log` ((I), and (II) for 18, 20, 24, 28, 32), `logs/w<p>.log` ((II) for the other orders),
`logs/r<p>.log` ((III)), `logs/p<p>_zd.log` (zeroed weights), `logs/p<p>_show*.log` (full spectra of (I) at the
top levels, at 150 and 250 digits: identical, so the arithmetic is not the limit), `logs/so<p>.log` (stage orders),
`logs/trunc_laptop.log`, `logs/summary.txt`. Run scripts: `run/q*.sh`.

## 5. Hypotheses (item 3) [Q]+[P]

- **Which end.** The project's N(k) and lower bounds are about "ends": growth_measure Section 1, "Every end of a tableau
  of order p >= 2k+1 (and, with the conventions of PROOF.md, 2k <= p) is admissible at k"; growth9b and growth12 state
  their bounds "at every end". An end is the first block of stages or, after reflection, the last block
  (REVIEW.md, notation). So both sides count, and the finish end is the start end of the reflected method.
- **Admissibility.** Start end at k: 2k <= p by lem:sep (no condition on h). Finish end: 2k <= p-1 by lem:sep (row
  polynomials), and 2k <= p if h = 0 by lem:reflection. [P] In growth_measure's sense the reflected system is
  admissible at k under the same conditions: a relation among the words w(A~,C~)eta~ is, after transposing and
  reversing, a relation among rows b w(A, I-C), whose row polynomial is then 0 by lem:sep, and the row polynomial of
  b w(A, I-C) is w(J,t)1 at 1-t (the correspondence in the proof of lem:reflection; it does not use D(1)). For
  k = 8, 9 and p >= 20 both conditions hold without h. Verified numerically by `truncsys.py` (Section 6).
- **The lower bounds 11 and 14 at these orders.** They hold for both ends of tableaux of order p >= 18 with the fewest
  stages, at the finish end when h = 0 (correction 1). They are about minimal tableaux, not about these methods.
- **Dead and near-zero stages (item 2) [N].** The files carry 17 (order 20) to 44 (order 32) weights of size
  1e-80 to 1e-229 next to max|b| = 1e3 to 2e10 (for example b_2..b_19 of `s20_47_a` except b_14; order 30: 32
  weights). With all weights below 1e-50 max|b| set to 0, no stage becomes dead (every stage reaches a nonzero weight
  through nonzero entries of A; `s20_47_a`, `erk24_65_a`, `erk28_88_a` have no entries below 1e-50, `erk32_118_a`
  five, `s39_p18_first` 117, and zeroing them too leaves no dead stage), and **every d_k at both ends is unchanged**
  (orders 18, 20, 23, 24, 28, 30, 31, 32). At the finish end such a weight contributes components of relative size
  1e-91 or less, far below the cut. At the start end the stages count fully because they are not dead. So no stage
  needs to be removed, and the NOTES statement "No stage was dead" holds.

## 6. The ends as systems with few stages [N]

`truncsys.py` on the last m stages (reflected stages 1'..m'), all words of length <= k:

| method | m = 19, k = 8 | 20, 8 | 21, 8 | 23, 9 | 24, 9 | 25, 9 |
|---|---|---|---|---|---|---|
| `s20_47_a` (order 20) | 19, no | **20, yes** | 20, yes | 23, no | **24, yes** | 24, yes |
| `erk24_65_a` | 19, no | **20, yes** | 20, yes | 23, no | **24, yes** | 24, yes |
| `erk28_88_a` | 19, no | **20, yes** | 20, yes | 23, no | **24, yes** | 24, yes |
| `erk32_118_a` | 19, no | **20, yes** | 20, yes | 23, no | **24, yes** | 24, yes |

(entries: dim E_k, admissible at k). The stacked matrix [V; P] has rank 20 (24) in all cases, with s_20 (s_24)
>= 7.3e-12 against the next <= 8e-71. The smallest singular value of V alone is 1.9e-13 to 4.3e-25 (order 32: weights
of relative size 1e-16 among the last stages); there is nothing below it, so V has full rank m for m <= 20 (24).
A first version of `truncsys.py` could not keep all values and cut the order-32 spectra at 4e-25; corrected (a
sentinel at the noise level is appended). So the second part of the order-20 design before its chain (20 stages: E20's 1'..20') is
by itself a system with 20 stages admissible at 8, and with four chain stages a system with 24 stages admissible at 9.

[P, given the quoted construction] For the exact 47-stage method of FINDINGS 146 the same holds over the reals if its
stages 16'-20' have the designed orders 8, 9, 9, 9, 9 and the rows of order >= 8 at 1', 13'-20' have independent
functionals: the 15-stage opening is exact with rows of orders up to 8 and 9 verified on all 1023 words
(`../orders20_23_exact/logs/exact_opening20.log` [X, Q]); 16'-20' are built by the construction checked in
`../orders16_21_exact/CHECK.md` and `../orders20_23_exact/CHECK.md`, Section 3 ("stages 16' to 20'"), which I did not
recheck; independence is an open condition and holds here with margin (s_20 = 1.7e-5 at order 20). I did not
redo this for the exact method, so N(8) <= 20 stays [N] here; it is a candidate for [X] via that method.

## 7. Item 4: where d_8 = 11 comes from (order 20, `s20_47_a`) [N]+[Q]

Finish orders of the last 20 stages (`logs/so20.log`; the first 27 stages all have finish order >= 10, the chain is
23-27), with E20's labels:

| stage | 47 | 46 | 45 | 44 | 43 | 42 | 41 | 40 | 39 | 38 | 37 | 36 | 35 | 34 | 33 | 32 | 31 | 30 | 29 | 28 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| E20 | 1' | 2' | 3' | 4' | 5' | 6' | 7' | 8' | 9' | 10' | 11' | 12' | 13' | 14' | 15' | 16' | 17' | 18' | 19' | 20' |
| finish order | >=10 | 1 | 2 | 3 | 4 | 4 | 5 | 5 | 6 | 6 | 7 | 7 | 8 | 8 | 9 | 8 | 9 | 9 | 9 | 9 |
| equal node | | | | 43 | 44 | 41 | 42 | | | | | 34 | 33 | 36 | 35 | 30 | | 32 | | |

So d_8 = #{stages of finish order < 8} = #{2', ..., 12'} = 11, and d_9 = 11 + #{13', 14', 16'} = 14.
The equal-node pairs (|c_i - c_j| < 1e-40) are (43, 44) and (41, 42) in the opening, (34, 36) and (33, 35) in 12'-15'
(node pattern w, p, w, p), and (30, 32) (18' has the node of 16', E20 Section 4). The exact opening has exactly the
pairs (5,4), (7,6), (14,12), (15,13) in reflected numbering, i.e. the same four [X, Q]. The same pattern (two pairs
in the opening, finish orders 7, 7, 8, 8, 9, 8, 9, ... from 11' on, two equal-node pairs among 12'-15') occurs at
orders 24, 28 and 32 (`logs/so24.log`, `so28.log`, `so32.log`); the node pattern of 12'-15' is w, p, w, p at orders 20
and 32 and w, p, p, w at orders 24 and 28 (both allowed by E20, Section 3).

Compared with the best play of the game search (stages of order 1, 2, ...: 1, 1, 1, 2, 2, 2, 3, 3, 3), the end has
only **two** stages of order 7 (11', 12'). What makes this possible (E20, Sections 2-3, quoted, not rederived):
13' reaches order 8 with a fresh node p; 14' reaches order 8 only with the node of 12' (w) and one condition (A(q) = 0);
15' reaches order 8 with the node of 13' (p) only if a second condition holds, equation (*), which fixes the
opening parameter k at a root of 216k^5 - 738k^4 + 723k^3 + 72k^2 - 346k + 48 (k = 0.1493 for the opening used);
(*) also gives the free row of order 9 at 15', which is what gives d_9 = 14 rather than 15. Without (*), 15' cannot have order 8 with either
node (E20, Section 2), so with the other stages unchanged d_8 would be 12 [P, from E20's statements]. So the dependencies that give d_8 = 11 come from: the opening (two equal-node pairs,
d_4 = 3), the two equal-node pairs among 12'-15', and the quintic relation. No simplifying assumption beyond D(1) is
involved (the defects b muh_j, j = 2..10, have relative sizes 0.39-0.88; D(1) holds, 1.5e-73). The second part
has exact zero entries of A: a_(28,27), a_(31,30), a_(32,31), a_(34,33), a_(35,34), a_(36,33), a_(36,35), a_(38,37),
a_(40,39) (reflected: the entries of 21' at 20', 18' at 17', 17' at 16', 15' at 14', 14' at 13', 15' at 12', 13' at
12', 11' at 10', 9' at 8'), and columns 2-4 (seed stages) are zero below row 13. In Lemma A of growth_measure the row of
A of a new stage is fixed by its row r and the predecessor row alpha = rA (and r_i = 0 at earlier stages with the
same node), so I read these zeros as consequences of the chosen rows and equal nodes, not as separate conditions;
I did not test them separately. All of these relations are exact in the construction, and in the exact method of FINDINGS 146 the opening
is exact ([X, Q]). So an exact method near the numerical one has the same d_8 and d_9, given the designed orders
of 16'-20' (Section 6).

Side remark (outside the scope): the header of `s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) says "node order wpwp False", but the stored stages have
the pattern w, p, w, p (c_36 = c_34, c_35 = c_33), as does the exact opening log. The meaning of the flag may differ.

## 8. The comparison table [N]+[Q]

- Lower bounds (row 1): k = 4..8 from LEADS (3, 5, 7, 9, 11), k = 9..16 from `../../growth12/logs/count12.log`
  ("least d_k, k = 9..24 (p = 48): [14, 17, 19, 22, 24, 27, 29, 32, ...]"): matches. They are for minimal tableaux
  (correction 1).
- Best plays (row 2): from game_search (8, 11, 14, 17, 21, 25, 29, 34, 39, 50, 61 stages at k = 4..12, 14, 16, minus
  k+1): matches, including the [M] labels; k = 7, 8 are over a cubic field [X].
- Least over finish ends (row 3), using only entries with 2k <= p: 3 5 7 9 11 14 18 22 26 31 37 44 53: matches
  (k = 15 and 16 rest on the weakest entries, correction 5; k = 16 only on order 32 at k = p/2, correction 3).
- Least over start ends (row 4): 3 5 7 9 12 15 19 23 27 32 38 45 55: matches.
- Observations 2 and 3: correct (k = 10-12: 18, 22, 26 equal to the best plays, 1, 3, 4 above the bounds 17, 19, 22;
  k = 14: 37 against 35; k = 16: 53 against 44).
