# Toward d_(k+2) >= d_k + 7: the increment pairs (3,3) and (2,4)

Date: 2026-12-10. One AI agent. Not checked, not peer reviewed, not formalized. Work in progress: this file is written as the work goes on. (Corrected 2026-12-11: the work is finished, and the file was checked twice, `../checks/growth13_a/` and `../checks/growth13_b/`, and committed in 856a901; FINDINGS 173.)

**Update 2026-12-11:** FUTURE_TASKS.md now notes the count quoted in Section 1 ("Already known before this file, and not noted in FUTURE_TASKS"; High item on stages per order). Section 3 was taken up in `../growth14/` (hypothesis H1, unchecked; FUTURE_TASKS.md, Medium).

Labels: [P] proved here (by hand, or by an exact count from proved statements); [Q] quoted from a checked file, not proved again;
[X] exact computation over Q or the integers; [M] modulo a prime; [N] numerical; [H] hypothesis.
[S2] = `../superlinear/step_two/NOTES.md`, [CS2] = `../checks/step_two/CHECK.md`, [G10], [G11], [G12] = `../growth10/`, `../growth11/`, `../growth12/NOTES.md`,
[CK10] = `../checks/growth10/CHECK.md`, [CK11] = `../checks/growth11a/CHECK.md`.

## 0. Notation

As in [G10], Section 1, and [G11], Section 1. d_k = dim F_k (columns of E_k with polynomial 0, at one end); g_k = d_(k+1) - d_k (the
*increment* at k). For fixed k: *alpha* = stage of order exactly k (g_k of them), *beta* = stage of order exactly k+1 (g_(k+1) of them),
*rho* = stage of order >= k+2. R_j(s), U_j(s), V_j, X(s), s_X, x = dim U_k(s), b = dim U_(k+1)(s) - x, kappa = b-1, J, t, Q_1 as in [G10].
"New", "old", "down" stages and exact blocks as in [S2], Section 1. N(g,h): the largest k for which the rules listed in Section 2 allow
g_k = g, g_(k+1) = h (the largest number of new stages; k new stages are needed when 2k <= p). All statements are for tableaux with the
fewest stages for their order, at both ends, over fields of characteristic 0, with 2(k+1) <= p, as in [G10], [G11].

## 1. Status

**What the target means.** "d_(k+2) >= d_k + 7 for k >= K0" excludes all pairs (g_k, g_(k+1)) with sum <= 6: (2,2), (2,3), (3,2), (2,4),
(3,3), (4,2) (growth >= 2 is lem:two). Excluding (3,3), (2,4) and (3,2) (together with (2,2), (2,3), which are done) gives an
average of at least 3.5 per degree from K0 on: in a sequence of increments, a 2 is then followed by at least 5 and a 3 by at least 4, so
grouping each 2 or 3 with its successor gives groups of sum >= 7 and length 2, and every other increment is >= 4.
The pair (4,2) need not be excluded for the asymptotic rate, but it must be for the literal statement d_(k+2) >= d_k + 7.
(Corrected after the checks: an earlier version said (3,2) need not be excluded either; the repeating increments 3, 2, 5 avoid
(2,2), (2,3), (2,4), (3,3) and average 10/3.)

**Already known before this file, and not noted in FUTURE_TASKS.** The count of [S2] (`count.py`; [CS2], `count_own.py`) gives N(2,4) = 23,
N(3,3) = 32, N(3,2) = 25, N(4,2) = 41 [Q]. So (2,4) is impossible for k >= 24 and (3,3) for k >= 33, and d_(k+2) >= d_k + 7 holds for
k >= 42, not only from k = 55 on (Theorem 1 of `../superlinear/PROOF.md`). These values are already used in `figures/lower_bounds.txt`.

**New here, Section 2 [P] (by an exact count from checked statements):** combining the checked lemmas of [S2], [G10], [G11], [G12] in one
count for all pairs gives

| pair (g,h) | (2,2) | (2,3) | (2,4) | (2,5) | (3,2) | (3,3) | (3,4) | (4,2) | (4,3) | (5,2) |
|---|---|---|---|---|---|---|---|---|---|---|
| N, [S2] with [CS2] | 13 | 18 | 23 | 28 | 25 | 32 | 39 | 41 | 50 | 61 |
| **N, all checked lemmas (count13.py)** | 8 (*) | 13 (*) | **18** | **23** | **21** | **28** | **35** | **36** | **46** | **55** |

(*) The proofs of [G12] (k = 8) and [G11], Section 5 (k = 13) exclude these values too, so (2,2) is impossible for k >= 8 and (2,3) for k >= 13.

Consequences [P]: **(2,4) is impossible for k >= 19, (3,3) for k >= 29, and d_(k+2) >= d_k + 7 for every k >= 37** (2(k+1) <= p).
The average of at least 3.5 per degree holds from degree 29 on.

**Stage bounds [X]** (`bounds13.py`, `logs/bounds13.log`; the stored table is not overwritten): better from order 48 on:
135, 140, 143, 147, 150, 154, 157, 161, 164 at orders 48 to 56 (before 134, 138, 141, 145, 148, 152, 155, 159, 163); then from order 66 on,
for example 258 at order 80 (before 252) and 349 at order 100 (before 340).

## 2. The count from checked lemmas

`count13.py` is the event model of [CS2] `count_own.py` (checked; every last stage of R_k is one event: alpha new/old, beta or rho
new/down/without effect), with these additional rules. Each is a statement proved and checked elsewhere; the point to check is that it
applies for every pair (g,h), not only for the pair of the file where it was proved.

| flag | rule | source | why it holds for every (g,h) |
|---|---|---|---|
| last | the last beta comes after the last alpha; no pivot of F_k after the last beta | [CK11] 2.2 | a statement about the last pivots of F_k, F_(k+1), F_(k+2) of a minimal tableau |
| m2 | X = 0, exactly two alpha and two beta used: at most 7 rows; a rho that is a down stage there needs at most 6 rows before it | [G10] Lemma 6, [CK10] 2.2 (Lemma 6') | the proofs use only the stages <= s (via (Q2), (Q3) = [G11] Lemma 1, (Q6)); later alpha or beta do not enter |
| m3 | X = 0, exactly two alpha and three beta used: at most 11 rows | [G11] Lemma 3 | the same: M (the last of the five) is a beta by [G11] Lemma 1 applied before M; the rest concerns stages <= s |
| l45 | b = 2 and no alpha after s: x(s) <= 4; if also no beta after s: x(s) <= 2 | [G10] Lemmas 4 (ii) (repaired in [CK10] 2.1), 5 | statements about the U-side at a state; the number of beta and of earlier alpha does not enter. "No beta and no alpha later" means F_(k+2) is exhausted, by "last" |
| fxi | if the first three rows (X = 0) are alpha, beta, rho, every later state with b = 1 has x = 0 | [G10] (Q3) and [S2] Lemma 2 | the rho row acts as f(xi), xi != 0, and stays in R_k; a nonzero U_k with b = 1 is t^dP_m ([S2] Lemma 2), which does not vanish at xi |
| abr | rows alpha, beta (X = 0); the next row, a rho, is not a down stage | [G12] Section 3, fact (b) | the three rows then act as I_0(c), I_1(c), I_2(c), independent on V_k for k >= 3; local |

From [S2], [CS2]: (a) R_k(s) = 0 before the first alpha; (b) the first last stage of R_(k+1) is a beta; (c) while X = 0 every row is new
(down stages and old alpha make X != 0); L1: an exact block has at most 2 kappa + 1 new stages, at most 2 kappa while X = 0; L2: with
kappa = 0 at most one new stage between alpha and down stages; L3: X = 0 and one beta: dim R_(k+1) <= 2; L4 (strong form of [CS2] =
[G11] Lemma 1): X = 0 and one alpha: at most 3 rows (k >= 6).

*Controls [X]:* without the new rules the table of `count_own.better` is reproduced for g = 2..5, h = 2..6. With the rules, N(2,2) = 8 is
the value of [CK10] `cases.py` (with the repaired Lemma 6) and N(2,3) = 13 that of [CK11] `cases11.py`; in both cases the worst sequence
is the one of the files (six rows for (2,2), eleven rows for (2,3); a down stage, then a plane).

*Worst sequences [X]* (A = alpha, B = beta, r = rho; + new, d down; [<=c] a cap from l45):
- (2,4), 18: `A+ B+ r+ A+ B+ r+ r+ B+ r+ r+ r+ B+ r+ r+ r+ r+ rd [<=2]`: eleven rows with three beta, the fourth beta and four rho
  (L1: 2 kappa = 4), so 16 rows with X = 0, then a down stage and Lemma 5.
- (3,3), 28: `A+ B+ r+ A+ B+ r+ r+ A+ r+ r+ r+ r+ r+ r+ B+ r+ r+ r+ r+ r+ r+ rd r+ r+ r+ r+ r+ rd [<=2]`: seven rows, then blocks of
  6, 6 (kappa = 3, X = 0), a down stage, 5 (kappa = 2, X != 0), a down stage and Lemma 5.
- (3,2), 21: `A+ B+ r+ A+ rd r+ r+ r+ A+ r+ r+ r+ r+ r+ B+ r+ r+ r+ r+ r+ rd [<=2]`.
- (4,2), 36: blocks of 2 kappa + 1 after an early down stage.

So the bottlenecks are: for (2,4) the number of rows with two alpha and four beta while X = 0 (L1 allows 16); for (3,3) and the pairs
with three or more alpha the rows with three alpha while X = 0, and the blocks with kappa >= 2 after X != 0, for which only L1 is known.

## 3. What remains (for the next agent)

Nothing in this section is proved.

1. **(2,4) below k = 19.** Prove a bound for the rows with two alpha and four beta while X = 0. The argument of [G11] Lemma 3 with
   M = the fourth beta (it is a beta, by [G11] Lemma 1 before M) gives dim R_k(s) = 6 + e0 + q with e0 <= 6 (from the eleven rows before
   M) and q <= 4 (dim K1 <= 2 + e0, A^2 = 0 on Q), so at most 16, which is what L1 allows. Excluding 16 (e0 = 6, q = 4) gives N(2,4) = 17;
   a bound of 13 rows together with "eleven rows with three beta cannot be followed by a rho down stage" (the analog of [CK10] Lemma 6')
   would give 15. The general step "q = 2 dim ker A on Q implies K1A in R_(k+1)(M-1)" of [G11] Lemma 3 holds here unchanged; what is
   missing is the structure of the eleven rows (the analog of (4.3) of [G10]).
   `count13.make(ALL, rows={(2,4): c})` gives N(2,4) for a row bound c: 17, 16, 15 for c = 15, 14, 13.
2. **(3,3) below k = 29, and (3,2), (4,2).** Two kinds of new lemmas would be needed: bounds for rows with three alpha while X = 0
   (only L1 of [S2] is known), and a bound for states with b = 3 and no alpha later (the analog of [G10] Lemmas 4 and 5; only L1 is
   known). `count13.make(ALL, rows=..., caps={(kappa, no beta later): bound})` computes N for hypothetical values; neither kind alone
   lowers N(3,3) much, both together do.
3. A check of Section 2 should confirm, for each flag of the table, that the quoted proof uses only stages <= s (or only the U-side at
   the state s), and rerun `count13.py` and `bounds13.py`.

## 4. Programs (laptop, one thread)

    python3 -B count13.py      (2 s)    logs/count13.log    table of N, controls, worst sequences
    python3 -B bounds13.py     (60 s)   logs/bounds13.log   stage bounds from N13; control: the stored table is reproduced with the old N
