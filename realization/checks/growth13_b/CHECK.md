# Check "b" (by recomputation) of `../../growth13/NOTES.md`

Date: 2026-12-10. One AI agent (checker b), independent of the author and of checker a (whose folder was not read). Not peer reviewed, not formalized.
Work in progress: this file is written as the check goes on.

Labels: [P] proved by hand; [X] exact computation (integers); [Q] quoted from a checked file, not proved again; [H] hypothesis.

## 0. Order of work

1. Read the NOTES (Sections 0-2) and the sources [S2], [CS2], [G10], [CK10], [G11], [CK11], [G12]. `count13.py`, `bounds13.py` and their logs were not read before step 2 was done.
2. Own programs: `count_b.py` (event model with the six rules), `bounds_b.py` (stage bounds).
3. Comparison with the author's programs and logs.

## 1. Own count of N(g,h) [X] (step 2; done before reading `count13.py`)

`count_b.py` is written from my reading of the event model of [S2]/[CS2] and of the six rules as stated in NOTES Section 2 (state: X, kappa,
alpha and beta left, rows and dim R_(k+1) while X = 0, new stages in the present exact block and since the last free/down stage, the
kinds of the first rows, a flag for fxi). Caps (l45, fxi) are applied as "at most c more new stages after this state".

- Base model, no new rules: equal to `count_own.better` for g = 2..5, h = 2..6 (`logs/count_b.log`). Also equal with L4 in the strong form,
  and when only sequences that use all g alpha and h beta are counted.
- All six rules (`logs/run1.log`): N(2,2) = 8, N(2,3) = 13, N(2,4) = 18, N(2,5) = 23, N(3,2) = 21, N(3,3) = 28, N(3,4) = 35, N(4,2) = 36,
  N(4,3) = 46, N(5,2) = 55. **All ten values of the NOTES are reproduced**, in the four variants (L4 notes/strong; complete sequences or not).
- The worst sequences printed in the NOTES for (2,4), (3,3), (3,2) are legal in my model and reach the claimed values (`run3.py`, `logs/run3.log`).
- Sensitivity (`run2.py`, `logs/run2.log`), N for (2,2), (2,3), (2,4), (2,5), (3,2), (3,3), (3,4), (4,2), (4,3), (5,2):

| rules | values |
|---|---|
| all six | 8, 13, 18, 23, 21, 28, 35, 36, 46, 55 |
| without abr | the same (abr is never binding) |
| without fxi | 9, 13, 18, 23, 22, 28, 35, 37, 46, 56 |
| without l45 | 12, 16, 20, 25, 23, 30, 37, 38, 48, 57 |
| without last | 8, 13, 18, 23, 21, 28, 35, 37, 46, 57 |
| without m2 | 11, 13, 18, 23, 21, 30, 37, 36, 48, 55 |
| without m3 | 8, 14, 19, 24, 21, 28, 35, 36, 46, 55 |
| base (none) | 13, 18, 23, 28, 25, 32, 39, 41, 50, 61 |

  So every rule except abr lowers some N; abr can be dropped without change.
- Table of N for all g, h >= 2 with g+h <= 12 (base / six rules) in `logs/run2.log`; used for the stage bounds below.

## 2. Own stage bounds [X] (step 2; done before reading `bounds13.py`)

`bounds_b.py`: rules as listed in `../growth12a/bounds12.py` and `../../growth12/count12.py` (d_5 >= 5, 7 for rows without an end column at
odd p; growth >= 2; d_9 >= 14; d_10 >= 17 for p >= 20; pairs need k <= N(g,h) and k+1 <= D^2+3D+1; no (2,2) for k >= 8, no (2,3) for k >= 13),
exact minimization (all reachable (d_k, growth) kept up to degree 10, then the least d per last growth). N from `count_b.py` for g+h <= 12,
larger pairs allowed. Order 18: 36 from its separate proof, as in the stored table. `logs/bounds_b.log`.

- *Control:* with the base N (= `count_own.better`) `figures/lower_bounds.txt` is reproduced at every order 18 to 100.
- *With the six rules:* the bound changes exactly at orders 48-56 and 66-100:
  135, 140, 143, 147, 150, 154, 157, 161, 164 at orders 48-56 (before 134, 138, 141, 145, 148, 152, 155, 159, 163);
  200, 205, 208, 212, 216, 221, 224, 228, 232, 237, 240, 244, 249, 255, 258 at orders 66-80; ...; 340, 345, 349 at orders 98-100.
  **This agrees with every number stated in the NOTES** (48-56, "from order 66 on", 258 at 80, 349 at 100). Orders 57-65 do not change.
- Unchanged if N is used only for g+h <= 11, and if the largest growth considered is 12 or 20 instead of 16.
- The consequences in the NOTES' Status follow from the table of N: the pairs with g+h <= 6 have N <= 36 (largest: N(4,2) = 36), so with
  growth >= 2 (lem:two) d_(k+2) >= d_k + 7 for k >= 37 (2(k+1) <= p); (2,4) is excluded for k >= 19 and (3,3) for k >= 29. With the base N
  the largest is N(4,2) = 41, hence k >= 42, as the NOTES say.

## 3. Comparison with the author's programs and logs (step 3)

`count13.py` and `bounds13.py` were read only after Sections 1 and 2. Both were rerun; their output is identical to the stored logs
(`logs/compare_author.log`).

- **Model.** `count13.py` encodes the same rules as `count_b.py`, with two harmless differences of form: "last" forbids the last beta while an
  alpha is left (mine forbids an alpha when no beta is left; the same for sequences that use all events, and both give the same N), and L4 is
  the strong form (mine: both forms, same N). fxi, abr and the Lemma 6' part of m2 are tested on the same states as in my code.
- **Values.** No disagreement: all ten N values, the controls N(2,2) = 8 and N(2,3) = 13, the base table, and the 44 orders (48-56, 66-100)
  with a changed stage bound, with the old and the new value at each, are the same in both (`logs/compare_author.log`).
- **Section 3 of the NOTES, item 1** (not a claim): N(2,4) = 17, 16, 15 for a row bound c = 15, 14, 13 for two alpha and four beta while
  X = 0 is reproduced (`run4.py`, `logs/run4.log`).

Disagreements in the text (none changes a number):
1. *`count13.py`, docstring and log label.* "with 'last','m2','l45' N(2,2) = 8" is false: with these three rules N(2,2) = 9 (both
   programs); 8 needs fxi as well. The code passes fxi, so the printed value 8 is right but the label "control: last, m2, l45" is wrong.
2. *NOTES Section 2, Controls.* "in both cases the worst sequence is the one of the files (seven or eleven rows, a down stage, then a plane)":
   for N(2,2) = 8 the sequence of `../growth10/logs/cases.log` (with Lemma 6') has **six** rows, a rho down stage, then a plane; seven rows
   followed by a down stage is exactly what Lemma 6' (rule m2) excludes. `count13.log` prints yet another worst sequence,
   `A+ B+ r+ A+ rd [<=4]`. For (2,3) the statement is right.
3. *NOTES Section 1, the remark on the average 3.5.* "Excluding only (3,3) and (2,4) (together with (2,2), (2,3)) ... a 3 [is] followed by at
   least 4" is false: (3,2) must be excluded too. The periodic increments 3, 2, 5, 3, 2, 5, ... contain only the pairs (3,2), (2,5), (5,3),
   avoid (2,2), (2,3), (2,4), (3,3), and have average 10/3 < 3.5 (`logs/run4.log`). So "(3,2) need not be excluded for the asymptotic rate" is
   wrong as stated. The consequence actually claimed, "average >= 3.5 per degree from degree 29 on", is still true, because N(3,2) = 21 < 29
   also excludes (3,2) there (then a 2 is followed by >= 5 and a 3 by >= 4, and the grouping argument works, up to one boundary increment).

## 4. Does each rule hold for every pair (g,h)? [P] for my reading; sources [Q]

For each rule: the hypotheses the source proof uses, and whether the model applies it only where they hold. Common to all: tableau with the
fewest stages, characteristic 0, both ends (types I-III), 2(k+1) <= p; X(s) = 0 means no nonzero row of R_k(s) acts as 0 on V_k.

| rule | source | hypotheses used by the source proof | applied in the model | verdict |
|---|---|---|---|---|
| last | [CK11] 2.2 (= the argument of `../../growth/PROOF.md`, lemma after (F1)) | F_j F_(j+1)-stable under A and C; (F1) for j <= p-1 (minimal tableau) | an alpha must be followed by a beta | **covers every (g,h)**. Rederived: if tau is the last pivot of F_j and y in F_j starts at tau, Ay and (C-c_tau)y lie in F_(j+1), vanish on 1..tau and are not both 0, so F_(j+1) has a pivot > tau. Hence the last pivot of F_(k+1) is an alpha, that of F_(k+2) a beta. No count of alpha or beta enters |
| m2 (7 rows) | [G10] Lemma 6 | X(s) = 0; exactly two alpha and two beta <= s (so every last stage of R_(k+1) in (M,s] is a rho, and Q = R_(k+1)(s)/G = R_(k+2)(s)/R_(k+2)(M)); (Q2) = [S2] Lemma 3 (any number of alpha); (Q3) at M-1 if M is an alpha (only two beta before M, so even the original [S2] Lemma 4 suffices; the strong form holds for every h); (Q6), injectivity of A, (N), (F2); k >= 5 | X = 0, exactly 2 alpha and 2 beta used, at any g, h | **covers every (g,h)**: the proof is about the prefix <= s; later stages do not enter |
| m2 (rho down: <= 6 rows before) | [CK10] 2.2, Lemma 6' | s a rho, X(s-1) = 0 (X(s) arbitrary), both alpha and both beta before s; (Q6) and injectivity of A on R_(k+2)(s) are rederived from X(s-1) = 0; the form (4.3) | rho down with X = 0 before it and 2 alpha, 2 beta used | **covers every (g,h)**, same reason |
| m3 | [G11] Lemma 3 | k >= 6; X(s) = 0; exactly two alpha and three beta <= s; [G11] Lemma 1 (one alpha: <= 3 rows, any h) to make M a beta; [G10] Lemma 6 and [G11] Lemma 2 (form (4.3)) for the seven rows before M; all last stages of R_(k+1) in (M,s] are rho | X = 0, exactly 2 alpha and 3 beta used | **covers every (g,h)**: prefix statement |
| l45, x <= 4 | [G10] Lemma 4 (ii), repaired in [CK10] 2.1 | b(s) = 2; no alpha after s; Lemmas 1-3 of [G10] (spaces of polynomials with b = 2), (Q4) = [S2] Lemma 2, (Q5) (blocks without alpha and down stages; beta stages allowed); x = 0 at the end (2k <= p) | kappa = 1 and no alpha left: <= 4 more new stages | **covers every (g,h)**: neither the number of beta nor that of earlier alpha enters ([CK11] says the same for the number of beta) |
| l45, x <= 2 | [G10] Lemma 5 | b(s) = 2; F_(k+2) exhausted at s (used for Zy = 0 for the columns of U_k(s), and for "no alpha, no down stage while W is not killed"); [G9] Lemma 1 | kappa = 1, no alpha and no beta left | **covers every (g,h)**: by "last", "no beta left" is equivalent to "F_(k+2) exhausted" (the last pivot of F_(k+2) is the last beta) |
| fxi | [G10] (Q3) = [S2] Lemma 4 case (a); [S2] Lemma 2 | k >= 5; X = 0 at the third row; rows alpha, beta, rho in this order (one free stage; the rho row in R_(k+2)). Rederived: s1A = r1, s1D = xi s1 + theta r1, s2A = s1, (3) gives s2D = xi s2 + (theta+1)s1, and equal nodes give theta+1 = 0, so s2 acts as f -> f(xi), xi != 0 (else s1 acts as 0). Later: rho stays in R_k, and kappa = 0 with U_k != 0 gives U_k = t^dP_m, which contains t^d, not killed at xi != 0 | first three rows A+, B+, r+; then every state with kappa = 0 allows no more new stage | **covers every (g,h)** |
| abr | [G12] Section 3, fact (b) | X(s-1) = 0, s a rho, R_k(s-1) = <alpha row, beta row>; (Q6) and injectivity of A at s from X(s-1) = 0 ([CK10] 2.2); (D)/(N); I_0(c), I_1(c), I_2(c) independent on V_k (k >= 3). Rederived: rho A = s1, rho C = c rho + theta s1, (Q6) gives s1C = c s1 + (theta-1)s1A, (N) at la(s1) gives theta = 0; c = 0 would make s1 act as 0 | rows A+, B+, then a rho is not a down stage | **covers every (g,h)**; k = 8 in [G12] is used only for the independence, which holds for k >= 3. (abr never changes an N value.) |

The k-ranges (k >= 3, 5, 6) are below every N value (>= 8), so a bound "k <= N" is valid for all k at which the rules hold.

The status of the sources: m2 (Lemma 6), m3, l45, abr are in files checked twice; the repair of Lemma 4 (ii) ([CK10] 2.1) has a second,
separate proof (ChatGPT check of [G10]); Lemma 6' ([CK10] 2.2) was read by one more agent (header of [G10]); "last" ([CK11] 2.2) was
stated by one checker and is also used in `../growth12a/CHECK.md`, 2.4; I rederived it above.

## 5. Verdict

- **All numbers of the NOTES are confirmed** by my own programs: the ten values N(g,h) (8, 13, 18, 23, 21, 28, 35, 36, 46, 55), the
  consequences d_(k+2) >= d_k + 7 for k >= 37, (2,4) impossible for k >= 19, (3,3) for k >= 29, and all stage bounds (135 at order 48, ...,
  164 at 56, then changes at every order 66-100, 258 at 80, 349 at 100). With the base N the stored table is reproduced.
- **Each of the six rules covers every pair (g,h)** in the way the model uses it (Section 4). abr is never binding; the other five each lower
  some N.
- **No error that affects a result.** Three errors in the text (Section 3): the control label in `count13.py`; "seven rows" for the worst
  sequence of (2,2) (it is six); the remark that (3,2) need not be excluded for an average of 3.5 (it must; the claim "from degree 29 on"
  is unaffected).
- **Commit:** the folder `growth13/` can be committed with three corrections: (1) in `count13.py`, label the control "last, m2, l45, fxi"
  (and correct the docstring); (2) in NOTES Section 2, "seven or eleven rows" -> "six (for (2,2)) or eleven rows"; (3) in NOTES Section 1,
  replace "Excluding only (3,3) and (2,4) ... The pairs (3,2) and (4,2) need not be excluded" by a statement that excludes (3,2) as well
  (e.g.: excluding (2,2), (2,3), (2,4), (3,2), (3,3) gives the average 3.5; only (4,2) need not be excluded). None of these changes a number.

## 6. Files (laptop, one process, each under 1 minute)

    python3 -B count_b.py      logs/count_b.log      own model; control against count_own.better
    python3 -B run1.py         logs/run1.log         the ten N values with all six rules, four variants
    python3 -B run2.py         logs/run2.log         N for g+h <= 12, sensitivity to each rule, worst sequences (31 s)
    python3 -B run3.py         logs/run3.log         the NOTES' worst sequences replayed in my model
    python3 -B run4.py         logs/run4.log         hypothetical row bounds for (2,4); the sequence 3, 2, 5 repeated
    python3 -B bounds_b.py     logs/bounds_b.log     stage bounds, orders 18-100 (53 s)
                               logs/compare_author.log   reruns of count13.py, bounds13.py and comparison

Not done: no new proof of the quoted lemmas beyond the rederivations in Section 4 (fxi, abr, last); the proofs of [G10] Lemmas 4-6,
[CK10] Lemma 6' and [G11] Lemma 3 were read for their hypotheses, not proved again. `../growth13_a/` was not read.
