# Check of `../../dirk/lower3/NOTES.md` from its statements: no growth 2, 2 from degree 11 on (DIRK, type O)

Date: 2026-12-09. One AI agent that did not write the notes. Not peer reviewed, not formalized.

## Verdict

- **Theorem 1 is correct**, given the quoted results. No counterexample to any lemma was found.
- **One gap, in Lemma 6, closed here (Section 2.1).** For e0 = 1 the notes use rho D = xi rho+th g, g = rho A. This is justified if only one b-stage comes before rho. For the order a, b, b, c, a it is false in general. A short dimension count shows that the case does not matter: if the last of the four special stages is an a-stage, there are at most 7 rows. The repair is mine and was checked by nobody else.
- **The table of stage bounds is correct** for all orders 18 to 100: 51, 55, 57, 60, 63, 66, 69, 72 at orders 26 to 33, 93 at 40, 125 at 50, 321 at 100.
- **One remark in the notes needs a qualification:** "x = 5 does not occur" in Lemma 4 holds only with a condition that the proof does not use (Section 2.2). Without it x = 5 occurs.

How independent this is: I read the statements first, derived the list of cases (largest k: 10) and wrote the programs `spaces.cpp`, `onea.cpp`, `rows.cpp` before I read the proofs of Lemmas 3 to 6. `eight.cpp`, `example8.py` and the repair in 2.1 came after reading. The proofs of Lemmas 1 and 2 stand directly below their statements, so I saw them at once. Before reading I had own proofs of Lemma 3 (i), of the case table, and of parts of Lemma 6 (r <= 8 if the last special stage is a b-stage). For Lemmas 3 (ii), (iii), 4, 5 I had searches but no proof of my own; I checked the proofs in the notes line by line.

Labels: [P] proved or rederived by hand; [X] exact; [M] modulo a prime; [N] numerical (not used here); [Q] quoted, not proved again.
[D] = `../../dirk/lower/NOTES.md`; [L2] = `../../dirk/lower2/NOTES.md`; [L2b] = `../dirk_lower2b/CHECK.md`; [G9], [G10] = `../../growth9/`, `../../growth10/NOTES.md`; [C10], [C11] = `../growth10/CHECK.md`, `../growth11a/CHECK.md`.

Notation as in the notes. T_k: polynomials of degree <= k that vanish at 0. V_j(s): rows on the relevant stages <= s orthogonal to F_j. W = U_k(s), W1 = U_(k+1)(s): polynomials killed by V_k(s), V_(k+1)(s). x = dim W, b = dim W1-x. a-, b-, c-stage: order k, k+1, >= k+2. X = 0: no nonzero row of V_k(s) acts as 0. J: integral from 0; Q_1(W) = W+tW+JW. (N): if u ends at a stage with node c, u(D-c) is 0 at all stages with node c.

## 1. Statement by statement

| statement | verdict | how |
|---|---|---|
| Lemma 1 (new c-stages are explicit) | correct | [P]; [M] in `onea.cpp`, where the diagonal entries of c-stages are free, only explicit ones occur |
| Lemma 2 | correct | [P] |
| (G1) to (G4) with implicit stages in between | correct | [P] for (G3) (orders at 0 and diagonalizability only) and for the use of the others; the statements themselves [Q] from [G10], [C10] |
| Lemma 3 (i) | correct, also for b = 1 (used in the table) | [P] own proof |
| Lemma 3 (ii), (iii) | correct | [P] line by line, also the exceptional space <t^(e-1)+ka t^(f-1), t^e, t^f>; [M] exhaustive, 3.1 |
| Lemma 4, one b-stage: x <= 5 | correct | [P] line by line; [M] exhaustive, 3.1. The order 0, 0, 0 of nodes is not mentioned in Step 1; it is impossible because t would map W_j, of dimension 6, into a space of dimension 5 |
| Lemma 4, two b-stages: x <= 9 | correct | [P] 3+1+5; [M] only up to degree 7, where x is at most 6 in any case |
| Lemma 5 | correct | [P] line by line; [M] exhaustive, 3.2 |
| Lemma 6, r <= 8 | **result correct; gap for the order a, b, b, c, a, closed in 2.1** | [P]; [M] 3.3; 8 is attained by rows [X] |
| Lemma 6, not (r = 8, x = 3, then down) | correct, with 2.1 | [P] line by line, including (6.1) |
| (P1), (P2), form of the plane U | correct for DIRK methods | [P] rederived: they concern only U. For the form: f_X and psi on U force the case "c = x in the second step" of [G9], Lemma 3, and no monomial is in U |
| Section 7, list of cases | complete, k <= 10 | [P] derived before reading; [X] `cases_bounds.py` |
| Section 8, stage bounds | confirmed at all 83 orders 18 to 100 | [X] `cases_bounds.py` |
| values quoted for "k >= 10, 9, 8 in place of 11" | confirmed | [X] |
| range k+2 <= p/2 | sufficient | [P]: 2(k+1) <= p is needed, and growth >= 2 at k and k+1 |
| Section 9 (open questions) | not checked | except x <= 4, see 2.2 |

**The typical errors of this series.**
- *Spaces spanned by monomials:* Step 1 of Lemma 4 uses the repaired form of [C10], 2.1, in its range (states of dimension >= 3). Correct.
- *Row of a down stage:* no row of a down stage is used. After s_X only W and W1 are used.
- *Identities of functionals used for rows:* (Z) is used only for rows of V_(k+2)(s) with X = 0. Lemma 5, case 1b, uses wDA = wAD+wA^2 for rows of V_(k+1); this is correct there, because Z is independent on T_(k-1).
- *rA ends earlier than r:* used only for c-stages with X = 0. On Q in Lemma 6 A is strictly triangular for this reason.
- *Index ranges:* (P2) is applied three times to ph_i; the independence of I_2(X), ..., I_(N+2)(X) on t^d, ..., t^(D'-1), which is needed, holds (N+1 functionals, N+1 points) [P].

## 2. Gap, repair, remark

### 2.1 Lemma 6, e0 = 1, when both b-stages come before rho [P]

*The gap.* M is the last of the four special stages, G = V_(k+1)(M), Y2 = V_(k+2)(M), e0 = dim Y2, q the number of c-stages after M, Q = V_(k+1)(s)/G, K1 = {f in V_(k+2)(s): fA in G}. The notes write for e0 = 1: "Y2 = <rho>, rho A = g, rho D = xi rho+th g".
If one b-stage comes before rho, the rows of V_(k+1) that end before rho are the multiples of g, and this is true. For the order a, b, b, c, a there are two such rows, and rho D-xi rho need not be a multiple of rho A.
In the systems of functionals a, b, b, c found by `onea.cpp` (P = 13, k = 9) it is not a multiple in 66792 of 73898 cases. The formula is used for "q = 4 is impossible" and, through fD = xi f, for the exclusion of (r, x) = (8, 3).

***Repair.*** *Let X = 0 at s and let M be an a-stage. Then q <= 2, so r = 4+e0+q <= 6+e0. With the case e0 = 2 of the notes (r <= 7) this gives r <= 7.*
Proof. No row of V_(k+1) ends at M, so G = V_(k+1)(M-1), and G+GA is in V_k(M-1), which has dimension dim G+1 (one a-stage before M). A is injective on G, so G' = {g in G: gA in G} has dimension >= 2 dim G-(dim G+1) = 1+e0.
Suppose K1A = G. For g in G' there is f in K1 with fA = gA, so g = f by injectivity, and g is in the intersection of V_(k+2)(s) and G, which is Y2. So 1+e0 <= e0, a contradiction.
So dim K1 <= dim G-1 = 1+e0, and the kernel K1/Y2 of A on Q has dimension <= 1. Since A^2 = 0 on Q, q <= 2. QED

So r = 8 needs a b-stage M. Then exactly one b-stage comes before M, all c-stages before M come after this one b-stage only, and the formulas of the notes hold.

*Shorter proof that q = 4 is impossible for e0 = 1, M a b-stage.* K1A = G, so fA = rho with fD = xi f (as in the notes), and ker A = im A on Q gives F in V_(k+2)(s) with FA = f (subtract an element of K1). Then FDA = fD+fA = (xi F+f)A, so FD = xi F+f. The last stage of f has the node xi, and F(D-xi) = f is not 0 there, against (N).

### 2.2 "x = 5 does not occur" in Lemma 4

The notes report that with one b-stage x = 5 was not found (`tails3.cpp`). That program also requires that the functional of a new c-stage extends to Q_1(W1), which is true for rows of V_(k+2), but is not used in the proof.
- Without this condition x = 5 occurs, for example modulo 11 with the stages (diagonal entry, node) from the last one back (0,1), (9,9) (b-stage), (0,0), (0,4), (0,4), and also with a down stage that leaves <t^d, t^(d+1)>. So 5 cannot be improved with the conditions used in the proof.
- With this condition I also find at most 4 (P = 11: degree <= 6 without down stage, degree <= 7 with a down stage; `spaces.cpp`, DROP = 3).

So the plan of Section 9 (x <= 4) needs the extension condition. This does not affect Theorem 1.

## 3. Tests

All programs are my own. Nodes and diagonal entries run through the prime field only. These are tests, not proofs in characteristic 0.

### 3.1 Lemmas 3 and 4 [M] (`spaces.cpp`)

All spaces W with b = 2 and no a-stage left, built backwards from the last U_(k+1). W has degree <= D, so x <= D-1 always, and a bound x <= 5 is tested only for D >= 7. In exhausted states the entries of all later stages, **implicit and explicit, new, down or without effect**, must satisfy (3.1) of the notes and span the dual of W1. This is decided exactly for each W, because more functionals only allow more.

| P | D | down stage | spaces U_(k+1) at the end | exhausted: largest x | one b-stage: largest x | two b-stages: largest x |
|---|---|---|---|---|---|---|
| 11 | 6 | none | 4428810 | 3 | 5 | 5 |
| 13 | 6 | none | 10860216 | 3 | 5 | 5 |
| 11 | 7 | none | 52615254 | 3 | 5 | 6 |
| 11 | 7 | leaves <t^d> | 1240092 | 2 | 4 | 5 |
| 11 | 7 | leaves <t^d, t^(d+1)> (needs a b-stage) | 96630 | - | 5 | 6 |

- All runs are complete for their P and D. "No down stage, D = 7" is the case where x = 6 with one b-stage could have appeared; x = 6 appears only with two.
- Lemma 3 (iii): all spaces found with x = 3 (60, 72 and 80 in the first three lines) contain no monomial and have f_0, f_X, psi as stated, and every later entry is in their span, with new stages explicit and nodes 0 or X, until W is killed. With a down stage x = 3 does not occur.
- *Control:* without the third equation of (3.1) exhausted states with x = 4 occur, and states with x = 3 that contain monomials (P = 11, D = 6, DROP = 1: 3447 of 3507 states with x = 3 then violate (iii)).

### 3.2 Lemma 5 [M] (`onea.cpp`)

All systems of rows with one a-stage and at most two b-stages, given by sequences and coordinates; D is diagonal; diagonal entries of all b- and c-stages free.

| P | k | largest number of rows | systems with that number |
|---|---|---|---|
| 13 | 9 | 5 | 11880, all a, b, c, b, c, all spanned by s^1, s^6, ..., s^9, so U = <t^2, ..., t^5> = <t^2, ..., t^(k-4)> |
| 11 | 7 | 5 | 5040, all a, b, c, b, c |
| 11 | 6 | 6 | 44792, all a, b, c, c, b, c |

- The runs are complete: all solutions are followed, up to seven rows. No c-stage is implicit.
- *Control:* for k = 6 six rows occur. So the search finds systems that violate the statement when k is too small. The controls "D not diagonal" and "without (d)" (P = 11, k = 7) did not finish within the time limit and say nothing.
- With one b-stage four rows (a, b, c, c) occur and five do not, as in [L2], Lemma 5.

- *An error of mine on the way:* the first version did not contain fact (d) (A is injective on V_(k+1)) and found many systems with a row that acts as s^1. It is now the control DROP = 2.

### 3.3 Lemma 6 [M], [X] (`rows.cpp`, `example8.py`)

Abstract rows without functionals: diagonal D, A lower triangular and injective on V_(k+1), wDA = wAD+wA^2 and a_ii = 0 for c-rows, b-stages with any diagonal entry.

M is the last of the four special stages; after M only c-stages follow.

| order up to M | P | mode | largest number of rows | bound |
|---|---|---|---|---|
| a b b a | 5 | exhaustive | 6 | 6 (2.1) |
| a b b c a | 5 | exhaustive | 6 | 7 (2.1) |
| a b b c a | 7 | sample | 6 | 7 (2.1) |
| a b c b a | 5, 7 | cut by a time limit | 7 | 7 (2.1) |
| a b c b c a | 5 | exhaustive | 7 | 7 (notes) |
| a a b b | 5, 7 | samples | 8 | 8 |
| a b a b | 5 | sample | 8 | 8 |
| a a b c b, a b a c b, a b c a b | 5 | samples | 8 | 8 |
| a a b c c b, a b a c c b, a b c a c b, a b c c a b | 5 | samples | 8 | 8 |
| a a b b, b-stages explicit (control) | 5 | cut by a time limit | 7 | 7 ([G10]) |

- The limit of the runs was 10 rows, so nine rows could have been found. P = 5 and 7 are smaller than the numbers of rows. No factorials occur in this model, but small integers do (chains under A have length at most 4 in the proof).
- *Controls* (a a b b, P = 5): without injectivity of A, without wDA = wAD+wA^2, or without "D is diagonal" for c-rows, 10 rows (the limit) are reached.

- **Eight rows are attained** [X]: `example8.py` constructs rows of the form (6.1) of the notes over Q, order a, a, b, b, c, c, c, c, both b-stages implicit (diagonal entries -12 and 1), and verifies all relations from the definitions. So 8 cannot be improved with these relations alone. Explicit b-stages give at most 7, as in [G10].
- *An error of mine on the way:* the first version reported nine rows, also for explicit b-stages, where at most 7 are possible. A matrix was declared static in a recursive function, so most systems did not satisfy the equations. All results of that version were discarded. The program now verifies the largest systems from the definitions.

### 3.4 (r, x) = (k-3, 3) and a down stage [M] (`eight.cpp`)

This is the case that decides k = 11: eight rows, a space W with x = 3 of the form of Lemma 3 (iii), then a down stage. The program goes through all such W (all planes U with 2 <= a < n <= k+1, X scaled to 1) and all spaces W2 = U_(k+1)(s) = Q_1(W)+<v>, and asks whether the entries of a complete system of k-3 stages exist. v is not sampled; the first entry that uses v determines it.
Four of the eight rows are in V_(k+2)(s), so dim U_(k+2)(s) = 9 and **(*)** dim Q_1(W2) <= 9. Otherwise the orders of the stages are not used.

| P | k | spaces W | spaces W2 with (*) | entries needed | largest number of entries | complete systems |
|---|---|---|---|---|---|---|
| 17 | 11 | 156 | 219844 | 8 | 4 | 0 |
| 13 | 9 (control) | 87 | 72410 | 6 | 6 | 19788 |

- *Control, (*) dropped:* for k = 11 **complete systems of eight entries exist** (first one: plane a = 3, n = 8; the run was stopped after 52 of 156 spaces W). So the two a-stages alone do not exclude (8, 3); it is essential that only two stages have order k+1. The proof in the notes uses this, because ph_1 and ph_2 are in V_(k+2)(s).
- This search uses neither (P1), (P2) nor the structure (6.1), only the form of the plane.

### 3.5 Cases and bounds [X] (`cases_bounds.py`)

All 68 orders of stages with X = 0 that the lemmas allow, and all ways to continue. Largest k: 10. Without one of the refinements the largest k is

| left out | largest k |
|---|---|
| not (8, 3) (Lemma 6) | 11 |
| four rows, one b-stage: the down stage leaves W = 0 | 11 |
| x <= 3 replaced by 4 (Lemma 3) | 12 |
| x <= 5 replaced by 6 (Lemma 4) | 11 |
| five rows, old a-stage: x <= 1 | 10 (not needed) |

So the first four are needed for k = 11. The stage bounds are minimized over all sequences of increments with the conditions of [L2b], Section 4, and the new one; they agree with `dirk/lower3/logs/bounds3.log` at all orders 18 to 100, before and after, and before also with `../dirk_lower2b/dirk_bounds_100.txt`.

| p | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 50 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| before | 45 | 48 | 50 | 53 | 55 | 58 | 60 | 63 | 65 | 68 | 71 | 75 | 77 | 80 | 83 | 87 | 89 | 121 | 158 | 231 | 317 |
| Theorem 1 | 45 | 48 | 51 | 55 | 57 | 60 | 63 | 66 | 69 | 72 | 75 | 78 | 81 | 84 | 87 | 90 | 93 | 125 | 162 | 235 | 321 |

## 4. Not checked, limits

- Quoted results: [D] (growth >= 2, (E), Theorem 9, the table of Theorem 10), [L2] (facts (a) to (e), Lemmas 3, 4, 5), [G10], Lemmas 1 to 4 with [C10], 2.1, and the numbers N*(g,h) of [L2b]. Parts of them are tested again indirectly: in `onea.cpp` at most three rows of V_(k+1) occur with one b-stage ([L2], Lemma 5).
- The searches for single lemmas do not reach the degrees k >= 11 of the theorem: degree <= 7 in 3.1, k <= 9 in 3.2. The model in 3.3 does not depend on k. Only 3.4 has k = 11.
- Lemma 4 with two b-stages (x <= 9) is tested only where x <= 6.
- Stored DIRK methods were not tested. `tails3.cpp`, `one_alpha.cpp`, `states3.py`, `count3.py`, `bounds3.py` were not run again; I read parts of `tails3.log`, `one_alpha.log`, `bounds3.log` and the header of `tails3.cpp`.
- Ends of type N: the notes claim nothing new there.
- The repair in 2.1.

## 5. How to reproduce

One thread. OUT: a folder outside the repository. Build: `clang++ -O3 -std=c++17 spaces.cpp -o OUT/spaces`, the same for `onea`, `rows`, `eight`.

    OUT/spaces P D PART [DROP]                              logs/spaces.log
    OUT/onea P k 2 MAXROWS DROP                             logs/onea.log
    OUT/rows P ORDER MAXROWS DROP FRACTION SEED TIMELIMIT   logs/rows.log
    OUT/eight P k                                           logs/eight.log
    python3 -B example8.py                                  logs/example8.log
    python3 -B cases_bounds.py                              logs/cases_bounds.log

The exact command is given before each result in the logs. Runs of more than one minute were made on one core of a workstation.
