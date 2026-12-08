# Explicit methods of order 21 and above: accounting of ChatGPT's constructions, counts, new methods

Date: 2026-12-08. Work in progress. Not checked by anyone else.
Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.
BUILD = `../../nonlinear/build/NOTES.md`, EXPLICIT = `../explicit/NOTES.md`, EXPLICIT2 = `../explicit2/NOTES.md`, CERT15 = `../cert15/NOTES.md`.

## 1. Notation

As in EXPLICIT, Section 1: front K of the first part (dense order n = K+1), front e of the second (reversed) part, p = K+e+3, U(j) = polynomials of degree <= j killed by all functionals of rows of order >= j, u_j = dim U(j), marks = stages of the first part with functional "value at x" and order K+1, g = number of marks with the node 0, chain of I = K+2-g stages of order e+1.

## 2. What saves stages in ChatGPT's three methods

| method | K, e | first part | further evaluations | second part before the chain | chain I | total |
|---|---|---|---|---|---|---|
| BUILD, order 21 [M] | 9, 9 | | | | | 61 (60 adapted) |
| `cgpt/order21` | 9, 9 | 26 (gives 5 marks) | 6 | 26 (25 and a last stage that carries the functional) | 0 | 58 |
| `cgpt/order21_56` | 9, 9 | 26 (5 marks) | 4 | 24 = 20 (prefix) + 4 | 2 | 56 |
| `cgpt/order22` | 9, 10 | 26 (5 marks) | 4 | 30 = 26 + 4 | 2 | 62 |
| EXPLICIT2, order 20, for comparison | 9, 8 | 26 (5 marks) | 0 | 18 | 6 (5 with Theorem F) | 50 (49) |

(In `cgpt/order21` there is no chain: Theorem E with I = 0 needs g = 11 marks, so K+2-g = 0.)
A mark added as a separate evaluation costs one stage and shortens the chain by one. So

**total = (first part) + (K+2-g0) + R0,** g0 = marks contained in the first part, R0 = second part before the chain.

The length of the chain does not matter by itself. What matters is w = u_e before the chain: each of the first w chain stages also completes the front e, so a longer chain allows a smaller R0.
For K = e = 9: 26 + 6 + R0, with R0 = 26, 24 in the two methods of order 21. The step from 58 to 56 is exactly w = 0 -> w = 2.
(`cgpt/order22_60`, added later on the same day: 26 + 2 + 28 + 4 = 60, w = 4. Its rows G_4, G_3, G_2 play the role of T1 below; all its parameters are free, and R0 = 28.)

**Conjugation T and marks at reflected nodes.** They do not lower the count by themselves. They remove the obstruction (H3) for seeds with zero weights, so that a seed with few stages (Stepanov's 15 stages) may be used in the second part. For order 10 they can be avoided: see Section 4.

## 3. Results

| order | before | here | K, e | first part + chain + second part before the chain | file | status |
|---|---|---|---|---|---|---|
| 21 | 56 (ChatGPT) | **54** | 9, 9 | 26 + 6 + 22 | `methods/erk21_54_a.txt` | [N] series test, defects <= 9e-69 through order 21, order 22 fails |
| 22 | 60 (ChatGPT) | **58** | 9, 10 | 26 + 6 + 26 | `methods/erk22_58_a.txt` | [N] series test, defects <= 2e-59 through order 22, order 23 fails |
| 23 | 68 (ChatGPT, 32+4+32), 71 (BUILD) | **62** | 10, 10 | 30 + 6 + 26 | `methods/erk23_62_a.txt`, `erk23_62_b.txt` | [N] series test, defects <= 6e-68 through order 23, order 24 fails |

By-product [N]: **dense order 11 with 30 stages and six marks** (BUILD: 33 stages; `cgpt/order23`: 32 stages with four marks), max abs a = 8.5 (`data/k10_B1.json`, `first10.py`; all 3047 trees through order 11, defects <= 4e-86).
All have 80 digits. They are numerical: existence of exact methods nearby is not proved.

## 4. Construction

- *First part:* D. K. Zhang's 26 stages with dense order 10 and five marks, as in EXPLICIT2 (`build9.py`).
- *Second part:* the equations with w = 4 of EXPLICIT (stages S, T6, H6, T1, T2, T3, then the chain; `red7b.py`, branch 0) with e = 9, seed of order 10, and with e = 10, seed of order 12. 13 equations in 20 unknowns; about one start in 1000 (e = 9) or 300 (e = 10) gives a solution, many of them with {s1, s2} = {0, 1}, which are not admissible (EXPLICIT, Section 5).
- *Seeds for linear problems with all weights nonzero.* [N] Near Stepanov's method the 15-stage methods of order 10 for linear problems form a family of dimension 13 (rank 107 of 120 unknowns), in which c_2, ..., c_6 can be prescribed, and a generic member has no zero weight (`seeds10.py`, `linrank.py`). So (H3) holds without the conjugation. Near the 19-stage methods of order 12 the dimension is 10 (rank 180 of 190), and a generic member has no zero weight either, but b_2 is tiny (6e-7), which explains the large coefficients at order 22.

- *First part with K = 10* (`k10.jl`, `k10q.jl`, `k10hp.jl`, `first10.py`). Seed: a 19-stage method of order 12 and its endpoint. q spans U(7). Stages S (order 8), T, H (order 9), T1, T2, T3 (order 10) with
 T3 = I_x1, T2 = I_x2 + a1 I_x1 + a2 E_x1, T1 = I_x3 + c1 I_x1 + c2 E_x1 + c3 I_x2 + c4 E_x2, then the marks x1, x2, x3 and x4 (a zero of Ju, u the last element of U(10)), order 11. 19 + 1 + 6 + 4 = 30.
 This is the idea "prepare the integrals in reverse order of need", found independently in `cgpt/order22_60` and `cgpt/order23`, here together with equations for the nodes.
 *Quadratic conditions [P, short argument; confirmed by the tree test].* At the stages with nonzero weight of the seed the errors are t_s D h^5 + O(h^6) with one profile t [N, rank 1] and one vector D. Lemma A of BUILD needs 2v >= 11 for rows of order 10, but v = 5. The only term that is missed is h^11 f''(D,D) r t^2 / 2 (t^2: squares of the entries). So the rows r of T1, T2, T3 must satisfy **r t^2 = 0: three equations.** For the seed's rows b and bC this holds because its order is 12. No other hypothesis changes.
 In total 14 equations in 15 (branch A) or 14 (branch B: T has the node of S) unknowns. Some zeros have equal nodes and are useless; in five minutes on three cores there were three regular ones.

## 5. Counts

Formula: total = X1(K) + K + R0(e), X1(K) = first part without its w1 marks other than 0 and the endpoint. Two further facts [P, EXPLICIT Section 4]: w1 <= (K-2)/2, from double zeros.

| K or e | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|
| X1(K) reached | 16 | 19 | 23 | **26** (new) | | |
| X1(K) expected [H] | | | | | 32 (seed of order 14 with 25 stages; 2v >= 12 holds without quadratic conditions) | 37 |
| R0(e) reached | 14 | 18 | **22** (new) | **26** (new) | | |
| R0(e) expected, w = 4 [H] | | | | | 31 (seed of order 12: 20+1+2+3+5) | 37 |
| same by ChatGPT's rational steps | | | 24 | 28 | | |

With these numbers: **67 at order 24, 74 at order 25, 80 at 26, 86 at 27 [H]** (BUILD: 76 (75), 81, 87, ...).

*What limits w.* `count.py 1` gives a naive count. `ranks.jl` computes how many stage parameters are visible in U(e) for a generic choice, but this **sees only one component of the solutions**: the functional of a stage is obtained there by projection, and at special nodes more functionals are possible. The solutions with w = 4 belong to such a special component (EXPLICIT, branches 0 and 1). So no conclusion about w >= 5 follows from `ranks.jl` or from the unsuccessful runs of `find2.jl` (7,000 starts at e = 9, w = 5).
