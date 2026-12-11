# Second check: truncated GBS extrapolation, P(9) <= 3 and P(11) <= 4

Date: 2026-12-11. Independent second check for the realization supervisor of the result in
`../../checks/parallel_conj_a/CHECK.md`, Section 4, and `../../checks/parallel_conj_a/NOTES.md` (not edited). All code in
this folder is my own (exact rational arithmetic, Python `fractions`); I did not run or import `check_conj.py`,
`trunc_gbs.py` or `gbs_exact.py`.

**Labels.** [P] proved; [X] exact computation over Q; [N] numerical; [H] heuristic or interpretation; [Q] quoted
(source and location given).

**Notation.** An explicit tableau (A, b) with s stages, c = A1. *Level* of a stage = length of the longest dependency
chain from stage 1 (a_ij != 0: stage i depends on stage j); *depth* = number of levels. A *schedule in d steps* puts
stage 1 alone at step 0 and every other stage at a step in 1..d-1, with step(j) < step(i) whenever a_ij != 0; it runs
on max(stages per step) processors. P(p) = least number of processors over explicit methods of classical order p with
a schedule in p steps (`../NOTES.md`). GBS(n_1, ..., n_r) = explicit midpoint rule with n_j steps of size H = 1/n_j,
Euler starting step y_1 = y_0 + H f(y_0), then y_(k+1) = y_(k-1) + 2H f(y_k), no smoothing step, result y_(n_j);
the r results are combined with the weights w_j of polynomial extrapolation in h^2 to h = 0
(sum_j w_j = 1, sum_j w_j n_j^(-2k) = 0 for k = 1..r-1). As one RK tableau: stage 1 = y_0, and each sequence
contributes a chain of n_j - 1 stages y_1, ..., y_(n_j - 1). *TGBS(r)* = GBS(2, 4, ..., 2r) with the last stage
(y_(2r-1)) of the n = 2r chain deleted and b re-solved. EDF = earliest-deadline-first list schedule (deadline of a
stage = d-1 minus the length of the longest chain of stages that depend on it).

## Verdict

**Holds.** Every statement of Section 4 of the first check that I tested is right: both stored tableaux have classical
order exactly 9 and 11, depth 9 and 11, and schedules on 3 and 4 processors; the construction is as described and the
weights are unique. So **P(9) <= 3 [X]** and **P(11) <= 4 [X]**. Extensions: the construction also works for r = 7
and r = 8 (orders 13 and 15, 4 and 5 processors) [X], so **P(13) <= 4 [X]** and P(15) <= 5 [X]; the processor
count ceil((r+1)/2) holds for every r [P] (order for every r remains open, [H]). Novelty: in the literature read
(including three van der Houwen-Sommeijer papers read today), the best bound at depth exactly p for odd p is
ceil(p/2) (6 at p = 11); P(11) <= 4 at depth 11 is not in them [H]. One unread thesis could contain odd-order
extrapolation constructions (Section 4).

## 1. The stored tableaux (`verify_stored.py`, logs `verify_s25.log`, `verify_s36.log`)

Controls first [X]: my tree generator gives 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766 trees of orders 1..12
(OEIS A000081); classical RK4 has all conditions through order 4 and none of order 5.

| file | s | lower triangular | order <= p (exact) | order p+1 | depth, level sizes |
|---|---|---|---|---|---|
| `s25_p9_d9_truncgbs246810_exact.txt` | 25 | yes | all 486 trees hold | all 719 fail | 9; 1,5,4,4,3,3,2,2,1 |
| `s36_p11_d11_truncgbs24681012_exact.txt` | 36 | yes | all 3047 trees hold | all 4766 fail | 11; 1,6,5,5,4,4,3,3,2,2,1 |

[X] for every entry. The reader asserts j < i for every stored a_ij and a weight for every stage. Further [X]: all
b_i are nonzero, sum b = 1, no stage is unused, no two stages are identical, max |a_ij| = 1/2, max |b_i| = 11.2
(s = 25) and 24.0 (s = 36). Order p+1 also fails for the trivial reason that the depth is p (b A^(p-1) c = 0).

## 2. Schedules [X]

My EDF schedule (assignment of stages to steps, listed step by step in the logs) is valid in both cases (every
nonzero a_ij has step(j) < step(i); stage 1 alone at step 0):

- s = 25: widths 1, 3, 3, 3, 3, 3, 3, 3, 3 in 9 steps: **3 processors**. Steps 1..8:
  {6,11,18}, {7,12,19}, {3,13,20}, {8,14,21}, {4,15,22}, {9,16,23}, {2,5,24}, {10,17,25}.
- s = 36: widths 1, 4, 4, 4, 4, 4, 4, 4, 4, 2, 1 in 11 steps: **4 processors**. Steps 1..10:
  {6,11,18,27}, {7,12,19,28}, {3,13,20,29}, {8,14,21,30}, {4,15,22,31}, {9,16,23,32}, {2,5,24,33},
  {10,17,25,34}, {26,35}, {36}.

The schedules differ from the checker's McNaughton schedules; I also checked the "steps by stage" lists in the two
file headers with the same checker: both valid, widths (1,3,...,3) and (1,4,4,4,4,4,3,3,3,3,3). For these tableaux
neither count can be lowered: ceil((s-1)/(p-1)) = ceil(24/8) = 3 and ceil(35/10) = 4 [X]. Since b is unique and
has no zero entry, no stage can be dropped from either tableau without losing order p [X, follows from Section 3].

## 3. Rebuilding the construction (`build_truncgbs.py`, logs `build_r2.log` ... `build_r8.log`)

What `gbs_exact.py` builds (read, not run): GBS as defined above, step numbers 2, 4, ..., 2r, Euler start, no
smoothing step, extrapolation weights by the Lagrange formula in x_j = 1/n_j^2, chains in the order n = 2, 4, ....
My own build (weights from the Vandermonde system instead) is identical entry by entry to its stored GBS(2,...,10)
tableau `../conjecture/methods/s26_p10_d10_gbs246810_exact.txt` [X].

For each r: (i) control: the full GBS(2..2r) has classical order exactly 2r (r <= 7) [X]; (ii) delete the last stage
of the n = 2r chain; (iii) solve the order conditions of order <= 2r-1 for b by exact Gauss-Jordan elimination,
recording rank and consistency at each order; (iv) verify the solution by substitution in all conditions of order
<= 2r-1 and test order 2r; (v) depth, EDF schedule. Solver controls (`control_solver.py`, `control_solver.log`):
the first 3 stages of RK4 give an inconsistent order-3 system; the 4 stages give the unique b = (1/6, 1/3, 1/3, 1/6).

| r | p = 2r-1 | s | rank of the order <= q systems, q = 1..p | b | order p+1 | level sizes | EDF widths | proc. |
|---|---|---|---|---|---|---|---|---|
| 2 | 3 | 4 | 1, 2, 4 | unique | all 4 fail | 1,2,1 | 1,2,1 | 2 |
| 3 | 5 | 9 | 1, 2, 4, 7, 9 | unique | all 20 fail | 1,3,2,2,1 | 1,2,2,2,2 | 2 |
| 4 | 7 | 16 | ..., 11, 14, 16 | unique | all 115 fail | 1,4,3,3,2,2,1 | 1,3,3,3,3,2,1 | 3 |
| 5 | 9 | 25 | ..., 16, 20, 23, 25 | unique | all 719 fail | 1,5,4,4,3,3,2,2,1 | 1,3,...,3 | 3 |
| 6 | 11 | 36 | ..., 27, 31, 34, 36 | unique | all 4766 fail | 1,6,5,5,4,4,3,3,2,2,1 | 1,4,...,4,2,1 | 4 |
| 7 | 13 | 49 | ..., 44, 47, 49 | unique | all 32973 fail | 1,7,6,6,5,5,...,1 | 1,4,...,4 | 4 |
| 8 | 15 | 64 | ..., 59, 62, 64 | unique | tall tree fails | 1,8,7,7,6,6,...,1 | 1,5,...,5,2,1 | 5 |

All [X]. Every system is consistent; full column rank (uniqueness) is reached exactly at order p, never earlier. For
r = 5 and r = 6 the rebuilt tableau is **identical, entry by entry and in the same stage order, to the stored file**.
r = 7, 8 ran on the workstation (97 s and 390 s, one core each, under 16 GB); for r = 8 only the conditions through
order 15 (141,083 trees, all hold) and the tall tree of order 16 were tested (order 16 cannot hold at depth 15).

**Processors for every r [P].** After the deletion, the chains have lengths 1, 3, ..., 2r-3 and 2r-2, all at most
T = 2r-2 (the number of steps after step 0), and they are independent apart from stage 1. McNaughton's wrap-around
argument of `../../checks/literature_a/CHECK.md`, Section 3, then packs the r^2 - 1 chain stages into T steps on
ceil((r^2-1)/(2r-2)) = ceil((r+1)/2) processors, which is also the counting lower bound for this tableau. So the
processor count is proved for all r; what is open for r >= 9 is only the order (and uniqueness) of the re-solved b.

**Observed structure of b [X for r = 2..8, H beyond].** On the truncated chain, with w = the weight GBS gives to each
odd stage y_1, y_3, ... of the n = 2r chain (w = 2H w_r, H = 1/(2r)): b(y_(2m-1)) = -2(r-m) w and
b(y_(2m)) = +2(r-m) w for m = 1..r-1. The weights of the other chains change too and b_1 becomes nonzero. I have no
derivation; a proof for general r would probably go through Gragg's expansion with its oscillating (-1)^k part
(HNW I, Section II.9).

## 4. Is this new?

What the project's literature notes say [Q]: `../LITERATURE.md` ("Answer to the main question" and "Comparison")
and `../../checks/literature_a/CHECK.md` (Section 3): for even p, midpoint extrapolation GBS(2, ..., p) gives
P(p) <= ceil((p+2)/4) (Ketcheson-bin Waheed 2014, Table 1; idea in Jackson-Norsett 1995, p. 58); for odd p nothing
better than ceil(p/2) (Euler extrapolation, Ketcheson-bin Waheed Table 1; PIRK with Radau IIA correctors).

What I read today [Q]:

- P. J. van der Houwen, B. P. Sommeijer, *Parallel ODE solvers*, CWI Report NM-R9008 (1990), also in Proc. ACM
  International Conference on Supercomputing 1990, pp. 71-81 (scanned report from the CWI repository, pages 3-5 read
  as images). Theorem 2.3: Richardson-Euler gives order p* = r with r(r-1)/2+1 stages, optimal (order = number of
  sequential stages) on floor((r+2)/2) processors. Theorem 2.5: Richardson-midpoint (Euler start, no smoothing) gives
  order p* = 2r with r^2+1 stages and 2r sequential stages on floor((r+2)/2) processors; the text after it restricts
  this to methods of **even** order p* >= 4 on floor((p*+4)/4) processors. No odd-order midpoint construction.
- P. J. van der Houwen, *Parallel step-by-step methods*, Appl. Numer. Math. 11 (1993) 69-81, Theorem 1.4 (p. 75):
  the same, order p* = 2r; Theorem 1.2: PIRK with Radau IIA correctors for odd p on floor((p+1)/2) processors.
- P. J. van der Houwen, B. P. Sommeijer, *CWI contributions to the development of parallel Runge-Kutta methods*,
  Appl. Numer. Math. 22 (1996) 327-344, Remark 2.1 (Section 2.1, p. 330): midpoint extrapolation gives an optimal method of
  order p on "[1 + p/4]" processors (integer part), citing their 1990 paper and Simonsen's thesis. [H] The parity
  restriction is not restated there; read literally for odd p it would give 3 processors at p = 11. But the
  construction it summarizes (1990, Theorem 2.5) has even order only, and nothing in these papers gives an odd order
  p at depth p with midpoint extrapolation; I read it as the even-order statement.

Conclusion [H]: in everything the project has read, the best bound at depth exactly p for odd p is ceil(p/2)
(p = 9: 5; p = 11: 6; p = 13: 7). P(9) <= 3 was known in the project only numerically (FINDINGS 179, `../NOTES2.md`);
P(11) <= 4 and P(13) <= 4 at depth exactly p were not known from these sources. The construction (drop the last
midpoint stage and re-solve the weights) is a simple idea, so it may exist somewhere unread. The most likely place:

- H. H. Simonsen, *Extrapolation methods for ODE's: continuous approximations, a parallel approach*, PhD thesis,
  University of Trondheim (NTH), 1990 (no DOI; cited as [50] by van der Houwen-Sommeijer 1996 for optimal explicit RK
  methods from extrapolation). If the user can obtain it, it would settle whether odd-order depth-p extrapolation
  methods with about p/4 processors were known.
- Also still unread (listed in `../LITERATURE.md`): K. Burrage, *Parallel and Sequential Methods for Ordinary
  Differential Equations*, Oxford University Press, 1995, doi:10.1093/oso/9780198534327.001.0001; R. D. Skeel,
  H.-W. Tam, *Limits of parallelism in explicit ODE methods*, Numer. Algorithms 2 (1992) 337-349,
  doi:10.1007/BF02139473.

## 5. Remarks on the first check

- Its Section 4 table and text agree with my results in every entry I recomputed (stage counts, uniqueness, failure of
  all order-(p+1) trees, level sizes, McNaughton widths for r = 3, 4, the processor formula
  ceil((r+1)/2) = floor((p+1)/4) + 1).
- Its "[H] That this works for every r is a conjecture" stands for the order; the processor count is [P] for all r
  (Section 3 above), and the evidence now covers r = 2..8.
- Its remark that the construction "may be known in the dense-output or internal extrapolation literature" is not
  confirmed or refuted by what I read; see Section 4.

## 6. Files and reproduction

`rkx.py` (trees, elementary weights, reader/writer, levels, EDF schedule, schedule check), `verify_stored.py`
(`python3 verify_stored.py FILE P ORDER`; 0.1 s and 0.8 s on the laptop), `build_truncgbs.py`
(`python3 build_truncgbs.py R [STORED]`; R <= 6 under 5 s on the laptop; R = 7 97 s; `LIGHT=1` for R = 8, 390 s on
the workstation), `control_solver.py`; logs `verify_s25.log`, `verify_s36.log`, `verify_s49.log` (the r = 7 method
checked by `verify_stored.py` as well), `build_r2.log` ... `build_r8.log`, `control_solver.log`;
`methods/s{s}_p{p}_d{p}_truncgbs..._own.txt` for r = 2..8 (exact rationals, residual 0).
