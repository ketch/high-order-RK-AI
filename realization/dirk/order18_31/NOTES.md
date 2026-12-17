# DIRK, order 18 with 31 stages (and order 19 with 35, order 20 with 38): designs and counts; no method found

Date: 2026-12-18. One AI agent, about two hours. Not checked by anyone else, not peer reviewed, not formalized.
Brief: `../../prompts/2026-12-18_dirk_upper.md`. Best methods and lower bounds before: order 18: 32 / 30 (FINDINGS 94, 58),
order 19: 36 / 33 (FINDINGS 104), order 20: 39 / 35 (FINDINGS 125). DIRK = A lower triangular, any diagonal.

Labels: [P] proved here by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted (location given);
[H] heuristic or count. Notation of `../order18/NOTES.md` (O18), Section 0: F_k, d_k (column defects), dh_k (rows),
Z = stages of weight 0, K^Z = columns supported on Z, U(j) = common kernel in tP_(j-1) of the functionals of the left
rows of order >= j, J = integral from 0, live stages = stages with b_i != 0. "Type S" = the 32-stage structure of O18
(Z = stages 2..10, live stages 11 (order 7), 12, 13, 14 (order 8)).

**Result.** No DIRK method with 31 stages at order 18 (or 35 at 19, 38 at 20) was found.
1. [P, given quoted bounds] 31 stages at order 18 need d_9 <= 12 at both ends (Section 1); every stored record has
   d_9 = 13 at the left end, so the left end must change.
2. [P, by inspection of O18, Lemma 1] A new design fits: type S- (Section 2), type S with one stage of weight 0 fewer
   (its last one made live). All trees then reduce to the linear conditions, (M) and four tree equations, as for S.
3. [N] Its count fails at the left end: after its first live stage the left end has 2 parameters against 4 for
   type S, after the second 1 against 3, and the search reaches the second live stage from 0.5% of the starting
   points (14% for S) and the fourth never; the same program reproduces O18's stage counts 4, 3, 3, 4 (and 4 with q)
   for type S (Section 3). Counted as in O18, the whole method is overdetermined by about 2 or more [H].
   The same construction at order 20 (38 stages from the 39-stage structure S') loses the same 2 parameters at the
   first live stage [N] (Section 4).
4. The other designs at (18,31), (19,35), (20,38) known in the project have negative counts or need an end with
   d_9 = 11 that is not known over the reals (Sections 2 and 4, quoted).
Following the brief ("if every design has a negative count, stop and record it"), I stopped there.

## 1. What 31, 35 and 38 stages force [P, given the quoted bounds]

The bounds are the (O,O) lines of Theorem 10 of `../lower/NOTES.md` with Lemma B(i) and Lemma E there (d_(k+1) >= d_k + 2
for 7 <= k <= p-6, d_8 >= 9), for tableaux with an origin row at both ends (as all stored methods; for 31 stages at order 18 this holds for the
linear minimum, `../order18_30/NOTES.md` Section A, FINDINGS 212 [Q]):
p = 18: n >= 10 + d_9 + dh_8 and n >= 10 + dh_9 + d_8; p = 19: n >= 11 + d_9 + dh_9; p = 20: n >= 11 + d_10 + dh_9 and
n >= 11 + dh_10 + d_9.

| target | profiles allowed (one end; the other end by reflection) | stored record (`structure.py`, this folder's `logs/profiles.log`) [N] |
|---|---|---|
| (18,31) | (d_8, d_9) and (dh_8, dh_9) in {(9,11), (9,12), (10,12)}, with d_9 + dh_8 <= 21 and dh_9 + d_8 <= 21: pairs (9,12)+(9,12), (10,12)+(9,11), (9,11)+any | (18,32) `s32_p18_small`: (10,13) / (9,12); both bounds tight |
| (19,35) | d_9 + dh_9 <= 24, so (d_9, dh_9) in {(12,12), (13,11), (11,13)} | (19,36) `s36_p19_second`: d_9 = 13, dh_9 = 12 (O20, first table); tight |
| (20,38) | d_10 + dh_9 <= 27 and dh_10 + d_9 <= 27 | (20,39) `s39_p20_first`: d_9, d_10 = 13, 16; dh_9, dh_10 = 12, 15; both tight |

In every stored record the defects of degree <= 7 (order 18) or <= 8 (orders 19, 20) are supported on Z, and the first
row of order 9 (order 18) or 10 (orders 19, 20) occurs at the fifth live stage (O18, Section 1, Hermite interpolation
[P, quoted]), so d_9 >= |Z| + 4 at order 18 and d_10 >= |Z| + 4 at orders 19, 20 for these structures. This is what
fixes the record profiles; one stage fewer needs |Z| one smaller or a right end with dh_9 = 11.

## 2. Designs at (18,31)

| design | ends | tree equations | count | source |
|---|---|---|---|---|
| \|Z\| = 8, two live defects of degree 8 (live orders 7,7,8,8) | (10,12) + right (9,11) | 7, and one from m^2 | overdetermined by about 5 [H] | O18, Section 2, last paragraph [Q]; no DIRK end with dh_9 = 11 is known (`../order20/NOTES.md`, Section 2 [Q]; modulo 17 and 19 such ends exist, mostly degenerate: `../order18_30/NOTES.md`, Section 4 [M, Q]) |
| type t6 / t7 ends (\|Z\| = 4 or 7, live defects of degree 6 or 7) | (9,12) + (9,12) | many (sum b t x, x in F_10 or F_11, and squares) | negative at (16,25) and (17,28) for the same ends [H] | `../order16/NOTES.md` Sections 2 and 7, `../order17_28/NOTES.md` Section 6 [Q]; not counted at (18,31) |
| **type S- (new)**: Z = stages 2..9 (orders 2,3,4,5,5,6,6,7), live stages 10 (order 7, functional delta_x1), 11, 12, 13 (order 8); middle (pattern X) and right end as for type S | (9,12) + (9,12) | the four equations (T) of type S | left end: 2 parameters after stage 10 against 4 for type S, 1 against 3 after stage 11 [N]; whole left end not reached [N]; total about -2 or less [H] (Section 3) | this note |

**Type S- satisfies the hypotheses of Lemma 1 of O18 with |Z| = 8 [P, by inspection].** The proof of that lemma uses
F_7 in K^Z, K^Z in F_8, F_8 = K^Z + <t> with t = 0 on Z, F_3 = <m>, F_4 = <m, cm>, (M) m^2 in F_6, bA = b(1-C) and (T),
and never the number of stages or |Z|. With Z = {2..9}, F_7 (dimension 7) in K^Z (dimension 8) in F_8 = K^Z + <t>
(dimension 9), and d_9 = 8 + 4 = 12. So (T) is again four equations (sum b t x, x in the live part of F_9), and (M)
holds by the structure of `leftT.jl` (rows r_7, r_8, r_9 vanish on the support {2,3,4,6} of m). Both bounds of
Section 1 hold with equality: 10 + 12 + 9 = 31. Type S- is type S with stage 10 made live and S's stage 11 removed.
O18, Section 1, lists "d_8 = dh_8 = 9, be = 5" as "left end without room for K^Z in F_8 ... not studied"; the count
here supports leaving it there, but the stated reason is not what fails (there is room; the parameters run out).

## 3. The count for type S- by numerical rank [N]

Programs (Julia, on top of the programs of `../order18/` and `../order18b/`): `smlib.jl` (`gen9!`: stage 9 alone;
`zresM`: residuals of the S- left end, the analog of `zres` in `../order18/zrecS.jl`), `step1lib.jl`, `chainlib.jl`
(residuals stage by stage), `chain2.jl` (the count). The (M)-structure of `leftT.jl` (stages 2..8 from a, c_7, c_8;
k_3 = 0.1, k_4 = 0.15) is used for both types. A zero is *regular* if |res| < 1e-11, all nodes of the left end differ
by at least 1e-3, the live nodes lie in (-1, 2) and the Jacobian is not flat (largest singular value >= 1e-2).
Family dimension = number of unknowns minus numerical rank of the Jacobian at the zero (relative threshold 1e-7;
where the gap in the singular values is small or the threshold and the gap disagree, this is said).

**Positive control 1: the stored type-S left end** (`sminus.jl`, `image.jl`, `logs/t1.log`, `logs/img_stored.log`): at
line 1 of `../order18b/logs/solutions_p4.txt` (the zero behind `s32_p18_small`), `zres` has |res| 3e-13, 14 numbers in
15 unknowns, rank 11 (singular values down to 3.3e-3, then 3e-13): **family dimension 4, image dimension 4 in
v = (x_1..x_4, q)**, the count of O18, Section 5 ("4 visible parameters"). At random points the rank is 13.

**Step 1: the stages of weight 0 and the first live stage** (`step1.jl`, `logs/st1_S.log`, `logs/st1_M.log`). The live
stage of order 7 with functional delta_x1 needs (J - k)U6 orthogonal to delta_x1 for some k, i.e. the functionals
u -> u(x_1) and u -> (Ju)(x_1) proportional on U6 = U(6) of the stages of weight 0. For type S dim U6 = 2 (one
equation), for S- dim U6 = 3 (two equations).
- S: unknowns a, c_7, c_8, c_9, k_10, c_10, x_1; 20 regular zeros in 400 starts, all of rank 3: **dimension 4**.
- S-: unknowns a, c_7, c_8, c_9, x_1; 30 regular zeros in 400 starts, all of rank 3: **dimension 2**.
(The residual vector also contains E_6 of `first8`; it is 7e-16 at the stored data, and the ranks show that it adds
no independent equation in either type.)

**Stage by stage** (`chain2.jl`: from each regular zero of step 1, add the next live stage of order 8 with unknowns
x_j, k_j (free, or 0) and s_j = t_j/t_1, the ratio in its functional delta_xj - s_j delta_x1, solve the larger system
from up to 40 random starts, keep the first regular zero, continue). Equations as in `zres`/`zresM`:
(J - k_j)U7 orthogonal to the functional, U7 = kernel in tP_6 of the earlier rows of order >= 7.

| | step-1 zeros | first live stage | second | third | fourth | with q (F) |
|---|---|---|---|---|---|---|
| S (control; its stage 12 explicit, as O18 requires), 4 runs of 1000 starts (`logs/c3_S_*.log`) | 235 | 4 | 3 (33 zeros) | 3 (15) | 4 (14) | 4 (1) |
| O18, Section 5 (by hand) | | 4 | 4 - 1 = 3 | 3 + 0 = 3 | 3 + 1 = 4 | 4 |
| S- (stages 10, 11, 12, 13), 8 runs of 1000 starts, with each of the stages 11, 12, 13 explicit in turn or none (`logs/c3_M_*.log`) | 944 | 2 | 1 (4 zeros: 3 with stage 11 explicit, 1 with k_11 free; dimension by the gap in the singular values, e.g. 1.3e-7 to 2e-12, where the fixed threshold says 2 at two of them), plus one zero with two nodes 1.1e-3 apart | 2 zeros, both with two nodes 1e-3 to 3e-3 apart and no clear rank gap | none | none |

So the S- family is two parameters behind S after its first live stage, one parameter (instead of three) after the
second, and the search reaches the second live stage from 0.5% of the step-1 zeros (5 of 944) against 14% for S
(33 of 235). Earlier,
smaller runs (`logs/c2_*.log`, `ch_*.log`) agree.

Almost every other zero of the two-live-stage system of S- that LM found has x_2 = x_1 (the two live stages
confluent) or x_2 = 0 (the node of stage 1, where evaluation is the zero functional on tP), to within 1e-3: degenerate.
My parametrization of the functional, delta_x2 - s_2 delta_x1, cannot represent a derivative functional at x_1 (the
confluent limit); that case was not examined.

The search for whole left ends from step-1 zeros with all later unknowns at once (`step2.jl`, `logs/st3_*.log`) found
no regular S- zero for any of the 14 choices of zero diagonal entries (about 100 to 130 step-1 zeros and 30 tries
each per choice); for S it found 12 non-flat zeros, but with family dimensions 5 to 9 (partly degenerate points), so
it is not a reliable control and I do not use it for the count. The first random-start search on the whole left end
(`sweep.jl`, `logs/zS_*.txt`, `logs/zM_*.txt`) found only flat degenerate zeros, for S as well; it is kept as a record.

**Count [H].** As in O18, Section 5: whole method = (left image dimension) + 4 (image of the live system) - 6 (join
in (x,q)) + 3 (hidden: one of the right end, k_3', k_4') - 4 (T). Type S: 4 + 4 - 6 + 3 - 4 = 1 (rank32: 1, with
k_3, k_4 free [Q, `../order18b/NOTES.md` Section 2]). Type S- has the same middle and right end (18 stages), so it
needs a left image of dimension >= 3. Through its second live stage it has 1 parameter where S has 3 [N]; its third
and fourth live stages act on spaces U(7) one dimension larger than those of the corresponding stages of S (4 and 3
against 3 and 2), i.e. one more equation each for the same three unknowns, where S gains 0 and +1. So the left
family should end with dimension about 0 or 1, and the whole count is about -2 or less [H, supported by N]. No
further search was made.

## 4. Orders 20 and 19

- (20,38), type S'- [N for the counts below, H for the conclusion]: the analog of S- for the 39-stage structure S' of
  `../order20c/leftW.jl` (Z = 2..13, live stage 14 of order 8 with functional delta_x1, live stages 15, 16, 17 of
  order 9) is Z = 2..12 with stage 13 made live: d_9 = 12, d_10 = 15, and both bounds of Section 1 are tight with the
  same middle (6 stages) and right end (16 stages) as S' (16 + 6 + 16 = 38). `chain20.jl` (the same stage-by-stage
  count, on `resW` of `../order20c/leftW.jl`; run in a copy of `../order20c/`) gives:

  | | first live stage | second | third | fourth |
  |---|---|---|---|---|
  | S' (control; stage 15 explicit as in `leftW.jl`), `logs/c20_P_*.log`, `logs/c20c_P_*.log` | 5 (49 zeros) | 4 (4 zeros; one with 5 by the threshold, gap unclear) | 4 (1) | 5 (1) |
  | `../order20c/NOTES.md`, Section 6d ("rank 13 of 18 unknowns: five parameters") [Q] | | | | 5 |
  | S'- (second or third live stage explicit, or none), `logs/c20_Q_*.log`, `logs/c20c_Q_*.log` | 3 (102 zeros) | 2 (13 zeros; clean gap at the 6 with stage 14 explicit; 3 or 4 by the threshold at the others, gaps unclear) | 2 or 3 (3 zeros, no clear gap) | none |

  The same loss of 2 at the first live stage as at order 18. With S' at about +1 in total (about 5 parameters for 4
  tree equations, `../order20/NOTES.md` Section 6d [Q]), S'- comes to about -1 or less [H]. Beyond the second live
  stage the order-20 runs say little: the control S' itself reached its third and fourth live stages only once.
  A type-T end with |Z| = 11 and F_9 = K^Z (d_9 = 11, d_10 = 15, no tree equations) also fits the bounds; it needs a
  left end with d_9 = 11, of which no real one is known (`../order18_30/NOTES.md`, Section 4: found only modulo 17, 19,
  mostly degenerate [Q]). This is the most interesting open design at (20,38) [H]; not studied.
- (19,35): `../order20/NOTES.md`, Section 2 [Q]: |Z| = 12, or |Z| = 11 with one live defect of degree 9, are excluded
  for distinct live nodes; d_9 = 13 with dh_9 = 11 is overdetermined by at least one and needs an unknown right end.
  Nothing new here.

## 5. Open
- A structured sampler for the S- left end (as `leftS.jl` for S: roots in x_1, x_2, then determinants), or an exact
  computation of the step-1 and step-2 dimensions modulo a prime, would make the count of Section 3 firm; the
  numerical step-1 dimension (2 against 4) already makes a nonnegative total unlikely [H].
- Confluent live nodes (x_2 = x_1 with a derivative functional) were not covered by any count here or in O18.
- A real DIRK end with d_9 = 11 (or dh_9 = 11) would open (18,31) with the design of O18 (10,12)+(9,11), (20,38) with a
  type-T end with |Z| = 11, and is also what (18,30) needs (FINDINGS 212). This single question links the three.

## 6. Files and commands
Folder `realization/dirk/order18_31/`: `smlib.jl`, `sminus.jl` (positive control and first test), `sweep.jl` (random
starts on the whole left end: finds only flat degenerate zeros, also for S; kept as a record of that failure),
`image.jl` (family and image dimension at zeros), `step1lib.jl`, `step1.jl`, `step2.jl`, `chainlib.jl`, `chain.jl` (one
level at a time from random starts; superseded by `chain2.jl`), `chain2.jl`, `chain20.jl` (order 20; needs the programs
of `../order20c/` instead), `launch.sh`; logs in `logs/` (`logs/r*/`: first short runs).
They need the programs of `../order18/` (`*.jl`, copied into the working folder) and
`../order18b/logs/solutions_p4.txt`. Julia 1.10 with ForwardDiff; each run is one single-threaded process of 1 to 15
minutes and about 0.4 GB peak resident memory (measured on a short run, `logs/mem_test.log`).

    julia sminus.jl solutions_p4.txt 1 1 6           # positive control (rank at the stored S zero)
    julia image.jl S f0ff zS_stored.txt               # family / image dimension at the stored S zero
    julia step1.jl S 1 400;  julia step1.jl M 2 400
    julia step2.jl S f0ff 21 1000 30;  julia step2.jl M ffff 234 1000 30      (MODE MASK SEED NOUTER NINNER)
    julia chain2.jl S 0ff 51 1000 40;  julia chain2.jl M fff 61 1000 40       (stage-by-stage count; about 13 minutes)
    julia chain20.jl P 0ff 1 400 40;   julia chain20.jl Q 0ff 21 2500 40      (order 20, S' and S'-)
