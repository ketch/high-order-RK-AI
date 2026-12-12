# DIRK methods of orders 14 to 20, continuation of `../dirk/NOTES.md` (below NOTES1)

Date: 2026-12-08. Not checked independently by another agent, not peer reviewed.
Labels: [P] argument given here (not checked by anyone else; "sketch" if steps are only indicated); [N] numerical, multiple precision; [F] floating point; [Q] quoted from D. K. Zhang, `dzhang314/RKResearch` (AI-generated, not peer reviewed, revision d78e242d); [C] conjecture or count of parameters.
Credit: end blocks, seeds, cross block, replacement of copied stages: Zhang. Linearization about a dense predictor: M. Moenius, doi:10.5281/zenodo.24887326. Useful orders, adding and joining: `../../dirk/upper/NOTES.md` (below UPPER). Notation of NOTES1, Section 2.
By the user's instruction, methods with more than 30 stages are given with about 60 digits and numerical tests only; nothing is certified.

## 1. Results

1. **[N] Order 20 with 41 stages** (Zhang [Q]: 42; lower bound 35). `methods/order20_41.txt`, 65 digits, max |a_ij| = 89, max |b_i| = 0.068. The best DIRK methods of order 20 now have 39 stages (FINDINGS 125, `../../dirk/order20c/`; 40 stages: FINDINGS 111, `../../dirk/order20/`).
2. **[N] Order 19 with 37 stages, small coefficients:** `methods/order19_37b.txt`, max |a_ij| = 35 (the method of NOTES1: 88,000). The count is that of NOTES1.
3. [N] The first block with front 9 is completely solved by elimination (Section 2): three scalar equations in one unknown each, instead of 20 coupled ones. About 25 solutions per second instead of one in many thousand starts.
4. No count was lowered at p = 14 to 18. Section 4 gives a necessary condition and says what is missing.
5. SDIRK at p = 19, 20: not attempted, only the count (Section 5).

Tests, from the files only: `verify_series.py` (own code, imports nothing from the project; power series in h for three random rational vector fields in dimension 3, vertices with any number of children): relative defects <= 1e-58 through order 20 (order 20 method), <= 1e-50 through order 19 (order 19 method); orders 21 and 20 fail (1e-10, 2e-11 and larger). Control with one entry changed by 1e-9: visible from order 3 on. `check_file.py` (NOTES1) agrees. **All rooted trees** (`alltrees.cpp`): order 20 method, all 20,247,374 trees through order 20, |gamma b Phi - 1| <= 6.4e-24 in quadruple precision. Order 19 method, all 7,421,146 trees through order 19, <= 4.8e-39 with about 66 digits (`-DWIDE`, 20 minutes). In quadruple precision the order 19 method shows up to 4.7e-5 at order 19; this is rounding (a factor of about 150 per order in both precisions). The supervisor reports that both methods also pass a separate series test.

## 2. The first block with front 9 (22 stages, five marks)

Setting: seed = Zhang's 11-stage method of order 10 on [0,1] (normalized), its result as a stage, steers nu_0..nu_5 of orders 7, 8, 8, 9, 9, 9, targets y_1..y_4. U(9) = polynomials of degree <= 9 on which E_0, E_1, the integral over [0,1] and the three steers of order 9 vanish; dim 4.

**Lemma 1 [P].** *Targets y_1, ..., y_d (double, in this order) exist for a d-dimensional U = U(k) on which E_0, E_1, I_1 vanish, if and only if U has a basis u_1..u_d with u_j(y_i) = 0 and (Ju_j)(y_i) = 0 for i < j, and u_j(y_j) != 0.*
Proof. The condition for y_i is I_{y_i} - kappa_i E_{y_i} in span(E_{y_1}, ..., E_{y_{i-1}}) on U. Take the basis dual to the E_{y_i}. QED
So u_j = F_j' with F_j divisible by (t(1-t)(t-y_1)...(t-y_{j-1}))^2, deg F_j <= k+1. Consequences:
- **d <= (k-1)/2 [P]**: F_d has 2(d+1) zeros and degree <= k+1. At k = 9 at most four double targets, at k = 8 and 7 at most three.
- *So the first block for order 20 that NOTES1 proposed (two steers of order 9 and five double targets) does not exist.* (Also, `../dirk/prefred.py` rejected every start for it: a steer without condition raised `Bad`. Those runs say nothing.)
- The sixth mark costs the same if it is added at the end: when the front is complete, an evaluation stage at any node is explicit and free. 22 + 1 = 23.
- The last target y_d does not enter the conditions; its node is arbitrary.

**Elimination.** Let Phi_j = {(q (t(1-t)(t-y_1)..(t-y_{j-1}))^2)', degree <= 9}, dim Phi_1..Phi_4 = 7, 5, 3, 1. With Lemma 1 the conditions are dim(U cap Phi_j) >= 5-j, that is:
 nu_3 = 0 on Phi_4; nu_4 in span(nu_3) on Phi_3; nu_5 in span(nu_3, nu_4) on Phi_2.
Free: nodes x_0, x_1, x_2 and two coefficients of nu_2. Then x_3 is a root of one scalar function (kappa_3 from a cubic), then x_4, then x_5; all other unknowns are linear. Multiples of nu_3 can be added to nu_4 and of nu_3, nu_4 to nu_5 (three gauge parameters, taken 0). In total 8 parameters, as in NOTES1. That each step needs exactly one equation was found numerically (a linear system has one dependent row); I have no proof. `flag9.py`.

## 3. Order 20

Splitting (9, 8), K = 10 inner nodes (Zhang's grid with two free parameters). End block with 18 stages, front 8, means at Y_1, Y_2, Y_8, Y_9 [Q], rebuilt in `endblock20.py`: 33 equations for the seed (Newton), helper at y = 1, steers at Y_3, Y_5 and Y_0 (the first explicit), targets Y_2, Y_1, Y_8. First block: marks at 1-Y_i, i = 0, 3, 4, 5, 6, 7: a = 0.4695, double targets 0.3337, 0.9702, 0.7104, 0.2070, single target 0.5985. 22 + 1 + 18 = 41.
Pitfall: `endblock.add_targets` compares nodes exactly; the seed nodes must be set to the grid values (otherwise the order drops to 14).
max |a_ij| of the first block is 21, the value of the seed itself, so more searching does not help there.

## 4. Why p = 14 to 18 (and 19 with 36, 20 with 40) resist

**Lemma 2 [P]** (linear problems). *Cut a method of order p with an origin row at both ends (first and last stage explicit in the sense of type O) into two blocks. Let R_j, S_j be the numbers of independent rows of order j of the first and of the reversed second block, the origin row not counted. Then R_j + S_{p-1-j} >= min(j, p-1-j) for 0 <= j <= p-1.*
Proof. U(j) is in tP_{j-1} with dimension j-R_j, V(i) in (1-t)P_{i-1} with dimension i-S_i, and they are orthogonal (UPPER, Theorem 3, necessary part), i+j = p-1. The pairing is int t(1-t) f g over P_{j-1} x P_{i-1}, nondegenerate in the smaller factor. So (j-R_j)+(i-S_i) <= max(i,j). QED
Sum over j: the stages other than the two origins have together at least S(p) = floor((p-1)^2/4) useful orders. An implicit stage has at most two (UPPER, Lemma 1). With x = sum over the explicit stages other than the origins of (number of useful orders - 2): **x >= S(p) - 2(n-2).**

| p | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|
| best n; needs x >= | 21; 4 | 24; 5 | 27; 6 | 30; 8 | 34; 8 | 37; 11 | 41; 12 |
| one stage less; needs x >= | 20; 6 | 23; 7 | 26; 8 | 29; 10 | 33; 10 | 36; 13 | 40; 14 |

Sources of x so far: the two explicit stages at the end of a seed on [0,a] (rows int_0^a, E_a). From the orders of NOTES1 [C]: seed of order 6 in 5 stages: 2; 7 in 7: 2; 8 in 8: 4, rows of orders 4..7 and 5..8; 10 in 11: up to 8 (two from explicit stages inside the seed) if orders up to 10 are used. The same count explains the orders 12 and 13 (15 and 18 stages, x = 4).
- **Rows that cannot help [P, sketch].** If equality holds in Lemma 2 for some j > p-1-j, every row of order j must vanish on tP_{j-1} cap ((1-t)P_{p-2-j})^perp, of dimension 2j-p+1. For E_a: possible only for 2j <= p, and for 2j = p only if a is an inner Lobatto node with (p-2)/2 inner nodes. So E_a counts only up to order p/2.
- **p = 14:** with this restriction every seed above gives x <= 2 at each end, so x <= 4 and 21 is the best of this class [C].
- **p = 16 with 26:** two seeds of order 8, both with E_a at order 8. Then U(7) contains f = t Pi_7(t)/(t-b), Pi_7 = product over the inner Lobatto nodes, a and b two of them, and needs int_0^a f = 0. [N, `rigid16.py`] This is not zero for any of the 42 pairs (smallest relative value 3.0e-4). [Added by the supervisor: the nonvanishing is now proved exactly, by a 7-adic valuation argument and by a resultant computation, in a note in `cgpt/`, `all-cuts-and-lobatto.md`; argument read and script rerun.] So not of this type.
- **p = 17 with 29:** would need seeds of order 10 (x = 5 at each end up to order 8). Their additional rows int_0^a t^i are fixed functionals that must all vanish on the same small spaces: 3 or more conditions too many in the splits 15 + 14 that I counted [C].
- **p = 18 with 33, p = 20 with 40:** possible only with K = (p-2)/2, that is, on the exact Lobatto grid: in a nonlinear join with cross block (EJ-TE)Pi every inner node must be completed by an evaluation of order k1+1 or k2+1; additional nodes do not reduce the number of such rows [P, sketch: the row measures sum_s (bu)_s delta_{x_s} of words u must be exact on P_{p-1-|u|}]. The grid then has no parameter, but the end blocks need relations between their nodes. Conditions on the nodes of minimal linear seeds at Zhang's methods, last node free [N, `linfam.py`]:

| linear order, stages | 8, 8 | 9, 10 | 10, 11 |
|---|---|---|---|
| dimension of the family | 6 | 9 | 8 |
| nodes after the first; rank on them | 7; 6 | 9; 7 | 10; 8 |
| conditions | **1** | **2** | **2** |

  At order 8 the six inner nodes are free and the last stage has the node a - a_88 (normalized: 1 - a_88), determined by them [N]. It would have to fall on the grid. NOTES1 found no assignment of the 8-point grid with a_88 = 0. The case a_88 != 0, with the last node on another grid point, was not enumerated; a solution would be a coincidence.
  A component without a condition would give order 18 with 33 stages. Random starts [F, `components.py 8 8`, about 15 minutes on one core, stopped early]: the log shows one type of solution (first at start 1339), with dimension 6 and rank 6 on the nodes; a_88 = 6e-6 and last node 1 - 6e-6 there, so it looks like the family of Zhang's seed. This is weak evidence that there is no other component.
  Other first parts of the end block with front 7 and 15 stages (they need x = 4 in the sense above):
  - *one more row of order 5 or 6 before the end of the seed* (searched in NOTES1): **impossible [P, sketch]**. If U(4) = span(v) when the row int_0^a is added, then tU(4), JU(4) are in U(5). An additional row would leave dim U(5) = 2, so Jv in span(v, tv), which forces v = c t^4 (v(0) = 0); but the row int_0^a needs (J^2 v)(a) = 0.
  - two pairs of explicit stages with three useful orders each, at the ends of a seed of order 6 or 7 and at a second point: I count two conditions on the nodes [C].
- **What would be needed:** explicit stages with three or more useful orders that are not at the end of a seed, or joins in which the first block is not complete (as in Zhang's order 12 method, where all nodes after the seed have nonzero weight and their errors have a common profile). [C]
- p = 19 with 36 = 18 + 18 (split (8,8), seeds of order 10 at both ends): for *linear* problems I count one free parameter; for nonlinear problems the rows int_0^a do not help (16 equations, 12 unknowns). Not tried.

**Summary for the next agent**

| target | tried | result | next step |
|---|---|---|---|
| p = 14, 20 | count of useful orders only, no search. The structure forced by equality in `../../dirk/lower/NOTES.md` was read but not used | needs x >= 6, known seeds give 4 | find an explicit stage with three or more useful orders away from the end of a seed; or write the equations for d_6 = dh_6 = 5, d_7 = 7 (the equality case of LOWER) with a 7-stage seed of weight 0 and 13 stages of nonzero weight, after Zhang's order 12 method (`tmp/zh/`), and test the solver first on order 12 with 15 stages |
| p = 15, 23 | count only | needs x >= 7; seeds of order 8 give 3 at each end (orders up to 7) | as for p = 14 |
| p = 16, 26 | split (6,6) with two seeds of order 8; 42 pairs of Lobatto nodes | int_0^a f = 0 fails for all pairs | same count with another explicit stage in place of one of the rows int_0^a, E_a |
| p = 17, 29 | parameter counts for 15 + 14 with seeds of orders 8 and 10 | 1 or more conditions too many | check these counts; they were done by hand |
| p = 18, 33 | end block with 15 stages on the 8-point grid: seed family, its node condition, other chronologies | one condition too many on a grid without parameters | enumerate seeds with a_88 != 0 whose last node is another grid point; sample more components of the 8-stage family |
| p = 19, 36 | count for (8,8), 18 + 18 | 16 equations, 12 unknowns | none that I can recommend |
| p = 20, 40 | five double targets (impossible, Lemma 1); K = 9 grid | two conditions too many | an end block with front 8 and 18 stages whose nodes satisfy no condition |

No numerical search for a method was made at p = 14 to 18. The entries marked [C] are hand counts and the first thing to recheck.

## 5. SDIRK

Counts as in NOTES1: blocks with floor((k+2)^2/4) stages (k = 6, 7, 8: 16, 20, 25), one copy per inner node, two copies removed. p = 17: 20+16+9-2 = 43 [Q]. **p = 19: 25+20+10-2 = 53; p = 20: 25+25+10-2 = 58 [C]**, equal to the linear counts of UPPER. Missing: a nonlinear SDIRK first block with front 8 and 25 stages, with enough freedom for Zhang's conditions on the two blocks (at p = 17: five scalar conditions on the first block and one on the end block, besides a grid with nodes in arithmetic progression). Nothing was computed. A version of Lemma 1 for a common diagonal entry (replace J by J-gamma) may reduce these systems as in Section 2; that is where I would start.

## 6. Files and commands

Run in this directory, one core, under a minute each unless stated. `mkdir -p tmp` first.

    python3 endblock20.py 60                                                # end block of order 20, all words through length 8
    (cd tmp && PYTHONPATH=.. python3 -W ignore ../flag9.py 20 1 40)         # first blocks; writes flag20_1.json (19 instead of 20: order 19)
    python3 build20.py methods/firstblock20.json 85 NEWFILE                 # order 20, 41 stages; NEWFILE must not exist
    python3 build19.py methods/firstblock19b.json 85 NEWFILE
    python3 verify_series.py methods/order20_41.txt 20 60                   # independent test
    python3 verify_series.py methods/order19_37b.txt 19 60
    g++ -O3 -march=native -o alltrees alltrees.cpp -lquadmath; ./alltrees methods/order20_41.txt 20      # workstation, about 10 minutes
    g++ -O3 -march=native -DWIDE -o alltreesw alltrees.cpp -lquadmath; ./alltreesw methods/order19_37b.txt 19      # 20 minutes, 2 GB
    python3 linfam.py; python3 linfam.py 10                                 # node conditions of linear seeds (the second: about 2 minutes)
    python3 rigid16.py
    python3 -W ignore components.py 8 8 SEED SECONDS                        # components of the 8-stage family

Copied from `../dirk/`: `prefix, mpla, refine, endblock, core, zseeds, seed, seed10, trees, series, check_file, build19` (unchanged), `prefred` (bug fixed; only `marks` is used), `assemble` (`add_single` added). `tmp/m20_a.txt` is a faulty method (order 14, the pitfall in Section 3); do not use it. `tmp/diag2.py FIRSTBLOCK.json` (with PYTHONPATH=.) tests the two blocks separately. `tmp/zh/`: pages read.
Workstation: folder `rk_moderate_dirk2` in the home directory. All jobs have ended or were stopped by PID checked at the end with `ps`.

**To commit:** `NOTES.md`, all `*.py`, `alltrees.cpp`, `methods/` (4 files), `data/` (a copy of `../dirk/data/`, needed by `seed10.py`), `tmp/diag2.py`. Not the rest of `tmp/` and not `__pycache__`.
