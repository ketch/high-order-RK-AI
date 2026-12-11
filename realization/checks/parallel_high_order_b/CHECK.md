# Check B of `realization/parallel/high_order/NOTES.md`: the new methods and the survey numbers

Date: 2026-12-11. Independent checker B (the other checker works separately). Scope given by the realization
supervisor: (1) the 11 exact rational tableaux in `realization/parallel/high_order/methods/` (order, depth, width,
stage count, reducibility), which give the claimed bounds S_dep(p) <= 32, 37, 41, 51, 57, 65, 71, 83, 92 for
p = 12..20; (2) depth and least width of 10 stored record methods (Section 2.1 of the notes); (3) the copies in
`search/solutions/`. All code here is my own (nothing imported from the author's folder or from
`realization/parallel/check_method.py` or `realization/nonlinear/build`). Workstation folder: `rk_check_parho_b`.

**Labels.** [X] exact computation over Q; [M] computation modulo primes; [N] numerical; [P] proved here;
[Q] quoted (location given); [H] judgment.

**Notation** (the author's, NOTES.md Section 0). (A, b): an explicit Runge-Kutta tableau with s stages, c = A1.
Stage i *depends on* stage j < i if a_ij != 0. *Level*: level(1) = 0, level(i) = 1 + max level over the stages
i depends on. *Depth* d = 1 + max level. A *schedule in D steps* puts stage 1 at step 0 and each other stage at a
step in 1..D-1 strictly after every stage it depends on; its *width* is the largest number of stages at one step;
**W(D)** = least width over schedules in D steps. S_dep(p) = least number of stages of a method of classical
order p and depth p. GBS(2,...,2r) / oddGBS(1,3,...,2r-1) = Gragg-Bulirsch-Stoer extrapolation of the midpoint rule
with even / odd step numbers, without smoothing. For a rooted tree t: |t| its order, gamma(t) its density,
Phi(t) = b . Psi(t) its elementary weight (Psi(leaf) = 1, Psi([t_1,...,t_m]) = product over k of A Psi(t_k),
componentwise). Classical order p means gamma(t) Phi(t) = 1 for all t with |t| <= p.

## Verdict

**Everything I checked agrees with the notes. No errors found in the numbers; one small correction to a remark
(the size of the rounding-noise entries).**

1. **Order.** All 11 tableaux have classical order exactly p as labelled:
   - p = 10, 12 (both), 13, 14, 15, 16, 17: **every rooted tree through order p holds exactly over Q [X]**, by
     reduction modulo primes with a proved height bound (Section 2), and the bushy tree of order p+1 fails
     exactly over Q [X]. For p = 16 and 17 this upgrades the notes' [M]+[N] to [X].
   - p = 18, 19, 20: **every rooted tree through order p (2.7, 7.4 and 20.2 million trees) holds modulo 5, 4 and
     3 primes [M]**, and the bushy tree of order p+1 fails exactly over Q [X] (so the order is at most p [X]).
2. **Depth, width, stages, reducibility [X; graph computation on the exact zero pattern].** For all 11 tableaux:
   stage count = file name; depth = file name (= p for the nine depth-p methods); W(D) for D = depth..depth+4
   equal to the notes' table (Section 5.1) in all 55 entries, each one with an explicit schedule (checked) and a
   proof of optimality (window counting bound or an infeasible integer program, confirmed by a second integer-program
   formulation); no dead stages, no zero rows, no two equal rows of A, and no Dahlquist-Jeltsch reduction (the
   coarsest partition with equal class row sums has s classes). The GBS-family widths in parentheses in the same
   table (55 entries) and the stage counts 37, 43, 50, 57, 65, 73, 82, 91, 101 of GBS/oddGBS at depth 12..20 agree too.
   Hence **S_dep(p) <= 32, 37, 41, 51, 57, 65, 71, 83, 92 for p = 12..20: [X] for p = 12..17, [X] for depth and
   stages and [M] for the order at p = 18..20.**
3. **Survey (10 record methods, orders 9-33) [X for the graph part, on the stored decimal tableaux].** All 90 numbers
   (effective stages, depth with threshold 0 and 1e-40, largest level, W at d, d+2, d+5, d+10, least D with W = 2)
   agree with `table_records.md`. Correction to the remark in NOTES.md Section 2.1 ("entries of size 1e-90 to 1e-100
   ... rounding noise of exact zeros"): the noise entries are 1e-92..1e-110 at orders 31 and 33, but 1e-126..1e-261
   at order 14, 1e-228..1e-240 at order 16 and 1e-221 down to below 1e-308 at order 18. The conclusion is unchanged:
   in all 10 files the depth is the same for every threshold from 1e-80 to 1e-20 (Section 4).
4. **Copies.** The 11 files `search/solutions/s*_parpipe_d*.txt` are byte-for-byte identical to the files in
   `methods/` [X, `cmp` and md5].

## 1. What was run

| item | code (this folder) | where | log |
|---|---|---|---|
| tree enumeration, elementary weights mod q | `trees.py` | | |
| order check (CRT exact, or modulo primes) | `ordercheck.py` | workstation, cores 16, 17 | `logs/crt_*.log`, `logs/mod_*.log` |
| exact GBS / oddGBS tableaux (controls) | `gbs.py` | | |
| depth, W(D), schedules, reducibility | `graph.py`, `methods_graph.py` | laptop, 1 s | `logs/methods_graph.jsonl` |
| second integer-program formulation | `graph_xcheck.py` | laptop, 3 s | `logs/graph_xcheck.log` |
| GBS-family widths and stage counts | `gbs_family.py` | laptop | `logs/gbs_family.log` |
| survey of 10 record methods | `survey_b.py` | laptop, 4 s | `logs/survey_b.jsonl` |
| tableau reader (exact Fractions; decimals read as exact decimals) | `rkio.py` | | |

## 2. Order conditions over Q by reduction modulo primes [P for the argument, X for the result]

**Trees.** `trees.py` enumerates rooted trees by the unique decomposition t = u o r (u = the largest child of the
root in the index order, r = t without that child, all children of r <= u). The counts by order agree with OEIS
A000081 through order 20 (asserted in the code); the trees through order 11 are pairwise non-isomorphic (canonical
forms, 3047 distinct); gamma agrees with the recursive definition on 200 random trees.

**Evaluation modulo q.** For a prime q < 2^26 not dividing any denominator: Psi(u o r) = (A Psi(u)) * Psi(r)
componentwise, Phi = b . Psi, all mod q; matrix products in float64 with A split in 13-bit halves (every partial
sum < 2^46, so exact). Per-tree values agree with exact Fraction evaluation on 60 random trees of order <= 8 of
`s23_p10_d11`, and the failure counts by order agree with an exact Fraction count for a perturbed GBS tableau.

**Height bound [P].** Let LA, Lb be the lcm of the denominators of the entries of A and of b. For a tree t with
|t| = k <= p, Phi(t) is a sum of products of one entry of b and k-1 entries of A, so
N_t := LA^(k-1) Lb (gamma(t) Phi(t) - 1) is an integer. Since |Psi_i(t)| <= ||A||_inf^(k-1) (induction on t) and
gamma(t) <= k!, |N_t| <= Nmax := LA^(p-1) Lb (p! ceil(||b||_1) max(1, ceil(||A||_inf))^(p-1) + 1) (each factor is
monotone in k). For a prime q not dividing LA Lb, N_t = 0 mod q iff gamma(t) Phi(t) = 1 mod q. If this holds for
distinct primes with product Q > Nmax, then Q divides N_t and |N_t| < Q, so N_t = 0, i.e. the condition holds over
Q. The code uses primes below 2^26, skips primes dividing LA Lb, and stops when the sum of log2 q exceeds
bits(Nmax) + 8. For p = 17 the primes were split between two jobs by parity of their index in the list of eligible
primes; each job needed more than bits(Nmax)/2 + 8 bits, so the union exceeds bits(Nmax) + 16.

**Controls.** Positive: RK4 (order exactly 4: no failure through 4, all 9 trees of order 5 fail); exact GBS(2,4,6),
GBS(2,...,8), GBS(2,...,10), GBS(2,...,12) (order exactly 2r [Q: Hairer, Norsett, Wanner, Solving ODEs I,
Section II.9]): all pass, all trees of order 2r+1 fail; the CRT run on GBS(2,...,12) passes; oddGBS(1,...,2r-1)
for orders 9..15 has order exactly 2r-1 modulo q (`logs/gbs_family.log`). Negative: `s32_p12_d12` with b_10 += 1e-7,
b_11 -= 1e-7 fails at the first prime from order 2 on (`logs/crt_negcontrol_s32.log`).

**Results** (workstation, one core per job; logs in `logs/`; the launch scripts are in `workstation/`):

| file | p | trees through p | bits(LA), bits(Lb) | bits(Nmax) | primes | result | time, peak memory |
|---|---|---|---|---|---|---|---|
| `s23_p10_d11` | 10 | 1205 | 1592, 318 | 14856 | 572 | [X] all hold | 0:00.62, 37 MB |
| `s30_p12_d14` | 12 | 7813 | 5793, 688 | 64664 | 2488 | [X] all hold | 0:08.81, 47 MB |
| `s32_p12_d12` | 12 | 7813 | 2676, 572 | 30349 | 1168 | [X] all hold | 0:04.37, 48 MB |
| `s37_p13_d13` | 13 | 20299 | 3631, 733 | 44624 | 1717 | [X] all hold | 0:16.48, 74 MB |
| `s41_p14_d14` | 14 | 53272 | 8085, 1088 | 106539 | 4099 | [X] all hold | 1:51.47, 144 MB |
| `s51_p15_d15` | 15 | 141083 | 5181, 553 | 73866 | 2842 | [X] all hold | 5:23.72, 339 MB |
| `s57_p16_d16` | 16 | 376464 | 7705, 1232 | 117471 | 4519 | [X] all hold | 29:38.02, 714 MB |
| `s65_p17_d17` | 17 | 1011311 | 8645, 1260 | 140293 | 5398 | [X] all hold (2 jobs, 140342 bits) | 52:46.80 + 54:30.92, 1171 MB / 841 MB |
| `s71_p18_d18` | 18 | 2732470 | 15755, 1309 | (not used) | 5 | [M] all hold mod 5 primes | 0:24.18, 2285 MB |
| `s83_p19_d19` | 19 | 7421146 | 19866, 1527 | (not used) | 4 | [M] all hold mod 4 primes | 0:46.49, 2632 MB |
| `s92_p20_d20` | 20 | 20247374 | 15219, 1299 | (not used) | 3 | [M] all hold mod 3 primes | 1:43.70, 6588 MB |

Order p+1 (every file): the bushy tree, b . c^p = 1/(p+1), fails exactly over Q (value of the difference in the
logs) [X]. Modulo the first prime, all trees of order p+1 fail for p = 10..16 and 18, and all but 2 of the 1,721,159
trees of order 18 fail for p = 17 (not computed for p = 19, 20).

The same CRT run at p = 18, 19, 20 would need about 10, 35 and 80 core-hours with this code (from the time per prime
above) [H, estimate]; not done. For p = 18..20 the result is therefore [M]: a wrong condition would have to be a nonzero
rational whose numerator is divisible by each of the 3-5 primes used.

## 3. Depth, width, stage count, reducibility of the 11 tableaux [X]

`graph.py`: dependencies from exact nonzero entries; levels; E_i = max(1, level_i), L_i = D-1-(longest chain
after i) as the window of stage i; lower bound max over windows [a, b] of ceil(#{i: E_i >= a, L_i <= b}/(b-a+1));
upper bound by earliest-deadline-first list scheduling; where they differ, a 0/1 integer program
(scipy `milp`) finds the least W (feasible schedule at W extracted and checked by `check_schedule`, W-1
infeasible). `graph_xcheck.py` re-decides "W feasible, W-1 infeasible" with a different 0/1 formulation
(cumulative "done by step t" variables): 55 of 55 agree. Control: GBS(2,...,12) gives depth 12, W(12) = 4,
W(13..16) = 3 (= ceil((s-1)/(D-1)), the McNaughton value of the notes [Q]).

Status: (b) = the window lower bound equals the list-scheduling width; (ilp) = the integer program found a schedule
of width W and proved W-1 infeasible. Last column: number of dead stages / stages i > 1 with a zero row / pairs of
equal rows of A / number of classes of the coarsest Dahlquist-Jeltsch partition (s = irreducible in that sense).

| file | s | depth | level profile | W(d), ..., W(d+4) (status) | notes' table | dead / zero rows / equal rows / DJ classes |
|---|---|---|---|---|---|---|
| `s23_p10_d11` | 23 | 11 | 1 1 2 3 6 3 2 2 1 1 1 | 5 (b), 3 (b), 3 (b), 3 (ilp), 2 (b) | agrees | 0 / 0 / 0 / 23 |
| `s30_p12_d14` | 30 | 14 | 1 1 2 2 1 3 6 4 3 2 2 1 1 1 | 5 (b), 4 (b), 3 (b), 3 (b), 3 (ilp) | agrees | 0 / 0 / 0 / 30 |
| `s32_p12_d12` | 32 | 12 | 1 1 2 3 4 5 5 4 3 2 1 1 | 5 (b), 4 (ilp), 3 (b), 3 (b), 3 (b) | agrees | 0 / 0 / 0 / 32 |
| `s37_p13_d13` | 37 | 13 | 1 1 2 3 4 5 6 4 3 3 3 1 1 | 6 (b), 5 (ilp), 4 (ilp), 3 (b), 3 (b) | agrees | 0 / 0 / 0 / 37 |
| `s41_p14_d14` | 41 | 14 | 1 1 2 3 4 5 6 4 2 3 3 3 3 1 | 6 (b), 5 (ilp), 4 (ilp), 3 (b), 3 (b) | agrees | 0 / 0 / 0 / 41 |
| `s51_p15_d15` | 51 | 15 | 1 1 2 3 4 5 6 7 6 5 4 3 2 1 1 | 7 (b), 6 (ilp), 5 (ilp), 4 (b), 4 (b) | agrees | 0 / 0 / 0 / 51 |
| `s57_p16_d16` | 57 | 16 | 1 1 2 3 4 5 6 7 6 5 5 5 3 2 1 1 | 7 (b), 6 (ilp), 5 (ilp), 4 (b), 4 (b) | agrees | 0 / 0 / 0 / 57 |
| `s65_p17_d17` | 65 | 17 | 1 1 2 3 4 5 6 7 8 6 5 5 5 3 2 1 1 | 8 (b), 7 (ilp), 6 (ilp), 5 (ilp), 4 (b) | agrees | 0 / 0 / 0 / 65 |
| `s71_p18_d18` | 71 | 18 | 1 1 2 3 4 5 6 7 8 6 4 5 5 5 5 2 1 1 | 8 (b), 7 (ilp), 6 (ilp), 5 (ilp), 5 (ilp) | agrees | 0 / 0 / 0 / 71 |
| `s83_p19_d19` | 83 | 19 | 1 1 2 3 4 5 6 7 8 9 8 7 6 5 4 3 2 1 1 | 9 (b), 8 (ilp), 7 (ilp), 6 (ilp), 5 (b) | agrees | 0 / 0 / 0 / 83 |
| `s92_p20_d20` | 92 | 20 | 1 1 2 3 4 5 6 7 8 9 9 8 7 6 5 4 3 2 1 1 | 9 (b), 8 (ilp), 7 (ilp), 6 (ilp), 5 (b) | agrees | 0 / 0 / 0 / 92 |

The column "max abs a, b" of the notes' table also agrees (1.1e5, 2.4e9; ...; 1.9e20, 1.4e14). The remark "only
`s41_p14_d14` improves on the GBS family in width (3 processors at D = 17, GBS 4)" agrees with both tables.
The counting bound column uses S_lb(p) of `figures/lower_bounds.txt` [Q]; ceil((S_lb - 1)/(D - 1)) at D = depth gives
2 for p = 10..17 and 3 for p = 18..20, as in the notes (S_lb(10) = 15 taken from the notes' Pareto table).

## 4. Survey of 10 record methods [X for the graph computation on the stored decimal tableaux]

Files: the records of orders 9, 12, 14, 16, 18, 20, 24, 28, 31, 33 from `records.txt` of the author. Values read as
exact decimals; |x| <= tol counts as zero; dead stages (b_i = 0 and no live stage depends on them, same tol) removed.
My numbers equal the notes' row in every column (`logs/survey_b.jsonl`, field "agree"):

| p | s | depth tol 0 / 1e-40 | max level | W(d), W(d+2), W(d+5), W(d+10) | least D with W = 2 | depth for tol = 1e-80, 1e-60, 1e-40, 1e-20, 1e-10 | sizes of entries below 1e-10 (log10 ranges) |
|---|---|---|---|---|---|---|---|
| 9 | 13 | 13 / 13 | 1 | 1, 1, 1, 1 | 13 | 13, 13, 13, 13, 13 | none |
| 12 | 19 | 16 / 16 | 2 | 2, 2, 1, 1 | 16 | 16, 16, 16, 16, 16 | none |
| 14 | 25 | 22 / 20 | 2 | 2, 2, 1, 1 | 20 | 20, 20, 20, 20, 20 | 24 entries, 1e-126..1e-261 |
| 16 | 31 | 28 / 24 | 3 | 3, 2, 2, 1 | 25 | 24, 24, 24, 24, 24 | 26 entries, 1e-228..1e-240 |
| 18 | 39 | 36 / 28 | 3 | 3, 2, 2, 2 | 29 | 28, 28, 28, 28, 28 | 117 entries, 1e-221..1e-233 (+25 below 1e-308) |
| 20 | 47 | 41 / 41 | 2 | 2, 2, 2, 1 | 41 | 41, 41, 41, 41, 41 | 1 entry, 1e-11 |
| 24 | 65 | 50 / 50 | 3 | 3, 3, 2, 2 | 53 | 50, 50, 50, 50, 50 | 5 entries, 1e-11..1e-14 |
| 28 | 88 | 60 / 60 | 4 | 4, 4, 3, 2 | 67 | 60, 60, 60, 60, 60 | 79 entries, 1e-11..1e-18 |
| 31 | 107 | 82 / 75 | 4 | 4, 4, 3, 2 | 84 | 75, 75, 75, 75, 74 | 95 entries, 1e-11..1e-110 |
| 33 | 122 | 91 / 80 | 5 | 5, 4, 3, 2 | 90 | 80, 80, 80, 80, 77 | 112 entries, 1e-11..1e-110 |

Threshold: from tol = 1e-80 to 1e-20 the depth does not change in any of the 10 files; tol = 0 counts the noise
entries (depth larger by 2, 4, 8, 7, 11 at p = 14, 16, 18, 31, 33); tol = 1e-10 removes real entries at orders 31 and
33 (depth 74 and 77, with 1 and 3 dead stages). The gap between noise and the smallest real entries is
1e-126 / (none below 1e-10) at p = 14, 1e-93 / 1e-25 at p = 31, 1e-92 / 1e-29 at p = 33 [X for the sizes; H that
the tiny ones are noise of exact zeros, as the notes say]. Not checked: the other 14 rows of the notes' table and
the orders of the stored methods (taken from FINDINGS by the notes too).

## 5. Not checked

The asymptotic statements (Sections 3.2-3.3), the modular scan tables (3.4, 3.6 beyond the 11 stored methods), the
Pareto table entries marked T that come from builds modulo P without stored tableaux, and Section 5.2.

## 6. Reproduce

On a machine with numpy, scipy (>= 1.9) and sympy, in this folder:
`python3 methods_graph.py > logs/methods_graph.jsonl; python3 graph_xcheck.py; python3 gbs_family.py;
python3 survey_b.py`; order checks: `python3 ordercheck.py FILE p crt` (exact, p <= 17 within 2 core-hours) or
`python3 ordercheck.py FILE p mod K [--no-p1]` (K primes; p = 20 needs about 7 GB with `--no-p1`).
