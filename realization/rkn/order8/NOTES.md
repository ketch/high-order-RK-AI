# S_RKN(8): can 7 stages give order 8?

Started 2026-12-11 by one research agent (reports to the realization supervisor).
**Status: checked twice (`../../checks/rkn_order8_a/CHECK.md`, `../../checks/rkn_order8_b/CHECK.md`); both hold.** Check A re-derived
Section 2 line by line (no corrections) and checked the coverage of the runs; check B wrote its own generator (its systems equal
all 89 inputs mod 1073741789 and all 119 linear-condition inputs mod 65521), reran all 89 runs modulo a third prime,
1000000007, on its own inputs (all [1]; positive controls nonempty), and re-derived Section 2 and the N splits.
Record correction (both checks): the output file of run `sN47k2bb` mod 65521 had been truncated by a duplicate run;
check A reran it ([1] mod 65521, 91 s; `../../checks/rkn_order8_a/ws/`). [corrected, supervisor 2026-12-11]

**Labels.** [P] proved by hand here; [X] exact computation over Q; [M] computation modulo a prime; [N] numerical;
[H] hypothesis. Notation as in `../NOTES.md` Sections 0 and 3.1: A = abar (strictly lower triangular), C = diag(c),
d = weights of y' (a row), b = weights of y (a row), bhat := b - d(I-C); words, E_l, F_l, d_l = dim F_l, Ehat_k, Fhat_k,
dh_k = dim Fhat_k; nu_j := A C^j 1 - c^{j+2}/((j+1)(j+2)) (a column), rho_j := d C^j A - d p_j(C) (a row),
p_j(t) := [(1-t) - (1-t^{j+2})/(j+2)]/(j+1). START means c_1 = 0; END means c_n = 1 and b_n = 0. Throughout,
p = 8 and n = 7, and "method" means a 7-stage explicit RKN method of order 8 (for y'' = f(t, y); everything below uses
only the conditions of linear problems y'' = M(t) y, so it holds for those already).

## 1. Status (2026-12-11, end of session)

- [P] Reduction (Section 2): a 7-stage method of order 8 has bbar = b(1-c) (Lemma 6', proved from Lemmas 1-3 alone),
  and satisfies one of 41 explicit polynomial systems (branches N, S, E, SE by START/END, a forced repeated node, and
  forced eigen/rank structure). Only the conditions of linear problems y'' = M(t) y are used.
- [M] All 41 systems are empty modulo 65521 **and** modulo 1073741789 (msolve reduced Groebner basis [1]; the hardest
  branch N needed further proved case splits). So, modulo each of two primes, there is no 7-stage explicit RKN method of
  order 8, even for linear problems. This is strong evidence that **S_RKN(8) = 8**, not a proof: emptiness modulo a
  prime does not exclude solutions over Q for finitely many exceptional primes.
- [N] No 7-stage order-8 method was found in about 6,300 structured random starts (Section 3).
- Not done: certification over Q. A first test with Singular over Q is in Section 4.
- [Q] Fehlberg 1972 (NASA TR R-381) contains nothing on lower bounds; its order-7 and order-8 formulas use 9 and 11
  stages (Section 2a).

## 2. Reduction [P]

All lemmas cited are those of `../NOTES.md` (Lemmas 1, 2, 3, 5; Theorem 2), which were checked twice
(`../../checks/rkn_a`, `../../checks/rkn_b`). A 7-stage method of order 8 has the fewest stages possible (Theorem 2),
so the lemmas apply.

**Lemma 6' (analog of Lemma 6 for (8,7)) [P].** *A 7-stage method of order 8 has bhat = 0, i.e. bbar = b(1-c).*

Proof. Suppose bhat != 0. Fhat_1 = span{bhat}, so dh_1 = 1, and Lemma 1 (rows, j = 1) gives dh_3 >= 2. The cut (II)
at l = 4, k = 3 (k + l = 7 = p-1; dim Ehat_3 = 3 + 1 + dh_3 since 2k = 6 <= p-1) gives 7 >= d_4 + 4 + dh_3 >= d_4 + 6,
so d_4 <= 1. Lemma 1 (columns, j = 2) gives d_4 >= d_2 + 1, so d_2 = 0 and d_4 = 1. By Lemma 2, d_2 = 0 forces START.
Then Lemma 3(d) (2k = 6 <= p-2) improves the same cut to 7 >= d_4 + dim Ehat_3 + 1 >= 1 + 6 + 1 = 8, a contradiction.
QED. (Unlike Lemma 6 for (7,6), no spanning argument is needed. `../equality_cases.py 8 7 7` [X], which allows
dh_1 in {0, 1}, also finds dh_1 = 0 forced in all four branches.)

Hence b_7 = d_7 (1 - c_7), and END is equivalent to c_7 = 1. Also d_7 != 0: otherwise b_7 = 0 too, stage 7 is used by
nothing, and deleting it gives a 6-stage method of order 8, against Theorem 2.

**Lemma 7 (forced dimensions) [P].** With bhat = 0 (dh_1 = 0):
- neither START nor END (branch N): d_2 = d_3 = 1 and dh_2 = dh_3 = 1;
- START, not END (branch S): d_2 = 0, d_3 = d_4 = 1, dh_2 = dh_3 = 1;
- END, not START (branch E): d_2 = d_3 = 1, dh_2 = 0, dh_3 = dh_4 = 1;
- START and END (branch SE): d_2 = 0, d_3 = d_4 = 1, dh_2 = 0, dh_3 = dh_4 = 1.

Proof. Lemma 1 gives d_3 >= 1, d_4 >= d_2 + 1, dh_3 >= dh_1 + 1 = 1, dh_4 >= dh_2 + 1; Lemma 2 gives d_2 >= 1 unless
START and dh_2 >= 1 unless END. Two cuts suffice, both with k + l = 7 and both with uniqueness (2*3 <= 7):
(I) at l = 3, k = 4: 7 >= 4 + d_3 + dh_4 (+1 under END, Lemma 3(c), 2l = 6 <= p-2);
(II) at l = 4, k = 3: 7 >= d_4 + 4 + dh_3 (+1 under START, Lemma 3(d)).
N: (I) gives d_3 + dh_4 <= 3 with dh_4 >= dh_2 + 1 >= 2 and d_3 >= d_2 >= 1, so d_3 = 1 = d_2, dh_4 = 2, dh_2 = 1; (II)
gives d_4 + dh_3 <= 3 with d_4 >= d_2 + 1 = 2, so dh_3 = 1. S: (II) gives d_4 + dh_3 <= 2 with dh_3 >= 1, so d_4 = 1,
d_2 = 0, dh_3 = 1 = dh_2 (dh_2 >= 1, not END), and d_3 = 1 (1 <= d_3 <= d_4). E: mirror image of S using (I).
SE: (I) gives d_3 + dh_4 <= 2, so d_3 = dh_4 = 1, dh_2 = 0, dh_3 = 1; (II) gives d_4 + dh_3 <= 2, so d_4 = 1, d_2 = 0.
QED. `../equality_cases.py 8 7 7` [X] gives the same forced values.

**Consequences (structure equations) [P].**
- Columns, not START (N, E): F_3 = span{nu_0, C nu_0, nu_1} equals F_2 = span{nu_0} (as vectors nu_j means nu_j 1).
  The first entry of nu_0 is -c_1^2/2 != 0, so C nu_0 = c_1 nu_0 and nu_1 = (c_1/3) nu_0 (ratio of first entries).
  Equations: (c_k - c_1) nu0_k = 0, nu1_k = (c_1/3) nu0_k for all k (flag FF).
- Columns, START (S, SE): d_2 = 0 means nu_0 = 0, i.e. A1 = c^2/2 (flag START). Then F_4 = span{nu_1, C nu_1, nu_2}
  equals F_3 = span{nu_1}. c_2 != 0: if c_1 = c_2 = 0, then A1 = c^2/2 gives abar_21 = 0, stages 1 and 2 coincide and
  can be merged, leaving 6 stages, against Theorem 2. So the second entry of nu_1, -c_2^3/6, is nonzero, and
  C nu_1 = c_2 nu_1, nu_2 = (c_2/2) nu_1 (flag TF).
- Rows, not END (N, S): Fhat_3 = span{rho_0, rho_0 C, rho_1} equals Fhat_2 = span{rho_0} (bhat = 0). The last entry of
  rho_0 is -d_7 (1-c_7)^2/2 != 0 (d_7 != 0, c_7 != 1), so rho_0 C = c_7 rho_0 and rho_1 = [2 p_1(c_7)/(1-c_7)^2] rho_0
  (flag ROWS). By Lemma 5 (its proof), rho_0 is supported on {k : c_k = c_7} with entries summing to 0, so some i < 7
  has c_i = c_7.
- Rows, END (E, SE): dh_2 = 0 means rho_0 = 0 (flag END, with c_7 = 1). Fhat_4 = span{rho_1, rho_1 C, rho_2} equals
  Fhat_3 = span{rho_1}, rho_1 != 0, so rho_1 C = mu rho_1 and rho_2 = lam rho_1 for some mu, lam. The last entry of
  rho_1 is (dCA)_7 - d_7 p_1(1) = 0 - 0 = 0, so the support of rho_1 lies in {1..6}; by Lemma 5 it contains two stages
  i < j <= 6, and c_i = c_j = mu. Equations: (c_k - c_i) rho1_k = 0, rho2_k = lam rho1_k (lam a new unknown)
  (flag ROWSE<i>), and c_j = c_i.

**Corollary (the 41 systems) [P].** Every 7-stage method of order 8 satisfies the linear order conditions of order 8,
b = d(I-C), and the equations of one of the following systems:
- N_i7 (i = 1..6): FF, ROWS, c_i = c_7;
- S_i7 (i = 1..6): c_1 = 0, START, TF, ROWS, c_i = c_7;
- E_ij (1 <= i < j <= 6): c_7 = 1, END, FF, ROWSE<i>, c_i = c_j;
- SE_ij (1 <= i < j <= 6, (i,j) != (1,2)): c_1 = 0, START, TF, c_7 = 1, END, ROWSE<i>, c_i = c_j
  (SE_12 would have c_2 = c_1 = 0, excluded above).
(6 + 6 + 15 + 14 = 41.) If all 41 are empty over the complex numbers, S_RKN(8) = 8 (with Hairer's 8-stage method).

**Further case splits used for the hardest branch N [P].** In branch N, Lemma 7 also forces d_4 = 2 and dh_4 = 2
(cut (II) at l = 4, k = 3 gives d_4 <= 2, and d_4 >= d_2 + 1 = 2; dh_4 = 2 was shown in the proof of Lemma 7); in
branch S, d_5 = 2 (cut (II) at l = 5, k = 2 with Lemma 3(d): d_5 <= 7 - 3 - dh_2 - 1 = 2, and d_5 >= d_3 + 1) and dh_4 = 2;
in branch E, d_4 = 2 and dh_5 = 2 (mirror image). With v := nu_0 (N) and the structure above,
F_4 = span{v, C v, C^2 v, A v, nu_1, C nu_1, nu_2} = span{v, A v, nu_2}, of dimension 2. If A v != 0, then v and A v are
independent (A v = gamma v forces gamma = 0, since A is nilpotent), so nu_2 = al v + be A v for some al, be. Hence
either A v = 0 (case a, flag C4a) or nu_2 = al v + be A v with new unknowns al, be (case b, flag C4b). In the same way,
with w := rho_0, Fhat_4 = span{w, w A, rho_2}, and either w A = 0 (R4a) or rho_2 = ga w + de w A (R4b). The flags C5a/b
(F_5 = span{nu_1, A nu_1, nu_3} in branch S) and R5a/b (Fhat_5 = span{rho_1, rho_1 A, rho_3} in branch E) are the
analogs; they were prepared but not needed. Each system X is thus split into four cases Xaa, Xab, Xba, Xbb (column
case, row case).
Class of c_1 in N_i7 (i >= 2): either no stage k >= 2 has c_k = c_1, and then FF gives nu0_k = 0 for k >= 2 (flag
K1only), or c_k = c_1 for some k in {2..7}; if k is i or 7, then c_1 = c_i = c_7; otherwise c_k = c_1 with k in
{2..6} \ {i}. In N_17 (c_1 = c_7): either the class of c_1 is exactly {1, 7}, and then nu0_k = 0 and rho0_k = 0 for
k = 2..6 (FF and ROWS; flags NU0z23456, RH0z23456), or c_k = c_1 for some k in {2..6}.
**Inequations [P]** (Rabinowitsch variables z_m, z_m * expr = 1; flags NZ...): c_1 != 0 (N, E; the first entry of nu_0
is -c_1^2/2 != 0 because not START), c_2 != 0 (S, SE; merging argument above), c_7 != 1 (N, S), d_7 != 0 (all),
(rho_0)_i != 0 (N, S: choose i < 7 in the support of rho_0, which has at least two elements, one of them 7), and
(rho_1)_i != 0, (rho_1)_j != 0 (E, SE: i < j are two elements of the support of rho_1).

## 2a. Literature: Fehlberg, NASA TR R-381 (1972) [Q]

`literature/19720012011.pdf` (E. Fehlberg, *Classical eighth- and lower-order Runge-Kutta-Nystrom formulas with
stepsize control for special second-order differential equations*, NASA TR R-381, March 1972), read 2026-12-11 for
stage counts at orders 7 and 8. Fehlberg builds embedded pairs with a FSAL stage; every stage satisfies the row-sum
condition sum_l gamma_kl = alpha_k^2/2 (eq. (4), p. 2), i.e. A1 = c^2/2 in our notation.
- Order 8, RKN 8(9) (Section I, pp. 2-3, eqs. (3), (5)-(7)): the order-8 formula uses f_0..f_10 (11 stages), the
  order-9 companion f_0..f_11, with f_11 taken over as the next step's f_0; so 11 evaluations per step.
- Order 7, RKN 7(8) (Section II, p. 24): "nine evaluations per step, a tenth evaluation being taken over as first
  evaluation for the next step"; the order-7 formula uses f_0..f_8 (eq. (44)).
- Orders 6, 5, 4: seven, six and four evaluations per step plus a FSAL evaluation (Sections III, IV, V; Section III begins on p. 28).
- Section VI (pp. 34-35; corrected, check B) compares with Nystrom's and Albrecht's formulas only through the cost of step-doubling error
  control.
Nothing in the report concerns the least number of stages: no method of order 7 with fewer than 7 stages or of order 8
with fewer than 8, and no claim that fewer are impossible (searched the extracted text for "minimum", "least", "fewer",
"impossible", "cannot", "necessar"; the only "fewer" statements compare costs of formulas with stepsize control, abstract
and p. 24). Its stage counts (9 at order 7, 11 at order 8) are above Hairer's 7 and 8 (`../NOTES.md`, Section 1).

## 3. Computations

**Generator.** `gen8.py` (own code; uses a copy of `../rkn_trees.py`) writes the linear order conditions of order 8 (87
polynomials for 7 stages before substitutions; trees of linear problems only, option `lin`) or all of them (122,
option `full`) and the flags of Section 2, expanded, with integer coefficients reduced modulo the prime, no parentheses
(asserted). msolve: the workstation build from current source (`~/rk_msolve/inst/bin/msolve`, commit f5216f9 per the
project CLAUDE.md), `-g 2 -t 1` (reduced Groebner basis, grevlex, one thread), MemoryMax 30G, time limits 600-3600 s.
Runner `runq.sh`, job lists `queue_*.txt`, summaries `ms/summary_<prime>.log` on the workstation (copied here as
`summary_65521.log`); `status8.py` computes which of the 41 systems are settled.

**Controls.**
- `ctrl8.py` [X]: the polynomials written by `gen8.build` vanish exactly at Hairer's 8-stage order-8 method (1977,
  Table 7) and at the corrected DEP 1987b 8-stage method (both from `../methods_known/`), for `lin` (87) and `full`
  (122) and with the flags bhat0, START, END that hold there (both methods have bbar = b(1-c), c_1 = 0, A1 = c^2/2,
  c_8 = 1, rho_0 = 0). Each structure flag (START, END, FF, TF, ROWS, ROWSE, C4a/b, C5a/b, R4a/b, R5a/b) agrees at a
  random rational point with an independent direct computation in Fractions (each polynomial is a positive integer
  multiple of the intended expression). `ctrl_struct.py`: TF and R4a also hold at both 8-stage methods.
- msolve positive controls (must not give [1]): (8, 8) `lin` and `full` with bhat0, START, c_1 = 0, END, c_8 = 1 and
  Hairer's nodes fixed: reduced bases of 41 elements (not [1]); the same plus TF, R4a and inequations c_2 != 0,
  d_8 != 0: 43 elements (not [1]), `lin` and `full`.
- Consistency with the (7,6) work: my generator's E_12 and E_15 systems of `../NOTES.md` 3.9 (b = d(I-C), c_6 = 1,
  rho_0 = 0, pair) give [1] modulo 65521 as before (0 s and 172 s).

**Results modulo 65521 [M].** All 41 systems of Section 2 have reduced Groebner basis [1] modulo 65521 (no solution
over the algebraic closure of F_65521), each through at least one of the variants below (per-system detail:
`python3 status8.py summary_65521.log`). No run on a main system returned a basis other than [1]; some runs hit their
time limits (listed). Peak resident memory of a run that finished: 5.9 GB (sN37K1bb); of all runs: 9.8 GB (N17, stopped).
- SE_ij (14): plain and with inequations (zSE..), all [1], 0-156 s each.
- E_ij (15): plain or with inequations (zE..), all [1], 9-224 s; E16 (plain) and zE15 stopped at 600 s, but their other
  variant gave [1].
- S_i7 (6): with inequations (zS..), all [1], 36-579 s.
- N_i7 (6): the unsplit systems N17, N27 did not finish in 600 s (9-10 GB). Split by the rank cases (Section 2):
  cases aa, ab, ba gave [1] for every i (0-779 s). Case bb: rN17bb did not finish in 1200 s, and the same case with all
  122 order conditions (fN17bb) gave no output within its 3600 s limit; split further by the class of c_1
  (sN<i>7K1bb, sN<i>7k<k>bb for i = 2..6; tN17K17bb, tN17k<k>bb for i = 1), all [1], 20-765 s each.
So, modulo 65521, there is no 7-stage method of order 8, even for linear problems.

**Results modulo a second prime, 1073741789 [M].** For each system, the cheapest set of variants that settled it
modulo 65521 (89 msolve runs, chosen by `status8.py summary_65521.log <job lists> queue_p2nd.txt`) was rerun modulo
1073741789 (prime; coefficients reduced by gen8.py before writing). All 89 gave [1] (at most 981 s and 7.1 GB each),
so all 41 systems are empty modulo 1073741789 as well (`summary_1073741789.log`; `python3 status8.py
summary_1073741789.log` prints 41 of 41 settled). No run on a main system, for either prime, returned a basis other than
[1].

**Numerical search [N].** `rkn_ns8.jl` (copy of `../rkn_ns.jl` with a mode B0: b = d(I-C) as soft equations;
NonlinearSolve.jl LM with geodesic acceleration, all 122 order conditions, scaled residuals; success = max residual
< 1e-11), driver `batchj8.sh`, core 54, 150 s per structure mode, seed 11. Modes: B0R<i>7 (N branch), S0B0R<i>7 (S),
E0R<i><j> (E), S0E0R<i><j> (SE), with R<i><j> the soft equation c_i = c_j. Completed modes (about 290 starts each):
all 12 N and S modes, E0R12-E0R16, S0E0R13-S0E0R16, plus one 90 s test (B0R37); about 6,300 starts in all; stopped
after these to free the core for msolve (the E and SE branches were already settled modulo 65521). **No success**; best
max residual per mode between 8e-9 and 6e-4. The single near-miss (residual 7.9e-9, mode S0E0R15) has nodes
0, 0.00016, 0.311, 0.689, 0, 0.99989, 1 and coefficients up to 1.1e3: c_2 is close to c_1 = 0, the merged case
excluded in Section 2, so it looks like an approach to a degenerate (6-stage) limit [H].

## 4. Toward certification over Q

Not achieved. A test with Singular (`std`, degrevlex, over Q; `ms2sing.py`, `singq.sh`; the workstation binary
`~/rk_proofcheck/sing/bin/Singular`): the positive control (8,8) with Hairer's nodes, TF, R4a (`ctrlH88TF`) finishes at
once with a basis that is not {1}, as it should. Three of the easiest systems (SE23 and SE45 plain, and zSE13, each 0-1 s
modulo a prime with msolve) did **not** finish in 1800 s over Q (5-6 GB). So plain Groebner bases over Q in Singular are
far too slow for all 89 runs. Options: msolve's multimodular computation over Q with a certificate (not available in
msolve's `-g 2` mode, which is a single-prime answer, see the project CLAUDE.md); a hand argument for some branches;
or a certificate 1 = sum g_i f_i reconstructed from modular computations and checked exactly.

## 5. Files and reproduction

In this folder: `NOTES.md`; `gen8.py` (system generator), `rkn_trees.py` (copy of `../rkn_trees.py`), `ctrl8.py`,
`ctrl_struct.py` (controls), `status8.py` (coverage; writes the second-prime job list), `runq.sh` (msolve queue runner),
`launch8.sh`, `chain.sh`, `chain_fN17.sh` (launchers), `queue_*.txt` (all job lists), `summary_65521.log`,
`summary_1073741789.log` (msolve results), `rkn_ns8.jl`, `rkn_prog.py`, `batchj8.sh` (numerical search), `ms2sing.py`,
`singq.sh` (Singular over Q), `check_method.py` (copy, not used). No methods were found, so `methods/` is empty.
Workstation: `~/rk_rkn_o8/` (msolve inputs and outputs in `ms/`, search logs in `logs/`, Singular files in `sing/`).
Reproduce one system: `python3 gen8.py 8 7 lin 65521 X.ms <flags>` (flags from the queue files), then
`msolve -g 2 -t 1 -f X.ms -o X.out`; [1] at the end of X.out means empty modulo the prime.

## 6. What is open

1. Certification over Q of the 89 systems (or a hand argument for some branches). The SE and E systems are small
   (seconds modulo p); the N systems with the class splits take up to 13 minutes modulo p.
2. An independent check of Section 2 (Lemma 6', Lemma 7, the structure equations, the case splits) and of `gen8.py`.
