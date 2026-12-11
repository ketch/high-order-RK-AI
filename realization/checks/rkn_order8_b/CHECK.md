# Check B of `realization/rkn/order8/NOTES.md` (S_RKN(8): can 7 stages give order 8?)

2026-12-11, independent checker B (reports to the realization supervisor). I did not coordinate with checker A and did
not edit `realization/rkn/order8/`. Everything here was written for this check: `genc.py` (generator), `controls.py`,
`cmpc.py`, `cmp_controls.py` (comparison with the author's inputs), `covc.py` (coverage of the 41 systems),
`dims_c.py` (dimension vectors), `mkjobs.py`, `runc.sh` (msolve runs); logs in `logs/`.

**Labels.** [P] re-derived by hand here; [X] exact computation over Q; [M] modulo a prime; [N] numerical;
[Q] quoted (location given); [H] hypothesis.

**Notation** (as in `realization/rkn/NOTES.md` Sections 0 and 3.1 and the note's header). A 7-stage explicit RKN method
is (A, c, d, b): A = abar strictly lower triangular, C = diag(c), d = y' weights (row), b = y weights (row),
bhat = b - d(I-C). Words w in A (degree 2) and C (degree 1); Q_w = w(J^2, t)1, <f> = int_0^1 f; J* f = int_t^1 f.
nu_j = A c^j - c^{j+2}/((j+1)(j+2)) (column; v := nu_0), rho_j = d C^j A - d p_j(C) with p_j = (J*)^2 t^j (row;
w := rho_0). E_l, F_l, Ehat_k, Fhat_k, d_l = dim F_l, dh_k = dim Fhat_k as in NOTES Section 3.1. START: c_1 = 0.
END: c_7 = 1 and b_7 = 0. "[1]" means that msolve returned the reduced Groebner basis {1} (no solution over the
algebraic closure of F_p). Flag names (FF, TF, ROWS, ROWSE<i>, C4a/b, R4a/b, K1only, NZ..., R<i>_<j>) are the note's;
their polynomials are listed in the docstring of `genc.py`.

## Verdict: **holds, with two small corrections to the record** (Section 7)

Section 2 (Lemma 6', Lemma 7, the structure equations, the 41 systems, the case splits of branch N, the inequations) is
correct [P]. My own generator reproduces every msolve input of the author that uses the linear conditions, as a set of
polynomials up to scalars modulo the prime, at both primes (Section 3). With my inputs, all 89 runs give [1] modulo a
third prime, 1000000007, and the positive controls do not (Section 4) [M]. So the note's main claim (no 7-stage method of
order 8 modulo 65521 and modulo 1073741789, now also modulo 1000000007) holds as an [M] statement. As the note says,
this is not a proof over Q.

## 1. Section 2 of the note: own derivation [P] and enumeration [X]

I re-derived each step from Lemmas 1, 2, 3, 5 and Theorem 2 of `realization/rkn/NOTES.md` (checked twice there), with
p = 8, n = 7 (minimal by Theorem 2, so the lemmas apply).

- **Lemma 6' (bhat = 0).** If bhat != 0, then Fhat_1 = span{bhat}, dh_1 = 1, dh_3 >= 2 (Lemma 1, rows, j = 1); cut (II)
  at l = 4, k = 3 (k + l = 7, 2k = 6 <= 7 so dim Ehat_3 = 4 + dh_3 >= 6) gives d_4 <= 1; Lemma 1 (columns, j = 2) gives
  d_4 >= d_2 + 1, so d_2 = 0, hence START (Lemma 2); Lemma 3(d) (2k = 6 <= p - 2) adds 1 to the cut: 7 >= 1 + 6 + 1.
  Contradiction. Correct. Then d_7 != 0 (else b_7 = 0 and stage 7 is unused) and END iff c_7 = 1. Correct.
- **Lemma 7.** I checked the two cuts (I) at (l, k) = (3, 4) and (II) at (4, 3) in each branch, with the +1 of
  Lemma 3(c) (END, 2l = 6 <= 6) and Lemma 3(d) (START, 2k = 6 <= 6). All forced values are as stated, including the
  later ones used for the splits (N: d_4 = dh_4 = 2; S: d_5 = 2, dh_4 = 2; E: d_4 = 2, dh_5 = 2).
- **Enumeration [X]** (`dims_c.py`, `logs/dims_c.log`; my own code, not `equality_cases.py`): all dimension vectors
  allowed by Lemmas 1-3 and every cut with k + l <= 7 whose dimension formula is known. In every branch dh_1 = 0
  (Lemma 6'). N: d_2..d_4 = 1, 1, 2 and dh_2..dh_4 = 1, 1, 2; S: d_2..d_5 = 0, 1, 1, 2 and dh_2..dh_4 = 1, 1, 2;
  E: d_2..d_4 = 1, 1, 2 and dh_2..dh_5 = 0, 1, 1, 2; SE: d_2..d_4 = 0, 1, 1 and dh_2..dh_4 = 0, 1, 1. Same as the note.
- **Structure equations.** F_3 = span{v, Cv, nu_1}, F_4 = span{nu_1, C nu_1, nu_2} (when v = 0),
  Fhat_3 = span{w, wC, rho_1}, Fhat_4 = span{rho_1, rho_1 C, rho_2} (when w = 0) follow from the definition of F_l,
  Fhat_k (u nu_j with deg u + j + 2 <= l). The pivots used are right: v_1 = -c_1^2/2 (not START); with c_1 = 0,
  (nu_1)_2 = a_21 c_1 - c_2^3/6 = -c_2^3/6, nonzero because c_1 = c_2 = 0 would make stages 1 and 2 equal (a_21 =
  c_2^2/2 = 0) and leave 6 stages; w_7 = -d_7 (1 - c_7)^2/2 ((dA)_7 = 0); (rho_1)_7 = -d_7 p_1(1) = 0 under END. The ratios
  c_1/3, c_2/2 and 2 p_1(c_7)/(1 - c_7)^2 (p_0 = (1-t)^2/2) are correct, and Lemma 5 applies (k = 2 <= 6 for N, S;
  k = 3 <= 6 for E, SE). So FF, TF, ROWS, START, END, ROWSE<i> with c_i = c_j are as stated.
- **The 41 systems** cover every method: each method is in exactly one branch, and i (resp. i < j) can be chosen in the
  support of w minus {7} (resp. of rho_1), which gives c_i = c_7 (resp. c_i = c_j) and the inequations NZr0_i
  (resp. NZr1_i, NZr1_j). SE_12 is excluded correctly (c_2 = c_1 = 0). 6 + 6 + 15 + 14 = 41. Correct.
- **Inequations.** NZc1 (N, E: not START), NZc2 (S, SE), NZ1-c7 (N, S: not END, with b = d(I-C)), NZd7 (all),
  NZr0_i, NZr1_i, NZr1_j: all justified.

## 2. Case splits of branch N (item 4 of the brief) [P]

- **Rank cases.** In N, F_4 = span{v, Cv, C^2 v, Av, nu_1, C nu_1, nu_2} = span{v, Av, nu_2} (FF), of dimension
  d_4 = 2. If Av != 0, then v, Av are independent (Av = gamma v gives A^m v = gamma^m v, so gamma = 0 by nilpotency), so
  nu_2 = al v + be Av: case C4b. Otherwise Av = 0: case C4a (no relation for nu_2 is added, which is weaker but valid).
  Rows: Fhat_4 = span{w, wC, wC^2, wA, rho_1, rho_1 C, rho_2} = span{w, wA, rho_2} (ROWS), dh_4 = 2; the same argument
  gives R4a (wA = 0) or R4b (rho_2 = ga w + de wA). The four cases aa, ab, ba, bb are exhaustive.
- **Class of c_1 in N_i7, i >= 2.** Either c_k != c_1 for all k in {2..7}, and then FF ((c_k - c_1) v_k = 0) gives
  v_k = 0 for k = 2..7 (K1only); or c_k = c_1 for some k: k in {i, 7} gives the classes {1, i, 7} (job k7), and
  k in {2..6} minus {i} gives c_k = c_1 besides c_i = c_7 (jobs k<k>). Exhaustive; further coincidences of nodes are
  solutions of these systems, not excluded by them.
- **N_17.** Either the class of c_1 = c_7 is exactly {1, 7}, and then FF gives v_k = 0 and ROWS ((c_k - c_7) w_k = 0)
  gives w_k = 0 for k = 2..6 (NU0z23456, RH0z23456); or c_k = c_1 for some k in 2..6. Exhaustive.
- **Coverage [X]** (`covc.py`, my own case lists, read from the job flags, not from the job names; a job counts for a
  case if its stage partition by node pairs is the case's and its flags are the case's flags plus only justified
  inequations). With the author's results: 41 of 41 systems settled modulo 1073741789 (summary log and the raw output
  files, `logs/cov_author_1073741789.log`, `logs/cov_author_outfiles_1073741789.log`) and modulo 65521 (summary log,
  `logs/cov_author_65521.log`). With the raw output files modulo 65521, 40 of 41 (see Section 7, item 2).

## 3. Own generator and comparison with the author's inputs [X]

**Generator.** `genc.py` builds the word conditions from the definitions (columns w1 right to left; Q_w by exact double
integration of polynomials in t with Fractions; sympy sparse polynomial ring over QQ for the unknowns), substitutes
b = d(I-C) and the node classes (union-find over the pairs, then values), and adds the flags. It does not use `gen8.py`
or `rkn_trees.py`. msolve inputs: denominators cleared, coefficients reduced modulo the prime, no parentheses, no minus
signs (asserted).

**Controls** (`controls.py`, `logs/controls.log`) [X]: 54 d- and 33 b-conditions at p = 8 (87, as in the note);
p_j = (J*)^2 t^j equals the note's closed form for j = 0..4. Hairer 1977 Table 7 and the corrected DEP 1987b 8-stage
method (`realization/rkn/methods_known/`) satisfy bbar = b(1-c), c_1 = 0, c_8 = 1, b_8 = 0 exactly, and every
polynomial vanishes exactly at both for the flags none, bhat0, and bhat0,START,END,c1=0,c8=1 (101 polynomials); also with
TF and R4a added (119), as the note's `ctrl_struct.py` says. Changing a_53, d_4 or c_6 by 1/1000 makes 72, 53, 76 of
the 87 conditions nonzero. Hairer's (7,7) method (20 digits) has residual 6e-21 at p = 7 and 8.7e-6 at p = 8 [N].

**Comparison** (`cmpc.py`, `logs/cmp_author_all.log`; author files read on the workstation in `~/rk_rkn_o8/ms/`).
For each author input `NAME_PRIME.ms` with option `lin`, my input for the same (p, n, flags) is written at the same
prime and the two are compared as sets of polynomials up to nonzero scalars modulo the prime; the auxiliary unknowns
(al, be, ga, de, lam, z1..z4) are allowed to be renamed and rescaled, but must be so consistently over the system.
Also checked: no parentheses, prime on line 2, all coefficients in [0, p), flags in the `.gen` file equal to the queue.
- modulo 1073741789: **all 89** inputs of the note's second-prime runs are the same as mine;
- modulo 65521: **all 119** `lin` inputs there are the same as mine: 117 of (8,7) systems (the 26 main systems that
  were run without inequations, z-variants, rank cases rN, class splits sN, tN) and the two (7,6) consistency inputs
  eqv76E12, eqv76E15. No auxiliary unknown needed renaming or rescaling;
- the two positive-control inputs (ctrlH88lin, ctrlH88TF) differ only because the author imposes c_2..c_7 as
  equations c_k - q rather than substituting them; with my option `valeq` (the same convention) they are the same
  (`cmp_controls.py`, `logs/cmp_author_controls.log`);
- not compared: the three `full` inputs (fN17bb, ctrlH88full, ctrlH88TFfull); my generator writes only the linear
  conditions, and none of these is used for the claim.
So no difference was found between the author's systems and my own reading of Section 2.

## 4. msolve at a third prime, 1000000007, with my inputs [M]

My inputs (`mkjobs.py`: the 89 jobs of `queue_p2nd.txt`, written by `genc.py` modulo 1000000007, plus four positive
controls); current-source msolve `~/rk_msolve/inst/bin/msolve` (prints 0.11.0), `-g 2 -t 1`, one process per core on
workstation cores 19, 20, 23, 54 (`taskset`), `systemd-run --user --scope -p MemoryMax=30G -p MemorySwapMax=0`, limit
3600 s (`runc.sh`; `logs/ms_summary_1000000007.log`, `logs/results_1000000007.txt`).

| family | runs | result | time per run | peak resident memory |
|---|---|---|---|---|
| E, zE | 4 + 11 | all [1] | 11-311 s | <= 2.3 GB |
| SE, zSE | 6 + 8 | all [1] | 0-28 s | <= 0.9 GB |
| zS | 6 | all [1] | 38-622 s | <= 6.2 GB |
| rN (rank cases aa, ab, ba) | 18 | all [1] | 1-864 s | <= 5.4 GB |
| tN17 (class splits of N17 bb) | 6 | all [1] | 28-413 s | <= 4.3 GB |
| sN (class splits of N_i7 bb, i = 2..6) | 30 | all [1] | 27-1045 s | <= 7.1 GB |
| positive controls pcH88, pcH88TF, pcD88, pcD88TF ((8,8), START, END, Hairer's or DEP's nodes; TF, R4a, c_2 != 0, d_8 != 0 in the TF variants) | 4 | **not [1]**: bases of 35, 37, 35, 37 elements | 0 s | < 0.1 GB |

All 93 runs ended normally (rc 0, none at the time limit); 3.7 core-hours in all; largest run sN37k4bb (1045 s),
largest memory sN37K1bb (7.1 GB). The pcH88TF basis is linear in the unknowns with one free parameter (a_84), and every
basis element of the form x - const in pcH88 agrees with Hairer's method reduced modulo 1000000007 (10 of 10).
Coverage with my results (`covc.py`, `logs/cov_mine_1000000007.log`): **41 of 41 systems settled modulo 1000000007**.
So, modulo a third prime and with independently generated inputs, there is no 7-stage explicit RKN method of order 8
for linear problems [M].

## 5. Fehlberg 1972 (`literature/19720012011.pdf`), spot check of Section 2a [Q]

Text extracted with pdftotext (OCR layer of the scan); page numbers are those printed at the foot of each page
(printed page = PDF page - 8).
- p. 2, eq. (4): the row-sum condition sum_lambda gamma_{kappa lambda} = alpha_kappa^2/2. Confirmed.
- pp. 2-3, eqs. (3), (5)-(7): stages f_0..f_11; the eighth-order x and xdot use f_0..f_10 (sums to 10 in (5)), the
  ninth-order x uses f_0..f_11, and (7) sets gamma_{11,lambda} = c_lambda, alpha_11 = 1 so that f_11 is the next step's
  f_0. Confirmed: 11 evaluations per step for the order-8 formula.
- p. 24 (Section II): the quoted sentence on nine evaluations per step plus a tenth taken over is there; eq. (44): the
  order-7 x and xdot use f_0..f_8. Confirmed.
- Sections III, IV, V: seven, six and four evaluations per step plus one taken over (pp. 28, 30, 32). Confirmed;
  Section III begins on p. 28.
- Section VI: compares with Nystrom's and Albrecht's formulas only through the cost of step-doubling stepsize control.
  Confirmed, but it is on **pp. 34-35**, not pp. 33-34 (p. 33 is the end of Section V; Section VI begins at the top of
  p. 34 and its comparison paragraph ends on p. 35, where Section VII begins).
- A search of the extracted text for minim, lowest, smallest, at least, possible, impossib, cannot, least, optimal,
  lower bound finds only "It is possible to obtain" (p. 27, about coefficients); "fewer" occurs only in the cost
  comparisons of the abstract and p. 24. So I agree that the report says nothing about the least number of stages
  (with the caveat that the OCR text has errors).

## 6. Other statements checked

- The note's counts (87 linear conditions; 122 with all SN-trees = 79 + 43 from the tree numbers 1, 1, 2, 3, 6, 10, 20,
  36 of `../NOTES.md`) agree with mine (87 computed; 122 by arithmetic only).
- The author's summaries: no run of a main system returned a basis other than [1] at either prime; the runs with
  nonzero return codes are exactly those the note lists as stopped (N17, N27, zE15, E16, rN17bb at their limits;
  fN17bb without output) plus two duplicate runs stopped by the author (sN47K1bb modulo 65521 and sN47k5bb modulo
  1073741789; each also has a run with [1]).
- Positive controls modulo 65521 in the author's files: 41 and 43 elements, as stated.

## 7. Corrections

1. Section 2a: Section VI of Fehlberg's report is on pp. 34-35, not pp. 33-34 (Section 5 above).
2. Record of the run sN47k2bb modulo 65521 (one of the six class splits of N47 case bb): `summary_65521.log` records
   [1] (96 s), but the output file `~/rk_rkn_o8/ms/sN47k2bb_65521.out` is now **empty**. Its `.log` shows a second
   msolve run of the same job (started by another queue at 16:58:27, when `runq.sh` saw an empty output file because
   the first run had not yet finished; it truncated the output file and was stopped by signal 15 after 57 s), and the
   summary line of the first run lacks the `.gen` text, which the second run was rewriting at that moment. So, at
   65521, the [1] for this case rests on the summary line alone; at 1073741789 (author) and 1000000007 (mine) the
   output files exist and are [1]. This does not change any result. Suggested wording: none needed in the note, but the
   output file should not be cited as evidence; rerunning that job modulo 65521 (about 100 s) would restore it.

No mathematical error was found.

## 8. Files and reproduction

- Here: `genc.py`, `controls.py`, `cmpc.py`, `cmp_controls.py`, `covc.py`, `dims_c.py`, `mkjobs.py`, `runc.sh`, `NOTES.md`
  (pointer to this file), `CHECK.md`; `logs/`: `controls.log`, `dims_c.log`, `cmp_author_all.log`,
  `cmp_author_controls.log`, `cov_author_*.log`, `cov_author_outfiles_*.log`, `cov_mine_1000000007.log`, `mkjobs.log`,
  `ms_summary_1000000007.log`, `results_1000000007.txt`. No methods were found (`methods/` is empty).
- Workstation folder `~/rk_chk_o8b/`: my inputs (`mine/` at the author's primes, `mine_p3/` at 1000000007), outputs
  `out/`, msolve logs `logs/`, PIDs `pids_workers.txt`, `pids_msolve.txt`. All jobs have finished.
- Reproduce: `python3 controls.py`; `python3 dims_c.py`; on the workstation `python3 cmpc.py ~/rk_rkn_o8/ms mine
  queues/queue_*.txt`; `python3 mkjobs.py queues/queue_p2nd.txt mine_p3 1000000007 jobs_p3.txt`, `echo 1 > next.txt`,
  then `./runc.sh CORE jobs_p3.txt` on each core; `python3 covc.py queues/queue_*.txt -- out:1000000007`.
