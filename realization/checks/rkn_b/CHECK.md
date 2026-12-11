# Check B of realization/rkn/NOTES.md (explicit RKN methods, least number of stages)

Date: 2026-12-11. Checker B. NOTES.md was not edited. All code in this folder was written from the statements in NOTES.md
before I read any of the author's code; the only author file I opened afterwards is `exact65.py` (to see what "two-parameter
family" means, item 2). Computations ran on the workstation (`~/rk_chk_rkn_b/`, cores 17 and 18).

Labels: **[P]** re-derived by hand; **[X]** exact computation over Q; **[M]** modulo a prime (msolve, current-source build
`~/rk_msolve/inst/bin/msolve`, coefficients reduced modulo the prime, no parentheses in the input); **[N]** numerical
(mpmath, 60-80 digits); **[Q]** from a source I opened.

Notation as in NOTES.md: abar = A (strictly lower), c, d = weights of y', b = weights of y (bbar in HNW),
bhat = b - d(I - C). "Word conditions" = the conditions of linear problems y'' = M(t) y (caterpillar trees).

## Verdict

**Holds, with corrections of wording.** Every item I was asked to check came out as stated:

1. All 13 stored methods (and Nystrom's two methods transcribed from HNW) have exactly the claimed order, by two independent
   checks; the next order fails in every case.
2. The exact order-6, 5-stage methods have order exactly 6 [X]; the family is two-parameter (c_2, c_4) except on an
   exceptional set, which NOTES.md does not mention (correction 1). I found no published 5-stage order-6 method, but there
   are published 6-stage FSAL order-6 pairs that the literature calls "five stages (effectively)"; NOTES.md should mention
   them (correction 2).
3. Theorem 2: my re-derivation of the counting and of Lemmas 1-3 found no gap [P]; (p, p-2) is empty for p = 4..8 with the
   word conditions modulo two primes [M] (p = 8 modulo one prime), also for generalized tableaux (free column eta) at
   p = 6, 7 [M]; the word conditions are necessary for linear problems (rank test, [N]).
4. Theorem 3: the identity holds [X]; the stated inequality gives exactly 57 at p = 57, 116 at p = 100, 310 at 200,
   3522 at 1000, and the ratio tends to 1/(3 * 2^{3/2}) = 0.11785 [X]. I did not check the proof of Theorem 3 in full.
5. Lemma 6: the proof is correct given Theorem 2 for generalized tableaux, which needs one extra sentence (correction 3);
   the generalized (7, 5) case it needs is empty modulo two primes [M]. My direct modular tests ((7, 6) with
   bbar_i != b_i(1-c_i)) did not finish within 45 minutes and 32 GB, so they neither confirm nor contradict the lemma.
   Side result: the analogous statement for (6, 5) holds modulo 65521 [M].

Details follow.

## 1. Own order checker (`rknb.py`, `valid_trees.py`, `run_orders.py`)

Two independent checks:
- **(T) trees.** My own derivation: f(Y_i) = sum over fat-rooted trees u = (k leaves; fat subtrees u_1..u_m) of
  h^{rho(u)-1} Phi_i(u) F(u)/sigma(u), Phi(u) = c^k * prod A Phi(u_l); the exact solution gives the same recursion with
  c -> t, A -> J^2 (J = integration from 0); comparing y'(h) = y'_0 + h int_0^1 f and y(h) = y_0 + h y'_0 +
  h^2 int_0^1 (1-t) f gives d.Phi(u) = int q_u (rho <= p) and b.Phi(u) = int (1-t) q_u (rho <= p-1). Own tree
  generator. Number of trees of orders 1..12: 1, 1, 2, 3, 6, 10, 20, 36, 72, 137, 275, 541 (as NOTES.md); caterpillars:
  1, 1, 2, 3, 5, 8, ..., 144 (Fibonacci, as NOTES.md).
- **(S) Taylor series, no trees.** Taylor coefficients in h of the numerical and exact local solutions for random
  problems y'' = f(t, y), y in R^3, f_r = sum of 5 exponentials of random linear forms in (t, y), 60-80 digits.
- **Validation of (T) by (S)** (`valid.log`): for each order q <= 8 and two random problems, the Taylor error coefficient
  of h^q was fitted, over 51 random 8-stage methods, as a linear function (no constant term) of the tree residuals of
  that order. The fit is exact to 1e-60 relative in every case. A missing tree or a wrong gamma would leave a residual of
  order 1. So the tree conditions through order 8 are complete and correct [N]. (For the order-8 methods, the "next
  order fails" check uses order-9 trees, which this fit did not cover; there the Taylor check (S) confirms it directly.)

Results (`orders.log`; "next" = largest residual at order p+1):

| method | stages | claimed | tree order | Taylor (2 problems) | residual at order p | next |
|---|---|---|---|---|---|---|
| Nystrom order 4 (my transcription of HNW Table 14.2, PDF p. 299) | 3 | 4 | 4 [X] | 4, 4 | 0 | 8.3e-3 |
| Nystrom order 5 (same) | 4 | 5 | 5 [X] | 5, 5 | 0 | nonzero |
| `methods_known/nystrom_o4_s3`, `nystrom_o5_s4` | 3, 4 | 4, 5 | 4, 5 [X] | 4, 5 | 0 | nonzero |
| RK4 via abar = A^2, bbar = bA (control) | 4 | 4 | 4 [X] | 4 | 0 | 1.2e-2 |
| `s1_p2_exact` | 1 | 2 | 2 [X] | 2 | 0 | nonzero |
| `s2_p3_exact` | 2 | 3 | 3 [X] | 3 | 0 | nonzero |
| `s5_p6_exact_q12`, `q13`, `q14`, `q15` | 5 | 6 | 6 [X] (each) | 6 | 0 | 3.7e-4 (q12) |
| `s4_p5_fulllm_11_38` | 4 | 5 | 5 [N] | 5 | <= 1.5e-31 | O(1e-3) |
| `s5_p6_fulllm_23_0` | 5 | 6 | 6 [N] | 6 | <= 4e-30 | O(1e-3) |
| `s7_p7_fulllm_81_5171` | 7 | 7 | 7 [N] | 7 | 2.0e-33 (max over all orders 1.2e-32) | 5.1e-4 |
| `s8_p8_fulllm_23_7` | 8 | 8 | 8 [N] | 8 | 4.4e-28 | 2.6e-4 |
| `s8_p8_fulllm_23_72` | 8 | 8 | 8 [N] | 8 | 1.6e-28 | 5.3e-4 |

(The orders are the same with the word conditions only, i.e. on linear problems.) Remarks:
- My Nystrom transcriptions agree with `methods_known/` entry by entry; I compared both with HNW Table 14.2 [Q].
- In every stored method bbar = b(1-c) holds (to the residual for the numerical ones), and A1 = c^2/2 holds in all except
  `s1_p2`, `s4_p5_fulllm_11_38` (0.38) and the RK4 control. bbar_s = 0 in all except `s1_p2`, `s2_p3`, `s7_p7`.
- `s8_p8_fulllm_23_7` has bbar_8 = 2.7e-14 and residual 4e-28: consistent with NOTES.md's remark that the 60-digit points
  are within about the square root of the residual of an exact solution.

## 2. S_RKN(6) = 5: the exact family; literature

**Exact members [X].** `s5_p6_exact_q12` (nodes 0, 1/2, 1/4, 3/4, 1, i.e. the node set {0, 1/4, 1/2, 3/4, 1}) and q13-q15
have order exactly 6 by my tree check in Fractions, confirmed by the Taylor check. With these nodes fixed and *no*
structure imposed, the full order-6 system (my generator `gen_msb.py`, msolve over Q) has finitely many solutions and
exactly one real one, so the structure c_1 = 0, c_5 = 1, A1 = c^2/2, bbar = b(1-c) is forced for these nodes [X].

**The family.** With the structure (c_1 = 0, c_5 = 1, A1 = c^2/2, bbar = b(1-c)) and c_2, c_4 fixed, c_3 free, msolve over Q
(`fam.log`, `fam2.sh`): real solutions for (c_2, c_4) = (1/3, 1/7), (1/3, 2/5), (1/3, 2/3), (1/3, 9/10), (1/4, 1/2),
(1/4, 3/5), (1/4, 3/4), (1/4, 4/5), (1/5, 4/5), (1/5, 1/2), (2/5, 3/5), (1/10, 9/10), (3/10, 7/10), (1/2, 3/4),
(1/2, 7/10), (1/2, 1/4); **no solution over C** for (1/3, 3/5), (1/3, 5/7), (1/3, 4/5) [X]. In the three failures the
quadrature condition int t(t-1)(t-c_2)(t-c_3)(t-c_4) = 0 gives c_3 = c_4 (first), c_3 = c_2 (second), or no c_3 at all
(the coefficient of c_3 vanishes, third). With only c_2 fixed the system is positive-dimensional. So the family is
two-parameter as stated, but not for all (c_2, c_4); see correction 1. (Without the structure, (1/3, 4/5) is also empty.)
Several members have node sets that are not symmetric about 1/2 (e.g. (1/4, 3/5) gives c_3 = 4/5, (1/3, 2/5) gives
c_3 = 7/10), unlike the four stored members, and c_3 can lie outside [0, 1] ((1/3, 9/10) gives c_3 = 6/5). For these I
established existence (msolve real roots) but did not check the order of a member in Fractions.

**Literature [Q].** Web and alphaXiv searches (2026-12-11) found no explicit RKN method of order 6 with 5 stages, and no
statement that 5 stages suffice or are necessary. What I did find:
- 6(4) pairs with **6 stages, FSAL** (row 6 of abar = bbar, c_6 = 1), described in the literature as "five stages
  (effectively)": Dormand, El-Mikkawy, Prince, *Families of Runge-Kutta-Nystrom formulae*, IMA J. Numer. Anal. 7 (1987)
  235-250 (DEP6(4)), and Papakostas, Tsitouras, *High phase-lag order Runge-Kutta and Nystrom pairs*, SIAM J. Sci.
  Comput. 21 (1999) 747-763 (PT6(4)); both as described in Mathematics 10(6):875 (2022), Table 1 ("5 stages"). These
  cost 5 evaluations per step, but they are 6-stage methods in the sense of NOTES.md: the y'-weight of stage 6
  (= f(x_1, y_1)) is nonzero. I checked this for two tableaux in OrdinaryDiffEq.jl (`rkn_tableaus.jl`): DPRKN6 has
  b'_6 = 0.05, DPRKN6FM has b'_6 = 1/12, and DPRKN5 has b'_6 = 7/90. With my checker, DPRKN6FM (exact rationals) has
  order 6 and DPRKN5 order 5, both with 6 stages (`lit_orders.log`). I could not open the 1987 and 1999 papers
  themselves.
- El-Mikkawy, El-Desouky, *New optimized non-FSAL embedded Runge-Kutta-Nystrom algorithms of orders 6 and 4 in six
  stages* (2003, title only).
So the statement "not found: a method of order 6 with 5 stages" stands as far as I could search, but it needs the
FSAL caveat (correction 2), since a reader will meet "five-stage" sixth-order RKN pairs.

## 3. Theorem 2: S_RKN(p) >= p - 1

**Proof [P].** I re-derived Lemma 1 (both halves; the polynomial identity (J*)^2(1-t) = (1-t)^3/6, nilpotency of
6(C^+)^2 A and of A B), Lemma 2, Lemma 3 (a)-(d) (including the orthogonal-polynomial argument for 2l = p-1 with START,
and the identity r e_n = omega_r(1) d_n under END), the reductions "column with polynomial P = P(C)1 mod F_l", "row with
polynomial omega = d omega(C) mod Fhat_k" (with p_j = (J*)^2 t^j as stated), and the four-case count. Every case of the
count is right; I recomputed each floor expression. I found no gap.

**Necessity of the word conditions for linear problems [N]** (`lin_nec.py`, `lin_nec.log`), the step NOTES.md marks [H]:
for 10 random problems y'' = M(t) y (3 x 3, M a random matrix polynomial of degree 7 in t), the Taylor error coefficient
of h^q was fitted as a linear function of all tree residuals (exact fit to 1e-58); the coefficients of the non-caterpillar
trees vanish (<= 1e-58), and the stacked map has full rank on the caterpillars: q = 1..8, ranks equal the numbers of
caterpillars (1, 1, 2, 3, 5, 8, 13, 21 for y'; 0, 1, 1, 2, 3, 5, 8, 13 for y). So a method of order p on all linear
problems satisfies every word condition, as Theorem 2's second sentence needs. (Numerical rank at 60 digits with a
1e-30 relative cut; not a proof.)

**Modular tests [M]** (`t2.sh`, `t2.log`; my own equations from `gen_msb.py`; no structure imposed, c_1 free):

| system | variables / polynomials | modulo 65521 | modulo 2147483629 |
|---|---|---|---|
| words, (p, n) = (4, 2) | 7 / 11 | [-1] (no solution) | [-1] |
| (5, 3) | 12 / 19 | [-1] | [-1] |
| (6, 4) | 18 / 32 | [-1] | [-1] |
| (7, 5) | 25 / 53 | [-1] | [-1] |
| (8, 6) | 33 / 87 | [-1] (20 s) | not run |
| generalized (free column eta), (6, 4) | 22 / 32 | [-1] | [-1] |
| generalized, (7, 5) | 30 / 53 | [-1] | [-1] |
| control: words (3, 2), (4, 3); all trees (4, 3) | | positive-dimensional | |
| control: all trees (6, 5) with nodes 0, 1/2, 1/4, 3/4, 1 (`side65.sh`, `ctrl_q12nodes_ok`) | | finitely many solutions | |

These agree with the author's [M] results for (4,2), (5,3), (6,4), (7,5) and extend them to a second prime, to (8, 6) and to
generalized tableaux. "[-1]" is msolve's output for an empty variety over the algebraic closure of F_p; this is evidence
modulo a prime, not a proof over Q (the proof is the hand argument).

## 4. Theorem 3

- [t,[t,J^2]] = 6 J^4 and [t,[t,(J*)^2]] = 6 (J*)^4 on t^k, k = 0..24, and [t, J^m] = m J^{m+1} for m = 1..4 [X]
  (`superlin_b.py`, sympy).
- From the stated inequalities only (d_0 = d_1 = 0, d_2 >= 0, monotone, Lemma 1: d_{j+2} >= d_j + 1, Theorem 3:
  (delta+1)(delta+6) >= j+1 for 2(j+4) <= p-1, same for dh; cut (I)/(II) with dim E_l = l+1+d_l for 2l <= p-1), least
  sequences by a forward pass: bound 57 at p = 57 (first p with bound > p - 1), 116 at p = 100, 310 at 200, 1230 at 500,
  3522 at 1000; ratio to p^{3/2} 0.1155, 0.1171, 0.1176 at p = 10^4, 10^5, 10^6, tending to 1/(3 * 2^{3/2}) = 0.11785.
  All as in NOTES.md [X]. With d_2, dh_2 >= 1 (neither START nor END) the bound is one larger.
- delta >= (sqrt(4j+29) - 7)/2 is the root of (delta+1)(delta+6) = j+1 [P]; d_k ~ k^{3/2}/6 and the constant
  2 (p/2)^{3/2}/6 = p^{3/2}/(3 * 2^{3/2}) [P].
- Proof of Theorem 3: I checked Lemma 4 and the arithmetic of Step 6 ((3+...+(a+3)) + c(a+3) + (0+...+(a+2)) =
  (a+3)^2 - 3 + c(a+3), and a + (a+3)(a+c+3) - 3 <= (delta+1)(delta+6)), and the bookkeeping of f (changes +1 exactly at
  N_F \ N_E, -1 at N_E \ N_F) [P]. I did not check Steps 2-4 in detail. Note: Theorem 3 is vacuous below p = 57 (by
  Lemma 1, delta >= 2, and (2+1)(2+6) = 24 >= j+1 for j <= 23), so it cannot be tested on methods.

## 5. Lemma 6 (6 stages, order 7: bbar = b(1-c))

**Proof [P].** The dimension facts it uses are right: for (7, 6) without END, cut (I) at l = k = 3 gives
6 >= 4 + d_3 + dh_3 with d_3 >= 1, so d_3 = dh_3 = dh_2 = 1; with END only, cut (I) at l = 2, k = 4 with the e_n term
gives 6 >= 3 + d_2 + 1 + dh_4 >= 4 + 1 + dh_2 + 1, so dh_2 = 0 and bhat = 0. START and END together: 6 >= 4+1+1+1, impossible.
The rest of the argument (bhat spans Fhat_1 inside Fhat_3 = span{w}, E_3 = ann(bhat) contains E_5, so E_3 is A- and
C-invariant of dimension 5) is right, given that the columns w 1 span K^6.

That spanning statement rests on "Theorem 2 holds for generalized tableaux (A, C, eta, d, b) with the same proof". This is
true but not verbatim: Lemma 2 ("not START => d_2 >= 1": first entry of nu_0 eta is -c_1^2 eta_1/2), Lemma 3 (a), (c),
(d) (first entry of a column = P(0) eta_1) need eta_1 != 0. For a minimal generalized tableau eta_1 != 0 holds, because if
eta_1 = 0 every column w eta vanishes at stage 1 and the columns do not span, so the restriction argument of `lem:min`
(which carries over to RKN unchanged: C restricted to an invariant subspace is diagonalizable, and the pivot basis makes A
strictly lower triangular) gives a smaller one. NOTES.md should say this (correction 3). My [M] check that (7, 5) is
empty for generalized tableaux (Section 3) covers exactly the case Lemma 6 needs (fewer stages can be padded with unused
stages).

**Modular tests [M]** (`l6.sh`): the full order-7 conditions (all 66 tree conditions) with 6 stages plus
z (b_i - d_i(1 - c_i)) - 1 = 0 (i.e. bbar_i != b_i(1 - c_i)), modulo 65521, one system per i (34 variables, 67
polynomials, degree 7). **None finished**, so I have no computational confirmation of Lemma 6:

| i | run | outcome |
|---|---|---|
| 1 | `ulimit -v` 16 GB | crashed after 809 s (exit 139, most likely a failed allocation at the virtual-memory cap, as CLAUDE.md describes) |
| 1 | systemd MemoryMax 32G, 2700 s | stopped by the time limit; resident memory 17.5 GB |
| 4 | `ulimit -v` 16 GB, 1800 s | stopped by the time limit (9 GB resident) |
| 6 | systemd MemoryMax 32G, 2700 s | stopped by the time limit; resident memory 16.6 GB |
| 2, 3, 5 | | not run (stopped my batch after the results above) |

These systems are of the same size as the author's unreduced (7, 6) system, which also did not finish. Finishing them would
need runs longer than 2 hours each; I did not start such runs (they belong in FUTURE_TASKS if wanted). Lemma 6 therefore
rests on the hand proof, which I found correct (with correction 3), and on my [M] check of the generalized (7, 5) case that
the proof needs.

Side test (not a claim of NOTES.md, `side65.sh`): with 5 stages and order 6 (all tree conditions, no structure),
bbar_i != b_i(1-c_i) gives an empty system modulo 65521 for each i = 1..5 (48-105 s each) [M]. So bbar = b(1-c) is also
forced at (6, 5) modulo this prime, as in all stored methods; it may be worth a lemma (the (6, 5) analog of Lemma 6).

## Corrections for NOTES.md

1. Section 5 table, p = 6, and `exact65.py`: "two-parameter family (c_2, c_4)" holds only off an exceptional set: for
   (c_2, c_4) = (1/3, 3/5), (1/3, 5/7), (1/3, 4/5) there is no solution, because the quadrature condition makes c_3 equal
   to c_4 or c_2, or has no solution. Say "for generic (c_2, c_4)".
2. Section 1 ("Not found anywhere: a method of order 6 with 5 stages"): add that 6(4) FSAL pairs with 6 stages and 5
   evaluations per step exist (Dormand-El-Mikkawy-Prince 1987, DEP6(4); Papakostas-Tsitouras 1999, PT6(4)), and that they
   are 6-stage methods in the sense used here because y'_1 uses f(x_1, y_1). Otherwise a reader may think S_RKN(6) = 5 was
   known.
3. Lemma 6 / Theorem 2: state that Theorem 2 for generalized tableaux needs eta_1 != 0 in Lemmas 2 and 3, and that this
   holds for a minimal generalized tableau (one line, as above).
4. Minor: Section 2 says "the y'_0-terms of the exact solution give the same words again, so no other conditions arise [H]";
   my rank test supports this numerically through order 8 (Section 3 above), so it can be cited as [N].

## Files (`realization/checks/rkn_b/`)

- `rknb.py`: trees, Phi, gammas, method reader, Taylor-series local errors on random problems.
- `valid_trees.py`: validation of the tree conditions against the Taylor coefficients (output `valid.log`).
- `run_orders.py`: orders of stored methods (output `orders.log`); `nystrom4_b.txt`, `nystrom5_b.txt` (my HNW
  transcriptions), `rk4_as_rkn_b.txt` (control), `lit_dprkn5_ode.txt`, `lit_dprkn6fm_ode.txt` (OrdinaryDiffEq tableaux;
  output `lit_orders.log`).
- `lin_nec.py`: necessity of the word conditions for linear problems (output `lin_nec.log`).
- `gen_msb.py`: msolve input generator (word or full conditions, generalized eta, bbar != b(1-c), fixed values,
  structure); `t2.sh`, `l6.sh`, `l6big.sh`, `side65.sh`, `fam.sh`, `fam2.sh`: the msolve batches (logs also `l6big1.log`, `l6big6.log`); logs `t2.log`, `l6a.log`, `l6b.log`,
  `fam.log` (`fam2.sh` was run in the foreground; its output is copied into Section 2). The control `ctrl_full_p6_n5_q12nodes` in `t2.log` used the nodes in a different order by mistake; the correct one is `ctrl_q12nodes_ok` in `l6a.log`.
- `superlin_b.py`: identity and Theorem 3 count (output `superlin.log`).
Workstation copies and msolve inputs/outputs: `~/rk_chk_rkn_b/` (`ms/`).
