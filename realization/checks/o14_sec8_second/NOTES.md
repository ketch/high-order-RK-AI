# Second exact check of two steps of sec4 (A1 with a central endpoint)

Date: 2026-12-14. AI agent (Claude), for the realization supervisor. Not peer reviewed.

Object: two steps of the order-14 / 24-stage exclusion that had one independent exact computation each
(`writeup/order14/drafting/review/REVIEW.md`, finding 5 (a), (b)):

- (a) Lemma `lem:v2f4` of `writeup/order14/sections/sec4_aa_ranks.tex` (valuation two, endpoint end in
  state II-beta with F4 and a_{11,10} = 0);
- (b) the m = 1 F2 rows of `tab:shapes`, the polynomial P_21, and the exclusion of the 43 finite-shape
  orbits (`prop:endpointcases`, `prop:finiteshapes`).

The verdict per step, the labels and the differences from the note are in `CHECK.md`. This file
describes the method and how to reproduce it.

Labels: [P] proved by hand here; [X] exact computation with my own code (over Q, or full column rank
modulo a prime at a degree-one place together with the lifting argument of CHECK.md, Sec. 3);
[N] numerical (60 digits); [Q] quoted, with location.

Independence: I wrote the derivations and all code in `code/` from the note (sec2, sec3, sec4) before
reading the code or the notes of `../o14_section8_b/` and `../o14_section8_v2f4_exact/`. I read
`cgpt/order14-24/README.md` Section 8 and its log `checks.log` as data only (the list of 43 candidate
factors, used for comparison and to add the seven integer values and three factors that my own derivation
does not produce); no ChatGPT code was read, run or imported.

## Notation

As in the note: beta is the parameter of the endpoint relation t(t - lambda) f = (alpha_0 + beta t) J f
+ delta_0 J^2 f, lambda != 0, 1 the second central node, m in {1, 2} the valuation of f, fbar the shape in
units of lambda (fbar_m = 1), physical f_i = lambda^(5-i) fbar_i; <p, r> = int_0^1 p(t) r(1-t) dt;
g the partner (right quintic, reflected time); xi, zeta, X opening nodes, G the F2 node; P_m(beta, lambda)
the curve from the five middle rows. New here: gamma = (gamma_1..gamma_5) the reduced signed 4x4 cofactors
of the rows (1,1), (0,2), (1,2), (0,3) (m = 2); w_k(beta) = nu_k / (c lambda^(k-2)) the moments
nu_k = <J^2 gamma, t^k> in units of lambda; rho' = rho lambda / (common factor).

## Method

### (a) lem:v2f4, own route (`code/v2f4.py`, `code/v2f4_controls.py`)

1. [X] The reduced cofactor vector gamma(beta, lambda) of the rows (1,1), (0,2), (1,2), (0,3) has content
   const lambda^4 (beta-11)(beta-10)^2 (as the note says), and the lex Groebner basis of its five
   quartic entries contains lambda^4. So for lambda != 0 and beta not in {10, 11} these four rows have rank
   4 and every partner g is a nonzero multiple of gamma.
2. [X] nu_k = <J^2 gamma, t^k> = c lambda^(k-2) w_k for k = 2..6, with
   w_6 = 1, w_5 = -(beta-12)/6, w_4 = (beta-12)(beta-11)/30, w_3 = -(beta-12)(beta-11)(beta-10)/120,
   w_2 = (beta-12)(beta-11)(beta-10)(beta-9)/360. (Only nu_1 is not of this form.)
3. [P] The left stage-nine functional is N_9 = <J^2 g, .> (column of J^2 g at the right end vanishes
   through reflected stage 15 because a_{13,12} = a_{11,10} = 0; `lem:set-cuts`(a) [Q] maps it to the line
   R_6(9); it is nonzero since J^2 g has no linear term and K has). The II-beta relations
   N_9((t - X)t^j) = rho N_7(t^j), N_7(p) = p(zeta) - Upsilon(zeta/xi) p(xi) [Q, eq:stage9 and sec3], for
   j = 2..5, and N_9(J^2 q) = 0 involve only nu_2..nu_6. In units of lambda (xi = lambda xh, etc.) they read
   w_{j+1} - Xh w_j = rho' u_j(xh, zh) and 4w_6 - (6zh + 9xh) w_5 + (15 xh zh + 5 xh^2) w_4 - 10 xh^2 zh w_3 = 0.
4. [X] The four equations are linear in (1, Xh, rho'), so the 4x3 matrix [w_{j+1}, -w_j, -U_j]
   (U_j = u_j xh^3 / (zh^2 (zh - xh)), a nonzero rescaling) has all four 3x3 minors zero. Eliminating zh and
   then xh by resultants against S2 (removing only the factors xh, zh, zh - xh) gives, for each pair of
   minors, a polynomial in beta; already one pair gives
   (beta-6)^12 (beta-7)^4 (beta-8)^10 (beta-10)^2 (beta-11)^13 (beta-12)^25 (17beta^3 - 199beta^2 + 96beta + 3312).
   That is the lemma. Not used: N_9((t-X)t) = rho N_7(t), the row (0,1) (P_2), N_7(f) = 0, F4's
   J h in S_f.
5. Controls: planted solutions satisfy all minors [X/N]; genuine solutions exist at beta = 7 and at the
   three roots of the cubic (50-digit residuals below 1e-46), and at beta = 6 every minor vanishes
   identically, so the elimination keeps what it must.

### (b) F2 rows, P_21, orbits (`code/shapes_m1_f2.py`, `shapes_other.py`, `orbits.py`, `opening_tests.py`, `exclude_orbits.py`)

1. [X] `shapes_m1_f2.py`: the four F2 eliminations for m = 1, set up from the proof of
   `prop:endpointcases` (I-alpha: pairs of roots of (t fbar - 2J fbar)/t^3 with ratio r, 4r^2 - 7r + 4 = 0;
   I-beta: L_xi, M'(xi) = 0, quotient Q(X), the 2x2 determinant of the two stage-nine sequences on fbar and
   J^2 q; II-alpha: E = theta = 0 and the two 4x4 minors of [h, th, t fbar, J fbar]; II-beta with
   fbar(xi) = 0: ordered roots by divided differences and the determinant of the two allowed N_9 on
   J fbar, J^2 q), and the cross product D(t) and Res_zeta(D, E) for P_21.
2. [X] `shapes_other.py`: the rows not in the review finding (m = 1 shape tests, common root, two-root
   elimination with t fbar'; m = 2 shape tests and two-root elimination with (t-1) fbar'), so that the orbit
   list is built from own factors.
3. [X] `orbits.py`: P_1, P_2 from the 5x5 determinant; for each factor a(beta), Res_beta(a, P_m), factored
   over Z; lambda and lambda - 1 dropped; multiplicities checked.
4. [X] `exclude_orbits.py` + `opening_tests.py`: at a degree-one place of each orbit, the six middle rows,
   the partner g (cofactors), psi = J f, the eight opening tests at the right end (T1-T4 of
   `sec:aa-tests`, nodes as points of P^1), and a Macaulay matrix of full column rank modulo p for each test;
   two independent sets of places (primes from 2003 and from 5003).
5. Controls: `tests_controls.py` (planted zeros: for each of the eight tests, v := h at random nodes, psi
   adjusted; all generators vanish at the planted point and no multidegree up to 10 gives full rank;
   random data are certified), `shape_controls.py` (genuine pre-elimination solutions at the roots of the
   new F2 factors, [N]), `rank_rows.py` (the five rows without (0,1) have rank <= 4 identically, [X]).

## Reproduce

Python 3 with sympy 1.14 and python-flint 0.9. From `code/`:

    python v2f4.py > ../logs/v2f4.log                  # (a), about 10 s
    python v2f4_controls.py > ../logs/v2f4_controls.log
    python shapes_m1_f2.py all                         # writes factors_m1_f2_all.json and P21.txt (move to ../logs/)
    python shapes_other.py                             # writes factors_other.json (move to ../logs/)
    python orbits.py > ../logs/orbits.log              # about 2 minutes (sympy determinants)
    python exclude_orbits.py 2003 > ../logs/exclude_2003.log   # about 30 s
    python exclude_orbits.py 5003 > ../logs/exclude_5003.log
    python tests_controls.py 1009 ; python tests_controls.py 2003
    python shape_controls.py ; python rank_rows.py

`run_exclusions.sh` is the detached launcher used on the workstation. Peak memory of every run was well
below 1 GB.

## Open

Nothing in the two steps. Not rechecked here (outside the review finding): the hand derivations of the
case split of `prop:endpointcases` that lead to each equation (I implemented the equations as the note
states them, re-deriving the ones listed in CHECK.md), the branch-1 certificate on P_21, and the m = 2
table row's two extra factors (CHECK.md, Sec. 4).
