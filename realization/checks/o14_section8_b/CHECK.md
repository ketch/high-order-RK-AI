# Check B of README Section 8 (order 14, 24 stages, A1 with a central endpoint)

Date: 2026-12-13. Second independent checker (AI agent); not peer reviewed. I did not read
`../o14_casesplit_a/`. Object: `cgpt/order14-24/README.md`, Section 8, beyond the central pair {0,1}:
the endpoint relation and the curve P_m, the finite shape tests, the valuation-two analysis, the opposite
stage-nine row, genuine F2 at the endpoint end with valuation one, the quartic component, the finite
orbits, and the finite system still open at one endpoint. All computations use my own code (this folder).
I read ChatGPT's programs only to understand two points where the README text and the log disagreed
(noted below). I did not run or import them.

Labels: [P] proved here by hand; [X] my own exact computation over Q (or full column rank modulo a prime
with the README Sec. 6 lifting argument, re-derived below); [M] modulo primes only; [Q] quoted, with
location; [R] the README's statement, reproduced.

Notation: f is the endpoint-end quintic in physical coordinates, F(t) = k^{-5} f(kt) its shape in units of
the nonzero central node k, m = ord_0 F in {1,2}, S_F = <F, tF, JF>, V = U_5(9) at the endpoint end,
h the distinguished opening polynomial of V, G = c_10 = c_11 in genuine F2. "Opposite end": the end
without a central node at 0 (nodes 1 and 1-k there).

## 1. Verdict

**Section 8 holds as used by branch 1, with two corrections to the README text and one sub-case checked
only modulo primes.** In detail:

* Every finite shape factor of b that the README sends to the orbit tests was rederived from my own reading
  of the case split, and my factor lists are **identical** (as polynomials over Q) to the 43-orbit list in
  ChatGPT's log, plus one extra integer value b = -2 that gives no orbit [X].
* All **43 Galois orbits** (23 with m = 1, degree sum 1129; 20 with m = 2, degree sum 242; largest degree
  420) fail all eight opening tests at the opposite end, at two independent sets of degree-one places
  (primes from 1009 and from 3001), with my own implementation of the tests [X].
* The case split at the endpoint end is complete: every flag (F4; genuine F2) and every state
  (I-alpha, I-beta, II-alpha, II-beta) for m = 1, 2 leads either to a contradiction, to one of these
  finite shape factors, or to the degree-(21,21) component of branch 1 [P, X], with one exception at
  level [M]: valuation two, endpoint end II-beta F4 with a_{11,10} = 0 (Sec. 4 below).
* The polynomials of the finite system (P21, D, E, D_Y(X), Delta) that I built from the README formulas
  are identical to the branch-1 polynomials `b1/b1_polys.txt` [X]; finiteness of the shape set on that
  component holds (P21 does not divide R) [X, by Gauss's lemma from three modular points].

Corrections:
1. **I-beta F2, valuation one** (README: "Take the minor on F, JF"). That minor gives no condition: the
   resultant of the F, JF minor with the quadratic quotient contains the double-root curve L'(c) = 0
   squared, so its norm against that curve is identically zero [X]. ChatGPT's program (`f2_shapes.beta_I`)
   skips identically-zero norms and in fact uses the minor on F, J^2 q (valid, since N_9 kills J^2 q in
   beta). The README should say "the minor on F, J^2 q". With that minor (and with JF, J^2 q) I get the
   README's degree-15 factor and only the integer factors b - 4, ..., b - 7 [X].
2. **Valuation two, II-alpha with V in t^2 P** (README: the three state rows on indices 2..5 "span the
   three sequences y^j - a, j y^j, j"). With N_7(u) = u(y) - a u(1), theta N_7 and N_9 = u'(y) - a u'(1)
   + z u'(0) (`realization/one_more/order14_proof/NOTES.md`, Lemma 2 and "Levels") the rows are
   y^j - a, j(y^j - a), j(y^{j-1} - a), which do not span those sequences. The conclusion is unchanged:
   the gcd of the 3x3 minors of the correct rows is y^7 (y-1)^5 (6y^2 - 15y + 10) [X], so for y != 0, 1
   the rank is 3 unless a = 0, which is the README's separate case a = 0.

Observation (not an error): the subsection "The opposite stage-nine row" is not needed for the
conclusion. The endpoint-end analysis alone covers every flag and state (Sec. 2 below); the only output
of the opposite-row eliminations that reaches the orbit list is the set of integer values b = -5, ..., 2,
which the orbit run excludes anyway. I re-derived its functionals [P] and recomputed one of its seven
eliminations (opposite I-alpha F4, both m), which agrees exactly with ChatGPT's log [X]; the other six
were not recomputed.

## 2. The case split at the endpoint end, re-derived

| step | statement | label | how |
|---|---|---|---|
| 1 | t(t-k)f = (a + bt)Jf + dJ^2f with a = -k(m+1), d = 7(6-b); F_{i+1} = (i-5)(i+8-b)/((i+1)(i+1-m)) F_i | P, X | lowest and highest coefficients; identity checked in `s1_curve.py` for m = 1, 2 and general k |
| 2 | F_5 = (b-9)(b-10)(b-11)(b-12)/120 (m = 1), (b-10)(b-11)(b-12)/60 (m = 2); F_5 != 0 forces every F_i != 0 | X | `s1_curve.log` |
| 3 | P_m: the 5x5 determinant of rows (a,d) = (0,1),(1,1),(0,2),(1,2),(0,3) is const k^6 (b-9)^e (b-10)^e' P_m (m = 1; m = 2 with b-10, b-11); P_1 of total degree and k-degree 10, leading k-coefficient 37102665600; P_2 of degree 5, 240240 | X | `s1_curve.log`; necessity: the partner g is a nonzero kernel vector of the six middle rows B(t^a J^d f, g) = 0, a + d <= 3, d >= 1 |
| 4 | F4 / genuine F2 dichotomy: if a_{11,10} = 0 or T_5(9) vanishes at 10, Jh is in S_f for all h in V; otherwise Zx = 0 (Zx in F_7 vanishes through 10, Piv F_7 = 2..10 [Q, Sec. 1]) forces c_10 = c_11 = G and (t-G)h in S_f | P | entry-by-entry computation of (Zx)_11 = a_{11,10} x_10 (c_11 - c_10) |
| 5 | genuine F2: G differs from both central nodes | P, Q | with stage 12 at node G (A1 exchange), (Zx)_12 = a_{12,11} a_{11,10} x_10 = 0, so e_11 is a common invariant line of the block 10..12 not in W (elements of W with zero 10-coordinate are multiples of e_12); contradicts Sec. 5 [Q] |
| 6 | m = 1, F4: V = <F, tF'> | P | differentiate Jh = alpha F + beta tF + gamma JF; h(0) = 0 forces alpha = 0 |
| 7 | m = 1, F4, I-alpha impossible; I-beta: (tF'-F)/t^2 has a double root; II-alpha: F'' has roots c, c/2; II-beta: two-root elimination with v = tF' (and X = 0 inside it) | P | members of V with zero linear term are multiples of tF' - F, whose t^2 coefficient F_2 is nonzero; N_7 kills U_5(7), which contains V [Q, `order14_proof/NOTES.md` Lemma 2] |
| 8 | m = 1, genuine F2: I-alpha gives (t-G)(6t^2-15ct+10c^2) proportional to (tF-2JF)/t^3, hence 4(u+v)^2 = 15uv for two roots | P | lowest terms; roots u, v of 6t^2 - 15ct + 10c^2 |
| 9 | m = 1, genuine F2, I-beta: N_9 = n_1 u + p v with the two sequences of the README; N_9 kills F, JF, J^2 q | P | N_9((t-X)w) = p N_7(w), N_7 = w'(c) - F'(c) w'(0) (N_7 kills F, F_1 = 1) |
| 10 | m = 1, genuine F2, II-alpha: E = 0 and d/dc E = 0 (N_7(F) = theta N_7(F) = 0); rank [h, th, tF, JF] <= 3 | P | (t-G)h has zero linear term since h starts at t^2, so the F-coefficient vanishes |
| 11 | m = 1, genuine F2, II-beta: D, E, quartic and (21,21) components; quartic: roots c, Y, X, G of F/t distinct; N_9 = alpha ev_X + beta H2 | P | as in check B of branch 1 (`../o14_branch1_b/CHECK.md`, Sec. 2); the two functionals span the solutions of N_9((t-X)w) = lambda N_7(w) (n_1 and lambda free) |
| 12 | m = 2, genuine F2 forces V in t^2 P (needs G != 0, step 5) | P | S_f lies in t^2 P |
| 13 | m = 2: I-alpha impossible; I-beta and II-alpha with V not in t^2 P: h proportional to F; I-beta with V in t^2 P: gcd x^2 (x-1)^2; II-alpha with V in t^2 P: see correction 2; II-beta: V in t^2 P impossible, so F4 only | P, X | `s5_v2lemmas.log`; at the exceptional x where the n_2 coefficient of the J^2 q equation vanishes (x = 0, 2x^2 - 6x + 5 = 0) the rows have rank 2 (x = 0, the README's case) or 3 [X] |
| 14 | m = 2, II-beta F4, a_{11,10} != 0, every member vanishing at 10: V = <F, (t-1)F'> | P, X | (t^2-t)F' in S_F and tF' not in S_F [X, `s5_v2lemmas.log`] |
| 15 | m = 2, II-beta F4, a_{11,10} = 0: the left stage-nine row is B(J^2 g, .) | P | Jg vanishes through opposite 13, J^2 g through opposite 15 as a_{11,10} = 0 |

So every admissible configuration with exactly one central endpoint has b among the shape factors of
Sec. 3, or lies on the degree-(21,21) II-beta F2 component (m = 1), given the quoted inputs (opening
classification and stage-nine identities, `realization/one_more/order14_proof/NOTES.md` Secs. 4-5 and
`order14_proof5/NOTES.md` Sec. 3; README Secs. 1, 5, 6, 7, checked by `../o14_casesplit_b/`).

## 3. The finite shape factors, recomputed

Program `s2_shapes.py` (sympy and python-flint resultants and factorizations over Z), logs
`logs/s2_cheap.log`, `logs/s2_betaI.log`, `logs/s2_alphaII.log`, `logs/s2_quartic.log`. Factors that force
F_5 = 0 are removed; factors c, y, y-1, root differences are removed only where they are nonzero by the
opening or by distinctness.

| test (step of Sec. 2) | irreducible factors in b | label |
|---|---|---|
| F double, ratio, F' ratio, F' double (m = 1) | b-5, b-6, b-7; b-4, quintic 73b^5 - ...; sextic 14723b^6 + ...; b-6, b-7, b-8 | X |
| tF'-F double, ratio, derivative ratio (m = 1, step 7) | b-6, b-7; b-6, 2b^2+47b-327; 17b^3-199b^2+96b+3312 | X |
| F, JF common root (m = 1) | b-4, b-5, b-6 | X |
| two-root, v = tF' (m = 1) | 17b^3-148b^2-251b+3226, 47b^3-829b^2+4768b-8864, degree 10 (181897b^10 - ...), b-6, 17b^3-199b^2+..., b-7 | X |
| I-alpha F2 (step 8) | 181b^3-3797b^2+26652b-62496 | X |
| I-beta F2 (step 9; correction 1) | degree 15 (22859269975b^15 - ...), b-4, b-5, b-6, b-7 | X |
| II-alpha F2 (step 10) | 17b^3-148b^2-251b+3226, degree 12 (3851141773b^12 - ...), b-5, 17b^3-199b^2+..., b-6 | X |
| II-beta F2 quartic component (step 11) | degree 42, b-4, quintic, b-6, b-7 (README: degrees 1,1,1,5,42) | X |
| m = 2: F double, ratio, F' ratio, F' double | b-6, b-7; b-6, 2b^2+47b-327; 17b^3-199b^2+...; b-7, b-8 | X |
| m = 2: two-root with tF' and with (t-1)F' (step 14) | 2b^2-17b+41, 17b^3-400b^2+3097b-7862, 17b^3-199b^2+..., b-7; and 17b^3-148b^2-..., 47b^3-..., degree 10, b-6, 17b^3-199b^2+..., b-9, b-7 | X |
| m = 2, II-beta F4, a_{11,10} = 0 (step 15) | see Sec. 4 | M |

Comparison with the "candidate" lines of `cgpt/order14-24/checks.log` (exact polynomial equality):
m = 1, my 24 factors = their 23 plus b + 2; m = 2, my 19 = their 19 minus the degree-14 factor plus b + 2.
At b = -2, P_1 and P_2 are constant multiples of (k-1)^10 and (k-1)^5, so k = 1, excluded; no orbit.

## 4. Valuation two, II-beta F4 with a_{11,10} = 0 (the cofactor chart)

The README derives the partner g from four-row cofactors, substitutes B(J^2 g, t^j) into the Section 3
II-beta generators and takes norms (one degree-14 factor where the cofactor vector vanishes, one allowable
degree-3 factor). I did not redo that route. Instead I wrote a direct system with the partner as unknowns
(`s4_v2chart.py`, `s4_v2chart_ms.py`): unknowns b, k, g = t + g_2 t^2 + ... + g_5 t^5 (g_1 != 0 at the
opposite end, README Secs. 6-7 [Q]), c, Y, X, lambda; equations: the six middle rows; N((t-X)t^j) =
lambda N_7(t^j), j = 1..5, with N = B(J^2 g, .) and N_7(u) = c^5 u(Y) - Y^3(6Y^2-15Yc+10c^2) u(c); N(J^2 q)
= 0; N_7(f)/(cY(Y-c)) = 0; saturation by k(k-1)cY(Y-c)(b-10)(b-11)(b-12).

* [M] Modulo 1073741827, 1073741789 and 2147483629 (msolve, coefficients reduced before writing, no
  parentheses; `logs/v2chart_*.out`): the eliminant in b is (b-6)(b-7)(17b^3 - 199b^2 + 96b + 3312) at all
  three primes. Dropping N_7(f) = 0 gives the same eliminant (`logs/v2chart_noN7_1073741827.out`). All five
  roots are on the excluded orbit list. The README's set for this case is larger; the two are consistent.
* [X] not obtained: a Singular standard basis over Q of this system was stopped after 45 minutes
  without a result (Sec. 8).

## 5. The finite orbits, recomputed

Program `s3_orbits.py` with `opening_tests.py` (own implementation of README Sec. 6: quotient by
S_v = <v, tv, Jv> with a unit pivot minor, the 3x3 rank minors, F4 rows pi(Jh) = 0, F2 minors and the row
B(J^2 h, J f_phys), the divided stage-seven equation in II; nodes as points of P^1 with the prescribed
multidegrees (2,1,1) for h, (2,1,0) for q, (5,3,0) for the stage-seven equation; Macaulay matrix of full
column rank modulo p). Logs `logs/s3_orbits.log` (places from 1009), `logs/s3_orbits_p3001.log` (places
from 3001), `logs/s3_orbits_deg14.log` (the degree-14 factor of the README, m = 2).

* [X] For every factor a: R(k) = Res_b(a, P_m) over Z, factored; every factor H other than k, k-1 has
  multiplicity one (or a is linear), so each (a, H) is one Galois orbit (README's argument, which I accept:
  a simple root kappa of R has exactly one beta with a(beta) = 0 = P_m(beta, kappa)).
* [X] Count: m = 1, 23 orbits, H-degrees 10,10,8,10,50,60,6,20,30,30,30,100,30,150,120,420,10,10,5,2,4,6,8
  (sum 1129); m = 2, 18 + 2 = 20 orbits (sum 172 + 70 = 242). Total 43, as in the README.
* [X] At each orbit, a place (p, B, K) with K a simple root of H mod p, gcd(a, P_m(b,K)) linear with simple
  root B; the six middle rows have rank 4 mod p at every place, so g is the reduction of the unique
  projective partner; all eight opposite-end tests give full column rank (multidegrees (6), (6,3), (6,3),
  (7,3,3) or (7,4,3)). Same outcome at the second set of places.
* Lifting argument [P]: re-derived as in `../o14_branch1_b/CHECK.md`, Sec. 4 (all pairing constants and
  1/2 are p-adic units for p > 15; a unit 4x4 minor gives the kernel over Z_p; prescribed multidegrees make
  the special fibre a specialization; full column rank mod p gives a unit maximal minor).
* Controls [M]: planted zero (each generator shifted by its value at a random point) at the same
  multidegree is rank deficient for every failed test (41 + 2 orbits, `ctl ... (bad) []`); positive
  synthetic controls (v = the opening polynomial itself, F2 row adjusted to vanish, Y chosen so that N_7
  kills v in II-alpha): none of the 24 tests is excluded; random v, w: 16 of 16 excluded
  (`logs/s3_controls.log`). Endpoint-end tests (information only) at b = 5: all eight excluded; at b = 6:
  I-beta and II-beta not excluded, as reported by check B of branch 1.

## 6. The finite system still open at one endpoint

`s7_finite.py`, log `logs/s7_finite.log`.
* [X] Content of the cubic: c^3 (b-9); lc_t(D) = (b-10)(b-11)(b-12) times a factor of bidegree (6,6)
  (as in branch 1). Res_Y(D, E) = const Q4^3 P21, Q4 proportional to F(c)/c, P21 of bidegree (21,21).
* [X] P21, D(Y), E(Y), D_Y(X), Delta equal the branch-1 polynomials W, Ds, Es, Xr, V of
  `realization/one_more/order14_24_branches/b1/b1_polys.txt` exactly (ratio 1).
* [X] At three points (b0, c0) of P21 = 0 modulo 1000003, with lc_t(D), lc_X(D_Y) nonzero and
  lc_X(Delta) a nonzero polynomial in Y, R = Res_Y(D, Res_X(D_Y, Delta)) is nonzero (deg_Y of the inner
  resultant 18, as in the README). So P21 does not divide R over Q (Gauss's lemma), and the shape set of
  this component is finite.
* Not rechecked: deg H = 5418, the exponent bounds 540, 1258, 746, 266, the bound 2608 and the count
  26,080. Branch 1 does not use them: it computes this component's eliminant directly (FINDINGS 208).

## 7. Connection to branch 1

`realization/one_more/order14_24_branches/NOTES.md` (section "Status", item 5 and "Still unchecked") lists
what branch 1 takes from README Sec. 8: (a) lc_Y(D) != 0, which needs b outside the finite shape list, hence
the 43 finite-shape orbit exclusions; (b) F(c) != 0, i.e. the exclusion of the quartic component; (c) the
other sub-cases of branch 1 (central pair {0,1}, valuation two, F4, the other F2 states). Check B of branch 1
(`../o14_branch1_b/CHECK.md`, Sec. 6) marks these "not independently checked".

* (a) and (b): checked here [X]: the quartic component's factors (degrees 1,1,1,5,42) and all finite-shape
  factors are among the 43 orbits, all excluded at two sets of places.
* (c): {0,1} was checked by `../o14_casesplit_b/` [X]; valuation two, F4 and the other F2 states are
  checked here [P, X], except valuation two II-beta F4 with a_{11,10} = 0, which is [M] here (and [X] by
  the README's own route, not recomputed).
* The branch-1 system is the one I rebuilt (Sec. 6), and b = 5, 6 (rational roots of branch 1's e(b)) are
  finite shapes (F, JF common root), as check B of branch 1 noted.

## 8. Limits

* Quoted, not rechecked: the opening classification and the stage-seven and stage-nine identities
  (`order14_proof/NOTES.md`, `order14_proof5/NOTES.md`), README Secs. 1, 5, 6, 7 (checked by
  `../o14_casesplit_b/`), the exclusion of gamma states and d_4 = 4.
* Valuation two II-beta F4 with a_{11,10} = 0: [M] at three primes only (Sec. 4). A Singular standard
  basis over Q of the same system (`std` in an elimination order with a saturation variable) was stopped
  after 45 minutes without a result (peak resident memory about 1.5 GB).
* The opposite stage-nine row: six of its seven eliminations not recomputed (not needed, Sec. 1).
* The degree and multiplicity statements about H in Sec. 8's last subsection were not rechecked.

## 9. Files

Scripts: `s8lib.py`, `flintutil.py`, `s1_curve.py`, `s2_shapes.py`, `s3_collect.py`, `s3_orbits.py`,
`opening_tests.py`, `s3_controls.py`, `s4_v2chart.py`, `s4_v2chart_ms.py`, `v2chart_32003.sing` (generated
system, Singular syntax), `s5_v2lemmas.py`, `s6_opposite_IaF4.py`, `s7_finite.py`; candidate lists
`cands.txt`, `cands_deg14.txt`; logs in `logs/`. Requirements: Python 3 with sympy 1.14 and python-flint
0.9; msolve built from current source (for Sec. 4). Reproduction: see NOTES.md.
