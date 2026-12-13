# Exact check: README Sec. 8, valuation two, endpoint end II-beta F4 with a_{11,10} = 0

Date: 2026-12-13. AI agent (Claude), for the realization supervisor; not peer reviewed.
Object: the last sub-case of the order-14 / 24-stage case split that was checked only modulo primes:
`cgpt/order14-24/README.md`, Section 8, valuation two (m = 2), endpoint end in state II-beta, flag F4,
a_{11,10} = 0 (the last bullet of "the valuation-two left-state analysis" and the paragraph "For the
valuation-two II-beta F4 test at the left end"). The earlier second check (`../o14_section8_b/CHECK.md`,
Sec. 4) had this case at level [M] only.

Labels: [P] proved here by hand; [X] exact computation over Q (my own code, or Singular's standard bases
over Q); [M] modulo a prime only; [Q] quoted, with location; [R] a statement of the README reproduced.

Notation (as in the README and check B). b: the scalar of the endpoint relation t(t-k)f = (a + bt)Jf + dJ^2 f;
k != 0: the physical central node; f(t) = sum_i k^{5-i} F_i t^i with F_2 = 1, F_3 = b - 10,
F_4 = (b-10)(b-11)/4, F_5 = (b-10)(b-11)(b-12)/60; g = t + g_2 t^2 + ... + g_5 t^5: the opposite-end partner
(g_1 != 0, normalized to 1); w = (1, g_2, ..., g_5); B(t^i, t^j) = i! j!/(i+j+1)!; n_j = B(J^2 g, t^j),
j = 1..6; c, Y, X: physical opening nodes c_4 = c_5, c_6, c_8 = c_9 of the endpoint end; lam: the beta
proportionality (may be zero); N7(j) = c^5 Y^j - Y^3 (6Y^2 - 15Yc + 10c^2) c^j (the stage-seven row on t^j);
M: the 6 x 5 matrix of the middle moments B(t^a J^d f, t^j), rows (a,d) = (0,1), (1,1), (2,1), (0,2), (1,2),
(0,3) in this order (row indices 0..5), columns j = 1..5; P_2(b,k): the README's degree-5 curve.

## 1. Verdict

**[P, X, Q] The sub-case is excluded in characteristic zero, by a route independent of ChatGPT's code and
different from the README's route.**

1. [P, X] Every solution of the direct system for this sub-case (Sec. 2) with k != 0 has
   b in {6, 7, 8, 10, 11, 12} or 17b^3 - 199b^2 + 96b + 3312 = 0. This uses neither the stage-seven
   equation on f (E13) nor c, Y, Y - c != 0.
2. [P] b = 10, 11, 12 give F_5 = 0, impossible for the quintic f.
3. [X] b = 8 is excluded directly: at b = 8 the chart system of Sec. 3.6 (with E13, saturated by
   k c Y (Y-c)) has the unit ideal as standard basis over Q (Singular).
4. [Q, X] b = 6, b = 7 and the roots of the cubic are finite-shape orbits with m = 2 (with H of degrees 5, 5
   and 15) that fail the opposite-end opening tests: README Sec. 8, "Checking the finite orbits", and the
   independent recomputation in `../o14_section8_b/CHECK.md`, Sec. 5 (all 43 orbits excluded at two sets of
   places, [X] with the lifting argument; `../o14_section8_b/logs/s3_orbits.log`, entries "a = b - 6 m 2",
   "a = b - 7 m 2", "a = b - 8 m 2", "a = 17*b**3 - 199*b**2 + 96*b + 3312 m 2"), and ChatGPT's log
   `cgpt/order14-24/checks.log`, lines 610, 619, 637, 646 ("candidate 2 parameter ... unexcluded []").
   b = 8 (H of degree 4) is on the same list. (The README's own route for this case ends with integer
   factors, a degree-14 factor and one allowable factor of degree three [R]; I did not identify that cubic.)
5. Positive controls: at b = 6, at b = 7 and at the roots of the cubic the **complete** direct system
   (with E13) has solutions over C [X] (Singular at b = 6, 7: dimension 0, 40 and 20 solutions with
   multiplicity; at the cubic an explicit solution over a degree-15 number field, verified by exact
   reduction), so the left-end equations alone cannot exclude these values and the method keeps them; the planted-point controls of Sec. 4 pass [X]; modulo
   1073741827 the elimination ideal of the same hypotheses is (b-6)(b-7)(17b^3-199b^2+96b+3312) [M],
   consistent with item 1.

What is quoted: the reduction of the sub-case to the direct system (README Sec. 8 and Sec. 3 [Q], as set up
by check B, whose 13 polynomials I rebuilt and matched exactly [X]); the orbit exclusions of item 4.

## 2. The direct system [Q, X]

Unknowns b, k, g_2..g_5, lam, X, c, Y. Equations:
* the six middle zero moments B(t^a J^d f, g) = 0 (README Sec. 8, first paragraphs; Secs. 6-7) [Q];
* the left stage-nine row N = B(J^2 g, .) (README Sec. 8, last valuation-two bullet: J g vanishes through
  the opposite stage 13 and J^2 g through 15 because a_{11,10} = 0) satisfies the II-beta relations of
  README Sec. 3 at physical scale: eq_j := n_{j+1} - X n_j - lam N7(j) = 0 for j = 1..5, and
  120 N(J^2 q) = 4n_6 - (9c+6Y) n_5 + (5c^2+15cY) n_4 - 10c^2 Y n_3 = 0 with q = t(t-c)(t-c/2)(t-Y) [Q];
* E13 = N7(f)/(cY(Y-c)) = 0 (the stage-seven row kills f) [Q]; not needed for item 1.

`code/v2lib.py` builds these from the README formulas; `code/s0_compare.py` checks that each of the 13
polynomials equals the corresponding polynomial of check B (`../o14_section8_b/v2chart_32003.sing`) times a
nonzero rational constant [X] (`logs/s0_compare.log`).

## 3. The argument for item 1

All identities below are checked exactly in `code/cert_v2f4.py` (log `logs/cert_v2f4.log`, about 3 s with
sympy); the pointwise arguments are [P].

**3.1 Elimination of lam and X, Y [P, X].** Put h_j = n_{j+1} - X n_j. The sequence N7(j) satisfies
N7(j+2) = (c+Y) N7(j+1) - cY N7(j) and 6 N7(5) - 15c N7(4) + 10c^2 N7(3) = 0 identically. Hence
R_i := eq_{i+2} - (c+Y) eq_{i+1} + cY eq_i (i = 1, 2, 3) and R_4 := 6 eq_5 - 15c eq_4 + 10c^2 eq_3 do not
contain lam [X], and they vanish at every solution. With
   D = 6n_5 - 15c n_4 + 10c^2 n_3,  A = 6n_6 - 15c n_5 + 10c^2 n_4,  Bp = 4n_6 - 9c n_5 + 5c^2 n_4
one has R_4 = A - X D and 120 N(J^2 q) = Bp - Y D [X]. Put H_j = n_{j+1} D - n_j A and
   rho_i = D H_{i+2} - (cD + Bp) H_{i+1} + c Bp H_i   (i = 1, 2, 3),
homogeneous of degree 3 in n = (n_1..n_6), free of X, Y, lam. **At every solution rho_i = 0**: if D != 0,
then X = A/D, Y = Bp/D and rho_i = D^2 R_i = 0 (identity checked after this substitution [X]); if D = 0,
then A = Bp = 0 and every term of rho_i contains D or Bp.

**3.2 The partner from four middle rows [P, X].** Let R be the rows (1,1), (0,2), (1,2), (0,3) of M, v the
vector of signed 4 x 4 minors of M_R (so M_R v = 0 identically), gamma_R the gcd of its entries and
u = v / gamma_R (integer coefficients after clearing denominators). Then gamma_R = const k^4 (b-11)(b-10)^2
and u has total degree 4 in (b, k) [X]. At a solution (k != 0, b != 10, 11) gamma_R != 0, and M_R w = 0:
if v != 0 the 4 x 5 matrix M_R has rank 4 and its kernel is the line of v, so u is a multiple of w;
if v = 0 then u = 0. In both cases u = mu w for a scalar mu (possibly 0), so n(u) = mu n(w) and, by
homogeneity, **rho_i(n(u), c) = mu^3 rho_i(n(w), c) = 0**. No case of a vanishing cofactor vector has to
be treated separately. (The README's chart uses rows (0,1), (1,1), (0,2), (1,2), whose cofactors have
higher degree and whose zero locus gives its degree-14 factor.)

**3.3 Factorization [X].** As polynomials in Z[b, k, c], up to nonzero rational constants:
   rho_2(n(u), c) = k^4 (b-12)(b-6) Phi_2,   rho_3(n(u), c) = k^4 (b-12)(b-6) Phi_3,
where Phi_2 and Phi_3 are binary forms in (c, k) over Z[b] of degrees 5 and 6. Put gamma = c/k (k != 0):
Phi_2 = k^5 r_2(b, gamma), Phi_3 = k^6 r_3(b, gamma), with r_2, r_3 of degree 5 in gamma (degrees 6 and 5
in b; printed in `logs/s5_homog_1345.log`).

**3.4 Resultant [P, X].** If b != 6, 12 at a solution, then r_2(b, gamma) = r_3(b, gamma) = 0 for
gamma = c/k, so the Sylvester determinant of formal degrees (5, 5), Res_gamma(r_2, r_3)(b), vanishes
(the Sylvester matrix annihilates (gamma^9, ..., 1); no condition on leading coefficients is needed).
Exactly:
   Res_gamma(r_2, r_3) = const (b-12)^6 (b-11)^8 (b-10) (b-8)^8 (b-7)^4 (17b^3 - 199b^2 + 96b + 3312).
This gives item 1. (The other four 4-row subsets of rows 1..5 give rho's with the same degrees and term
counts, `logs/s3_rho.log`, as expected since rows 1..5 of M have rank at most 4 identically, Sec. 5; only
R = (1,1), (0,2), (1,2), (0,3) is used.)

**3.5 The remaining values in the chart [X]** (`code/s7_values.py`, `logs/s7_values.log`). P_2(6,k) and
P_2(7,k) are irreducible quintics, P_2(8,k) = 240 k (1001k^4 - 1430k^3 + 660k^2 - 110k + 5), and
Res_b(cubic, P_2) is irreducible of degree 15 in k; u(b,k) != 0 at all these points. At b = 6, rho_1, rho_2,
rho_3 vanish identically on P_2 = 0 (there n(u) is a geometric sequence with ratio k). The common roots of
r_2 and r_3 are the roots of 10 gamma^2 - 15 gamma + 6 at b = 7, and gamma = 1, 2 at b = 8; in both cases, for
every root k of P_2(b,k)/k, rho_1(b, k, gamma k) has a common root with them. Over Q(beta), beta a root of the
cubic, r_2 and r_3 have one common root gamma (rho_1 not tested there). So rho_1, rho_2, rho_3 alone do not
remove 6, 7 or 8.

**3.6 b = 8 excluded directly [X]** (`code/s9_chart_sing.py`, `logs/chart_b8.log`). Chart system in
(k, c, Y): P_2(8,k), the ten 3 x 3 minors of the 5 x 3 matrix [n_{j+1}, n_j, N7(j)] at n = n(u) (they vanish
at every solution since (1, -X, -lam) is a kernel vector, and they are homogeneous in n), E12 at n(u), E13,
saturated by k c Y (Y-c). Singular 4.4.1 over Q: standard basis {1} (dimension -1). Hence no solution has
b = 8. This uses c, Y, Y - c != 0 (opening II [Q], README Sec. 8 "c, y, y-1 are nonzero by the opening").

## 4. Controls

* [X] Genuine solutions at b = 6 and b = 7 (`code/s11_genuine_sing.py`, `logs/genuine_b6.log`,
  `logs/genuine_b7.log`): with g = u/u_1 (on P_2 = 0 and where u != 0, u satisfies all six middle rows,
  since rows 1..5 have rank <= 4 identically and P_2 = 0 makes row (0,1) dependent on R), the complete
  system P_2, the five stage-nine equations (X, lam unknown), E12, E13, saturated by k c Y (Y-c) u_1, has a
  standard basis over Q of dimension 0 with 40 (b = 6) and 20 (b = 7) solutions counted with multiplicity.
  So these values are genuine for the left-end system and the method correctly keeps them. At b = 8 the
  same system has the unit ideal (`logs/genuine_b8.log`), as in Sec. 3.6.
* [X] Genuine solutions at the cubic (`code/s13_cubic_genuine.py`, `logs/s13_cubic_genuine.log`): in the
  number field L = Q[b,k]/(17b^3 - 199b^2 + 96b + 3312, P_2(b,k)) of degree 15, with gamma0 =
  17b^2/280 - 499b/2520 - 191/210 (the common root of r_2, r_3), c = gamma0 k, g = u/u_1, X = A/D, Y = Bp/D
  and lam from eq_1: k, u_1, D, c, Y, Y - c and N7(1) are nonzero in L, and the numerators of the five
  stage-nine equations, of E12 and of E13 reduce to zero (exact reduction modulo P_2, then the cubic).
* [X] Planted moment vectors (`code/s10_controls.py`, `logs/s10_controls.log`): 30 random rational
  (X, c, Y, lam) (lam = 0 in every fifth), n_1 solved from E12, n_{j+1} = X n_j + lam N7(j): rho_1 = rho_2 =
  rho_3 = 0 at all 30; after n_6 -> n_6 + 1 some rho_i is nonzero at all 30.
* [M] msolve (current-source build HEAD-f5216f9), modulo 1073741827, coefficients reduced, no parentheses
  (`code/s8_msolve_cross.py`, `logs/cross_1073741827.out`): the direct system without E13, saturated by k
  only (the hypotheses of item 1), has elimination ideal in b generated by (b-6)(b-7)(17b^3 - 199b^2 + 96b
  + 3312). It divides the polynomial of item 1, as it must. Check B found the same eliminant with E13 and
  the full saturation at three primes.
* [M] Independent spot check of Secs. 3.2-3.3 (`code/s12_modp_spotcheck.py`, `logs/s12_modp_spotcheck.log`):
  at 19 random points (b, k, c) modulo 1000003 the partner is taken as a nullspace vector of the four rows
  (Gaussian elimination, no cofactors) and rho_2, rho_3 are evaluated from their defining formula; the
  quotient rho_2 k r_3 / (rho_3 r_2) is the same constant at all 19 points, and at b = 6 rho_2 = rho_3 = 0.
* [X] My 13 polynomials equal check B's (Sec. 2).

## 5. Observations

* [X] Rows (1,1), (2,1), (0,2), (1,2), (0,3) of M are linearly dependent identically (the 5 x 5 minor
  without row (0,1) is zero, `logs/s2_curve.log`). The gcd of the six minors is const k^6 (b-11)(b-10)^2 P_2,
  and P_2 is irreducible over Q.
* Singular 4.4.1's `sat` returns the saturated ideal, not a list: `sat(I, nz)[1]` is its first generator
  only. Check B's script `../o14_section8_b/v2chart_32003.sing` uses `sat(I, nz)[1]` (that run was stopped
  before the saturation finished, so no result of check B is affected). My first chart runs had the same
  error; the runs reported here use `sat(I, nz)`. The b = 8 result was the unit ideal in both versions.
* Costs: everything in item 1 takes seconds (sympy); the Singular chart runs at b = 6, 7, 8 and the genuine
  runs at b = 6, 7, 8 took minutes each, under 0.5 GB; s13 took a few minutes in sympy. Not finished and
  stopped after about 45-57 minutes each (not needed): Singular standard bases of the chart system with b as
  a variable (`chart_general*.sing`), of the chart and genuine systems at the cubic (`chart_cubic.sing`,
  `genuine_cubic.sing`, `genuine_cubicext.sing`), and of the full 10-variable system at fixed b
  (`spec_*.sing`, superseded).

## 6. Limits

* Quoted, not rechecked here: the reduction of this sub-case to the direct system (README Secs. 3, 8;
  check B Sec. 2, steps 13-15, and Sec. 4), the opening facts c, Y, Y - c != 0 (used only for b = 8), and
  the orbit exclusions of item 4 (README Sec. 8; check B Sec. 5).
* I did not redo the README's own route (partner from rows (0,1),(1,1),(0,2),(1,2), the four Section 3
  II-beta generators, norms against P_2, the degree-14 and degree-15 factors). My route is a different
  elimination of the same equations.
* Singular's standard bases over Q are trusted as exact computations (item 3 and the controls only); item 1
  uses only sympy's exact polynomial arithmetic.

## 7. Files

`code/`: `v2lib.py` (system from the README formulas), `s0_compare.py`, `s1_implicit_modp.py`
(exploration: no form of degree <= 8 in n vanishes on the II-beta moment variety, modulo 1000003 [M]; not
used), `s2_curve.py`, `s3_rho.py`, `s4_norms.py` (not needed in the end; norms against P_2), `s5_homog.py`,
`s6_special_sing.py` (full system at fixed b in Singular; stopped, superseded by s11), `s7_values.py`,
`s8_msolve_cross.py`, `s9_chart_sing.py`, `s10_controls.py`, `s11_genuine_sing.py`, `s12_modp_spotcheck.py`,
`s13_cubic_genuine.py`, `cert_v2f4.py`
(self-contained certificate for item 1), `launch.sh`, and the generated Singular inputs. `logs/`: one log per
step. Reproduction: `NOTES.md`.
