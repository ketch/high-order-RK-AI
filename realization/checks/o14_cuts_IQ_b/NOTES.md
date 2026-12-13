# Notes: check B of the cuts Q and I (order 14 / 24 stages, case A2)

Date: 2026-12-13. Checker B (independent recomputation) for the realization supervisor. Verdict and summary table:
`CHECK.md`. This file gives the method, the results with labels, the reproduction and what remains open.

Labels: [P] proved by hand, [X] exact computation over Q, [M] modulo a prime, [Q] quoted (location given),
[H] heuristic. No code from `cgpt/` was run or imported. ChatGPT's data file
`cgpt/order14-24/interior/end_checks/factors/prefix-invariant.jsonl` (one recorded line and the degree-69 factor on
it) was used only for comparison; its line is the one in `prefix_invariant.py` (`Random(987)`), and its factor is
`line_polynomial` of that file, as described in `interior/end_checks/README.md`, "Removing the rank-three Hankel
factor". The opening construction is reused from the checked own code `realization/checks/o14_a2_endcharts_b/a2lib.py`.

## 1. What is claimed, and the sources

`cgpt/order14-24/round4.md` (line 13): the 4-by-4 common-quartic cut Q and the degree-69 polynomial I "are the cuts of
round three and the prefix-invariant proof. We use their necessity on the corresponding physical openings, including
the prefix rank condition"; near line 47 the identity I Res(D,E)^3 J_4^15 = Res(F,B) is used to evaluate I on power
series. Definitions: `round3.md` ("A four-by-four quartic test"), `interior/end_checks/README.md` (sections "One
univariate opposite-prefix test", "Removing the rank-three Hankel factor", "A cubic in the double node and the
common-quartic test"), parent `README.md` Sections 1, 3, 6, 7.

## 2. Notation (all new symbols)

- t: local time at the left end; J p(t) = integral of p from 0 to t; B(t^i, t'^j) = i! j!/(i+j+1)! (README Section 1).
- S: the stage-eleven functional on polynomials with zero constant term and degree <= 7, S_j = S(t^j), 1 <= j <= 7.
  In A2 one may take S_j = B(t^j, (t' - (1-w)) g) (end_checks README); on a one-end point S is the signed normal of
  the six columns Q_2(f) = [f, tf, t^2 f, Jf, tJf, J^2 f] (rows t^1..t^7).
- G: the double node of stages 10 and 11 (genuine F2); H(p) = S((t-G) p), H_j = H(t^j) = S_{j+1} - G S_j.
- c, Y, X: the nodes of stages 4, 6, 8/9 of ordinary II-beta (in opening units c = 1, Y = k, X = x).
- e(t) = (t-c)(t-Y)(t-X); h = t(t-c/2) e(t) = (t-X) q with q = t(t-c)(t-c/2)(t-Y) (the distinguished opening member).
- Hk: the 3x4 Hankel matrix (H_{1+i+j}), i = 0..2, j = 0..3; p_j = (-1)^j det(Hk without column j);
  P_G(t) = sum_j p_j t^j.
- D = 2 S(J^2(t^2 P_G)), E = S(J^2(t P_G)), U = 2 H(J(t^2 P_G)), V = H(J(t P_G)) (polynomials in G, S);
  F = DV - EU, B = sum_i p_i D^i E^(3-i); Res(F,B) at prescribed G-degrees (7, 12), Res(D,E) at (3, 3);
  J4 = det(S_{1+i+j}), i, j = 0..3. I = Res(F,B) / (Res(D,E)^3 J4^15).
- R: the resultant of the three bihomogeneous forms P_G(c), D - cE, U - cV on P^1 x P^1 (bidegrees (3,3), (3,1),
  (4,1) in (G, c)); it vanishes exactly when they have a common zero.
- Sigma: the five physical equations (Section 4.1), linear in S.
- Common-quartic cut: F4(x) = f(t)/t = a_0 + ... + a_4 x^4; m_i = S(J^2 t^(i+1)) = S_{i+3}/((i+2)(i+3)),
  mu(x^i) = m_i; L(G) = mu((F4(x) - F4(G))/(x - G)) = S(J^2 q*) with q* = f/(t-G); M = the 4x4 matrix of round3.md
  (entries m_i, a_4 m_3, a_4 m_4, b, d); Q = det M.

## 3. The cut Q

### 3.1 Physical conditions [P, Q]
On the common-quartic component G is the physical extra root of f and q* = f/(t-G) (up to scale) lies in
V = U_5(9) (end_checks README, last section [Q]). Since J^2 V is in U_7(11) and S kills U_7(11) [Q], the physical
point satisfies (N1) F4(G) = 0, (N2) L(G) = S(J^2 q*) = 0, (N3) mu(F4) = S(J^2 f) = 0 (f is in V as well).
Checked [X] (`q_ideal.py`): L as defined equals the README formula; m_i = S_{i+3}/((i+2)(i+3)); f = (t-G) q* +
F4(G) t; S(J^2 q*) = L(G) and S(J^2 f) = mu(F4) as polynomial identities.

### 3.2 Necessity: an explicit cofactor certificate [X]
With v = (c_0, c_1, c_2, 1), the coefficients of Q3 = (F4(x) - F4(G))/(x - G) in the basis 1, x, x^2, a_4 x^3
(the x^3 coefficient of Q3 is a_4), each row of M v satisfies, as a polynomial identity in Q[a_0..a_4, m_0..m_4, G],
  (M v)_r = e_r(G) L(G) - F4(G) mu(s_r) + kappa_r mu(F4),  kappa = (0, 1, G, a_4 G^2),
where e_r is the r-th basis element and s_r = (e_r(x) - e_r(G))/(x - G). Cramer (adj(M) M v = det(M) v, last entry
of v equal to 1) gives
  **det M = A L(G) + B F4(G) + C mu(F4)**
with explicit polynomials A, B, C (40, 39 and 29 terms), verified by expansion [X]. So Q lies in the ideal of the
three physical conditions, with no saturation and no division (in particular a_4 != 0 is not needed).
[P] Interpretation: Q3 is in the kernel of the Gram matrix of mu on Q[x]/(F4) when F4(G) = L(G) = 0.

### 3.3 Comparison with round3.md [X]
ChatGPT's identity Res_{4,3}(F4, L) = a_4^5 det M (homogeneous resultant at degrees 4, 3) holds after the
substitution m_i -> a_4 m_i (i < 4), a_4 m_4 -> -sum_{i<4} a_i m_i, i.e. modulo mu(F4) on a_4 != 0, as round3.md
states. My M is built from the text of round3.md; the earlier check `o14_a2_quartic_b2/quartic_cut.py` showed the
same membership on the chart q_1 = r_1 = 1 of the eleven-generator system; the certificate here is in general
coordinates.

### 3.4 Controls
- Planted [X] (`q_ideal.py`): three rational points with F4 = (x - G) * cubic and m solving L(G) = mu(F4) = 0:
  det M = 0. Negative: changing m_3 (L(G) != 0) or m_4 (mu(F4) != 0) gives det M != 0.
- Genuine common-quartic one-end points [M] (`i_controls.py quartic`): q* = t(t-1)(t-k)(t-x) in V = <h, q> of chart 3
  (my own test, not ChatGPT's cubic), f = (t-z) q* with the F2 flag, the tail det[Q_2(f), J^2 q] = 0, f_1 f_5 != 0 and
  rank six; S = normal of Q_2(f). At p = 101 (k = 6: four points; k = 9: three) and p = 1009 (k = 6: three points):
  S(J^2 q*) = S(J^2 f) = 0 and Q = 0 at every point; Q != 0 after S_4 -> S_4 + 1.

### 3.5 The common-quartic component [M]
`cq_curve_compare.py 101`: for k = 2..11 modulo 101, the x with q* = t(t-1)(t-k)(t-x) in V = <h, q> (my criterion,
chart 3 of a2lib) are exactly the roots of ChatGPT's common-quartic curve in `remaining.json` (data only), e.g.
x = 11, 74, 87 for k = 6 and 25, 42, 57 for k = 9. (Only some of them carry an admissible z: 3.4.)

## 4. The cut I

### 4.1 Physical conditions Sigma [P, Q]
From end_checks README ("One univariate opposite-prefix test") and parent README Section 3 [Q]: in genuine F2,
H = kappa N with N the stage-nine functional (kappa may be zero); in II-beta N((t-X) r) = nu (r(Y) - alpha r(c)),
alpha = (Y/c)^3 (6 (Y/c)^2 - 15 Y/c + 10); h is in U_5(9), so S(J^2 h) = 0 and N(J h) = 0. With
r = t^(1+i)(t-c)(t-Y) (r(c) = r(Y) = 0) this gives the five equations, linear in S,
  K_i := H(t^(1+i) e) = (Hk e)_i = 0 (i = 0, 1, 2),  S9 := S(J^2 h) = 0,  H9 := H(J h) = 0.
alpha is not needed. Checked [X] (`i_chain.py`): K_i = (Hk e)_i; the chart stage-nine moments of a2lib
(N_j = u A_j + v P_j) satisfy N_{j+1} - x N_j = v (k^j - alpha) and N(t^(1+i)(t-1)(t-k)(t-x)) = 0.

### 4.2 Sigma implies the three forms in (G, c) [X]
`i_chain.py`, exact identities in Q[S_1..S_7, G, c, Y, X]:
1. P_G(c) = -sum_{s<3} adj([Hk; (1,c,c^2,c^3)])_{3,s} K_s (Cramer; e(c) = 0 and e_3 = 1).
2. P_G(t) - p_3 e(t) = sum_s w_s(t) K_s with w_s from adj([Hk; (0,0,0,1)]).
3. D - cE = 2 p_3 S9 + sum_s K_s 2 S(J^2(t(t-c/2) w_s)) and U - cV = 2 p_3 H9 + sum_s K_s 2 H(J(t(t-c/2) w_s)).
4. F = (D - cE) V - E (U - cV); B - E^3 P_G(c) is a multiple of D - cE.
So P_G(c), D - cE, U - cV, F, B all lie in the ideal of Sigma. In particular F(G) = B(G) = 0 at the physical node, so
Res(F,B) = 0 (a homogeneous resultant at prescribed degrees vanishes at a common finite root) [P].
Degrees [X]: p_j, D, E have degree 3 in G, U, V degree 4, F degree 7; D, E, U, V have degree 4 in S.

### 4.3 From Res(F,B) = 0 to I = 0: two arguments

**Route A (closure; independent of the multigraded resultant) [P, X].** Let W be the set of (S, G, c, Y, X) with
Sigma = 0 and U0 the open set of nodes where the 5 x 7 coefficient matrix of Sigma has rank 5. Over U0, W is a
rank-2 vector bundle, so W_0 = W restricted to U0 is irreducible [P]. Res(F,B) vanishes on W (4.2). At the four
planted rational points of `i_controls.py planted` (nodes in U0, S random in the 2-dimensional solution space),
Res(D,E) J4 != 0 [X]; so on the dense open subset of W_0 where Res(D,E) J4 != 0, I = Res(F,B)/(Res(D,E)^3 J4^15) = 0,
and the polynomial I vanishes on all of W_0 and on the closure of its image. Hence **I(S) = 0 for every S that
satisfies Sigma with nodes in U0**, without the guard J4 != 0. This uses that I is a polynomial with
I Res(D,E)^3 J4^15 = Res(F,B) (4.4).
The complement Z0 of U0 (nodes where Sigma has rank < 5): the gcd of the 21 maximal minors is 1 [X]
(`sigma_rank.py`); Singular: dimension 2 in (G, c, Y, X), 1 for c = 1 (Sigma is quasi-homogeneous, so only the
ratios to c matter) [X] (`sigma_rank_c1.sing`). After saturating by Y X (Y-1)(X-1) (c = 1) the remaining part is
0-dimensional of length 32 [X] (`sigma_z0_c1.sing`): G is a root of G^2 (2G-1) (degree 9) and X (and Y, by the
symmetry Y <-> X of Sigma) a root of (7X^2-7X+1) (degree 18) (degree 6)^2. So **Z0 consists of degenerate nodes
(Y or X equal to 0 or to c) and finitely many node ratios (G/c, Y/c, X/c)**. Modulo 211 (`z0_test.py 211 -1`), the
rank drops at 431 node triples with c = 1: the lines (Y, X) = (0, 1) and (1, 0) for every G, five points with Y X = 0,
and four nondegenerate points, (G, Y, X) = (64, 24, 165), (64, 165, 24), (106, 6, 206), (106, 206, 6) [M].
Hence route A gives I(S) = 0 at every physical S whose nodes c, Y, X are nonzero with Y, X != c (opening guards [Q])
and whose node ratios are not among the finitely many exceptional ones. At the two exceptional ratio classes found
modulo 211, a random S in the 3-dimensional solution space has Res(D,E) J4 != 0 and I(S) = 0 [M] (`z0_test.py 211 64`,
`211 106`), so route A extends there as well (fibrewise closure); the other exceptional classes are covered by route B.

**Route B (ChatGPT's argument via R) [P, X on lines].** For independent coefficients,
Res_G(F, B) = kappa R Res_G(D, E)^3 (end_checks README, "To verify the first division"); I reviewed the argument:
both sides vanish on the same two irreducible hypersurfaces; R has degree 7 in the coefficients of P_G and Res(D,E)
none, and Res(F,B) has degree 7 in those of B, so R appears once; the (D,E)-degrees 33 = 15 + 6*3 give the exponent
3. Check [X] (`gen_coeff.py`, `gen_compare.py`): on two random rational lines in the 34-dimensional coefficient space,
Res(F,B) (degree 52) is divisible by Res(D,E)^3 (degree 6) and the quotient (degree 34) equals, up to a constant, the
eliminant of (G, c) from the three forms computed by Singular over Q (squarefree, degree 34). Specializing to S and
cancelling Res(D,E)(S) (nonzero polynomial) gives R(S) = kappa J4^15 I(S); every physical S has a common affine zero
(G, c), so R(S) = 0, and I(S) = 0 whenever J4(S) != 0. This covers Z0 as well, but needs J4 != 0 (quoted from the
end_checks README, "Removing the rank-three Hankel factor"; not rechecked here).

### 4.4 I itself: polynomiality, degree, comparison [X on lines, P quoted]
`i_lines.py`: Res(F,B), Res(D,E), J4 on a line S0 + lam S1 by exact interpolation over Q (202 + 6 integer nodes,
degree bounds 201, 24, 4 checked at the extra nodes), then exact division.

| Line | deg Res(F,B) | deg Res(D,E) | deg J4 | divisible | deg I | mult. of J4 in Res(F,B) / Res(D,E) / I |
|---|---:|---:|---:|---|---:|---|
| ChatGPT's recorded line | 201 | 24 | 4 | yes | 69 | 24 / 3 / 0 |
| random seed 1 | 201 | 24 | 4 | yes | 69 | 24 / 3 / 0 |
| random seed 2 | 201 | 24 | 4 | yes | 69 | 24 / 3 / 0 |
| random seed 3 | 201 | 24 | 4 | yes | 69 | 24 / 3 / 0 |
| transverse example (S_{j+1} = 1 + 2^j + 3^j, S_7 + lam) | 51 | 6 | 1 | yes | 18 | orders at lam = 0: 24 / 3 / 0, J4 order 1 |

- **On ChatGPT's recorded line my I equals ChatGPT's recorded degree-69 factor exactly (ratio 1)** [X], and it is
  irreducible over Q (sympy factorization) [X]. With ChatGPT's argument (a factor of I would keep its degree on a line
  where the full degree 69 is kept) this gives irreducibility of I over Q [P].
- On every line J4 divides Res(D,E) exactly three times [X]; this matches ChatGPT's ord_{J4} Res(D,E) = 3.
- Global polynomiality of I (divisibility of Res(F,B) by Res(D,E)^3 J4^15 in Q[S]) is ChatGPT's [P] argument (order
  >= 24 of Res(F,B) along J4 = 0 by a Weierstrass/valuation argument at a generic point, order <= 3 of Res(D,E)); I
  reviewed it and found it sound, and its computational inputs (orders 1, 3, 24 at the transverse example, degree 69)
  are reproduced. My line computations are [X] on each line; they are evidence, not a proof, for divisibility in
  Q[S] (a random line can only fail to detect non-divisibility on a proper Zariski-closed set of lines).

### 4.5 The zero set of I on a line equals the physical locus [X on one line]
On random line seed 1 (`sigma_elim.py`, `forms_elim.py`, `compare_elim.py`; Singular over Q and modulo 32003):
- eliminating (G, c, Y + X, YX, u) from Sigma with u c = 1 gives a degree-69 eliminant equal to I on the line up to a
  constant [X];
- eliminating (G, c) from P_G(c), D - cE, U - cV gives a degree-73 eliminant equal to J4 * I up to a constant [X].
So on this line the S with a physical solution of Sigma (c != 0) are exactly the 69 roots of I, and the S where the
three forms have a common affine zero are exactly the roots of J4 I. This is an independent characterization of I
(not via Res(F,B)/Res(D,E)^3) and shows the converse as well: I is the equation of the closure of the Sigma locus,
at least on this line.

### 4.6 Controls and the rank-drop locus
- Planted rational Sigma points [X] (`i_controls.py planted`): four node sets, S random in the solution space:
  P_G(c) = D - cE = U - cV = 0, Res(D,E) J4 != 0, Res(F,B) = 0, so I = 0. Negative: S_1 + 1 or S_7 + 1 gives
  Res(F,B) != 0 with Res(D,E) J4 != 0, so I != 0.
- Genuine regular one-end points [M] (`i_controls.py end`): chart 3 (II-beta) of a2lib, lambda from the F2 flag,
  tail, rank six, G from (t-G) h in <f, tf, Jf>, S = normal of Q_2(f). Found: p = 101, k = 2: x = 75, G = 71;
  p = 1009, k = 2: x = 339, G = 566 (the same point as ChatGPT's control in `one_variable_prefix.py`, found
  independently); p = 10007, k = 3: x = 3648, G = 4448 (k = 5 at p = 10007: none). At each: H is proportional to the
  chart stage-nine moments (the physical claim H = kappa N), Sigma = 0, the three forms vanish at (G, 1),
  Res(D,E) J4 != 0 and Res(F,B) = 0, so I = 0; S_1 + 1 gives I != 0.
- Genuine common-quartic one-end points [M]: Sigma = 0 there too, but Res(D,E) = 0 modulo p at every point found.
  `i_eval_mod.py` evaluates the polynomial I there by deformation along two lines (degree bounds as above):
  I(S) = 0 at both points tested at p = 1009 (J4 != 0), I != 0 after S_1 + 1. So the necessity of I extends to these
  ends, where the quotient formula cannot be used directly.
- Z0 points modulo 211: I = 0 at random S in the fibre (4.3).

## 5. What is not checked
- The physical inputs (Section 3.1 and 4.1: S kills U_7(11), J^2 V in U_7(11), the common-quartic structure
  f = (t-G) q*, H = kappa N in genuine F2, the II-beta stage-nine recurrence, h in U_5(9)) are quoted [Q]; they are
  confirmed on genuine one-end points modulo primes [M], not re-derived from the tableau theory.
- J4 != 0 on remaining ends (needed by route B) is quoted, not rechecked.
- Global divisibility of Res(F,B) by Res(D,E)^3 J4^15 in Q[S]: ChatGPT's [P] argument reviewed; [X] only on lines.
- The generic identity Res(F,B) = kappa R Res(D,E)^3: [P] argument reviewed, [X] on two lines.

## 6. Corrections made during the work
Two bugs in my control scripts were found and fixed before the results above were recorded: an index shift in the
printed values S(J^2 q*), S(J^2 f) of the common-quartic control (Q itself was computed correctly), and a random
combination in `z0_test.py` that drew new coefficients for every moment (so the test point did not satisfy Sigma and
gave I != 0). Also, a first lex computation in `sigma_z0_c1.sing` used `fetch` (maps variables by position) and
mislabelled the variables; the recorded run uses `imap`.

## 7. Reproduction
Laptop (each under a minute): `python3 q_ideal.py`, `python3 cq_curve_compare.py 101`, `python3 i_chain.py`, `python3 i_controls.py planted`,
`python3 i_controls.py end 1009 2`, `python3 i_controls.py quartic 101 6`, `python3 sigma_rank.py`,
`python3 i_lines.py cgpt` (25 s), `python3 gen_coeff.py 1`, `python3 compare_elim.py 1 0 logs/forms_elim_s1_q.log
logs/sigma_elim_s1_q.log`, `python3 gen_compare.py 1 2`.
Workstation (Python 3.12 with SymPy 1.14 in a venv; Singular 4.4.1; scripts `jobs/run_lines.sh`, `jobs/run_sing.sh`,
one core each, memory capped): `i_lines.py random 1|2|3`, `i_lines.py transverse` (35 s each);
Singular `forms_elim_s1_q.sing`, `sigma_elim_s1_q.sing`, `forms_elim_s1_p32003.sing`, `sigma_elim_s1_p32003.sing`,
`gen_coeff_1.sing`, `gen_coeff_2.sing`, `sigma_rank_c1.sing`; `i_eval_mod.py 1009 6 159 155`, `i_eval_mod.py 1009 6
159 433`; `i_controls.py end 10007 3`, `i_controls.py quartic 1009 6`; `z0_test.py 211 -1 0 1` (full scan, about 15 min),
`z0_test.py 211 64 2 1`, `z0_test.py 211 106 2 2`; Singular `sigma_z0_c1.sing`. The .sing files are generated by
`sigma_elim.py SEED CHAR`, `forms_elim.py SEED CHAR`, `gen_coeff.py SEED`.
