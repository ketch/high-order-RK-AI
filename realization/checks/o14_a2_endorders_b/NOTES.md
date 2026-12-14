# Order 14 / 24 stages, case A2: exact endpoint orders, second independent check

Date: 2026-12-14. Checker: o14_a2_endorders_b. Task: an exact, independent check of the endpoint orders that give
the lower bounds w^240 (mixed norms, common quartic / regular) and w^833 (w-1)^833 (regular / regular) in
`cgpt/order14-24/round4.md` (FINDINGS 215). The verdict, the table and the comparisons are in `CHECK.md`; this
file gives the method, the results with labels, how to reproduce, and what is open.

Labels: [P] proved here by hand; [X] exact computation (integers, rationals, number fields); [M] modulo a prime;
[N] numerical; [Q] quoted (location given).

Sources read: `cgpt/order14-24/round4.md`, `quartic-certificate.md`, `round3.md` (the cut Q),
`interior/README.md` (Branch 3: the eight central forms), `interior/end_checks/README.md` (the cut I, the
order-40 curve), `interior/last_pair/README.md` (A2 sections: the matrix M(w,h)), `README.md` Sections 1 and 6,
`round4.log` (data: ChatGPT's per-leaf orders and limits, read for the comparison only), FINDINGS 215, 233,
238, 244, and `realization/checks/o14_round4_b/` (the earlier numerical check). No ChatGPT code was read, run or
imported. `realization/checks/o14_round4_a/` was read only after the tables were complete (CHECK.md,
Section 6). One data file of another check was used as a cross-check of the forms:
`realization/checks/o14_a2_quartic_b2/central.json`.

## Notation

- w: the middle node; t' = 1 - t; f = f_1 t + ... + f_5 t^5 (left quintic), g = g_1 t' + ... + g_5 t'^5 (right
  quintic); B(t^a, t'^b) = a! b!/(a+b+1)!.
- The eight central forms B(Op f, g), Op = L, Lx, LJ, Lx^2, LxJ, J^2, xJ^2, J^3 with L = x - w, x = multiplication
  by t, J = integration from 0. A(w,f): the 8 x 5 matrix with A(w,f) g = (the eight forms).
- h = (1,3,-4,7,13) (round4.md); yg = (3,-7,2,5,-4) (own choice). Y = yg(g)/h(g), a coordinate of the right
  shape (ChatGPT used y(f)/h(f) on the left shape, with another y).
- M(w,u): the 70 x 70 matrix of the hyperplane u.g = 0 (rows: the 70 four-subsets r of the forms, entry: the
  coefficient of a quartic f-monomial in det[u; A_r(w,f)]). If (f,g) is a central pair with u.g = 0, then
  M(w,u) v4(f) = 0, v4(f) = the 70 quartic monomials of f.
- D(w,Y) = det M(w, yg - Y h); R(w,Y): D divided by w^30 (w-1)^20 and by the constant linear factors.
- H_g(w) = det M(w,h)/(w^30 (w-1)^20) and H_f(w) = H_g(1-w), as in round4.md.
- At x0 in {0, 1}: w - x0 = tau^e on a branch; d = degree of the branch's coefficient field (the number of sheets
  represented for a fixed choice of tau). Orders q = ord_tau Q~, l = ord_tau I_L~, r = ord_tau I_R~ on the
  normalized shapes f/h(f), g/h(g); a branch contributes (d/e) min(q,r) to the mixed and (d/e) min(l,r) to the
  regular w-order.
- Q: the common-quartic 4 x 4 determinant of round3.md (a_i = f_(i+1), m_i = S_(i+3)/((i+2)(i+3)),
  S = S(g, 1-w)). I = Res_(7,12)(F,B)/(Res_(3,3)(D,E)^3 J_4^15), interior/end_checks/README.md. Moments
  S_i(sh, c) = B(t^i, (t'-c) sh(t')), i = 1..7; I_L = I(S(g, 1-w)), I_R = I(S(f, w)).
- Psi^mix_z = H_f^69 H_g^4 Norm(Q~ + z I_R~), Psi^reg_z = H_f^69 H_g^69 Norm(I_L~ + z I_R~) (norms over the 40
  points of the moving fibre).

## Results

1. **[X] Endpoint table.** Exact Newton-Puiseux expansions of all 40 moving sheets at w = 0 and at w = 1
   (19 branches at each point), with exact shapes f, g along each sheet and exact orders of Q~, I_L~, I_R~.
   **Every one of the 3 x 19 orders at each point is exact** (not only a lower bound). Totals at w = 0:
   mixed sum (d/e) min(q,r) = **240**, regular sum (d/e) min(l,r) = **833**; at w = 1: regular **833**
   (computed directly at w = 1, not by reflection), mixed 0. The table is in CHECK.md, Section 2.
2. **[X] Normalizing factors.** det M(w,h) has degree 175 and exact orders 30 at w = 0 and 20 at w = 1, so
   H_g has degree 125 and H_g(0) H_g(1) != 0; hence H_f(0) H_f(1) != 0, and the powers of H_f, H_g contribute
   order 0 at both endpoints. In addition, on every sheet h(f(0)) != 0 and h(g(0)) != 0 (asserted per sheet).
3. **[X] Single-norm totals.** Sum (d/e) q = 244, sum (d/e) l = 1756, sum (d/e) r = 1032 at w = 0, and
   0, 1032, 1756 at w = 1: exactly the orders of N_Q, N_(I_L), N_(I_R) found modulo primes by check B and by
   ChatGPT [M]. Since every entry is exact, this is an independent consistency check of the whole table.
4. **[P] Logic.** Lower bounds (this check) plus the modular upper bound (FINDINGS 215, checked twice) give the
   rational gcds exactly: gcd(Psi^mix_1, Psi^mix_2) = w^240, gcd(Psi^reg_1, Psi^reg_2) = w^833 (w-1)^833.
   A physical middle node w0 is not 0 or 1 (README Section 6, [Q] with the argument rederived), so no physical
   pair exists in these two assignments. Section 4 of CHECK.md.
5. Controls (CHECK.md, Section 3): synthetic Puiseux test, determinant precision tests, transcription tests of Q
   and I with negative controls, a designed moment vector on which I vanishes, perturbation of a sheet that
   changes the orders, the moving fibre at w = 2 modulo 999983 by msolve equal to R(2,Y), and agreement with
   check B's numerical orders on every sheet.

## Method

### 1. Forms [X]
`code/forms.py` builds the eight forms from the definitions with rational arithmetic, scales each to a primitive
integer form, and checks: equal to `o14_a2_quartic_b2/central.json` (an independent regeneration that matched
ChatGPT's tensors); the ten constant sections (t^j, g_j) and (f_j, t'^j) satisfy all eight forms identically in w;
the first five forms are linear in w, the last three constant (`logs/forms.log`).

### 2. The plane model R(w,Y) [X, P]
`code/buildM.py` builds M(w,u) = sum_(c,e) u_c w^e M_(c,e) with integer 70 x 70 matrices M_(c,e). Row r has
w-degree #(r intersect {forms 1..5}); the row degrees sum to 175, so deg_w D <= 175 and every adjugate entry has
w-degree <= 175; deg_Y D <= 70, adjugate entries <= 69 (M is linear in u) [P].

`code/grid.py`: at w0 = 2..179 and Y0 = 10..80, exact integer determinants of M(w0, yg - Y0 h) (FLINT) and three
adjugate columns adj = det M^-1 (exact rational solve, asserted integral), only the 25 entries at the monomials
f_m^3 f_i; exact interpolation in Y (one extra node checks the adjugate degree). `code/interp_w.py`: exact
interpolation in w from 176 consecutive nodes by forward differences (integrality of the divided differences
asserted), two extra nodes checked. Result: D(w,Y) and the adjugate entries as exact integer polynomials.

`code/puiseux.py` (`logs/puiseux_tree.log`) [X]: the least orders of D at w = 0 and w = 1 are exactly 30 and 20;
the factors (Y - lambda_c) of the ten constant sections divide D exactly with multiplicities 1,2,3,4,5 on each
side (30 in all); the quotient R has Y-degree 40, w-degree 125, w-content 1; lc_Y R has degree 125 and is nonzero
at 0 and 1. The top Y-coefficient of D is det M(w,h): degree 175, orders exactly 30 and 20.

Identification [P, M, Q]. (i) For every moving point (f,g) over w, Y = yg(g)/h(g) is a root of D(w,.)
(kernel argument above). (ii) At w0 = 2 modulo p = 999983, msolve (current-source build f5216f9) solves the eight
forms in the chart f_1 = g_1 = 1 with u f_5 g_5 = 1 (which removes the constant sections, each having an outer
coefficient zero) and Yv h(g) = yg(g): 40 solutions, separating element Yv, and its eliminating polynomial
equals R(2,Y) mod p, which is squarefree and nonzero at all ten lambda_c (`code/fibre_check.py`,
`logs/fibre_check.log`) [M]. The 40 simple solutions lift (Hensel) to 40 distinct admissible central pairs at
w = 2 over the p-adic numbers; by [Q] (at w != 0, 1 there are at most 40 admissible pairs, all on the residual
curve: interior/end_checks/README.md, checked twice, FINDINGS 244, Q22) these are the moving fibre. Hence the 40
moving Y-values over Q(w) are distinct and differ from every lambda_c, so they are 40 distinct roots of R, and
R = lc_Y(R) prod_k (Y - Y_k) over the algebraic closure of Q(w) [P]. Consequently the Puiseux roots of R at
w = 0, 1 are exactly the Y-coordinates of the 40 sheets of the moving curve.

### 3. Newton-Puiseux [X]
Own code (`puiseux.py`): factor R(x0, Y) over Q; at a root of multiplicity mu, lower Newton polygon of the
translated polynomial on (j, ord_t coeff_j), j <= mu; for an edge of slope p/q (lowest terms) substitute
t = tau^q, Y = tau^p (c + Y'), divide by the edge value, translate by a root c of the edge polynomial (factored
over Q). Nonterminal roots are asserted rational (they are, at both points); a terminal root c of an irreducible
edge factor chi with multiplicity one defines the field K = Q[c]/chi, and Newton iteration gives the unique series
(unit Y-derivative asserted). Each branch represents d = [K:Q] sheets for a fixed tau; the counts are checked
edge by edge and add up to 40 at both points. At w = 0 the sheets have 16 distinct limits Y(0) (14 rational, two
conjugate quadratic); ramification occurs only in three branches (e = 2, 2, 4); branch fields have degree up to
5. At w = 1: 9 distinct rational limits Y(0), again 19 branches with e = 2, 2, 4.

### 4. Shapes on each sheet [X, P]
(`sheets.py`) On a branch the exact series Y(tau) is substituted into the 25 adjugate entries of one column (the
common factor w^26 at 0, (w-1)^16 at 1 of that column removed by exact polynomial division first). Since R = 0 on
the sheet, M has a kernel; a nonzero adjugate column (certified by a nonzero entry to precision) means corank
one, so the column is lambda v4(f) and f is proportional to the row (adj[f_m^3 f_i])_i for an m with f_m != 0.
Then g spans the kernel of A(w,f): a 4 x 4 minor vector of four rows that is nonzero to precision proves rank
four, so g is proportional to it. Per sheet the code asserts: all eight forms vanish to the working precision,
yg(g) - Y h(g) = 0 to precision, h(f(0)) != 0, h(g(0)) != 0; it records f(0), g(0).

### 5. Orders with exact precision tracking [X, P]
Truncated series over K are stored with their exact absolute precision N (`kseries.py`): products use
N = min(N1 + v2, N2 + v1), divisions only by T^v times a unit. An order is reported as exact only when the series
is nonzero below its precision; otherwise only ord >= N. Determinants of series matrices (Sylvester matrices of
sizes 19 and 6) use full pivoting by least valuation; if the least lower bound sits on an unresolved entry the
routine stops and returns the valid lower bound (pivot valuations plus the row minima); otherwise all entries stay
known to absolute precision N and the determinant order is exact. For I the order is
ord Res(F,B) - 3 ord Res(D,E) - 15 ord J_4 only when all three are exact (they are, on every sheet); a lower bound
is used otherwise. So truncation cannot overstate an order. Precision used: tail precision 100 on all branches
and 260 on the two e = 4 branches (where 100 left I unresolved); after the shape recovery the precision of f, g
was at least 58 on every other branch and 187 on the e = 4 branches.

The transcriptions of the cuts were tested (CHECK.md, Section 3).

## Reproduction

Workstation, python 3.12 venv with python-flint 0.9 and sympy; msolve from current source. `code/run_all.sh`
lists the steps. Costs (one core each): grid 3 x 2.5 min, interpolation 1 min, tree 15 s, per-sheet orders from
seconds (rational branches) to about 16 min (the two degree-5 branches) at precision 100, and 4-5 min per e = 4 branch at
precision 260; peak resident memory below 1 GB. The large intermediate file data/polys.pkl (202 MB: D(w,Y) and the adjugate
entries) stays on the workstation (SHA-256 in `logs/data_sha256.txt`); the grid files (520 MB) were deleted, since
`grid.py` regenerates them in about 8 core-minutes. Logs: `logs/`.

## Open / not done here

- The quoted inputs (CHECK.md, Section 4): README Section 6 (independence of the four central columns, which gives
  w != 0, 1), the residual-curve facts (FINDINGS 244, Q22), the necessity of Q = 0 and I = 0 (FINDINGS 238), and
  the modular upper bound (FINDINGS 215, checked twice). Not rechecked here.
- No claim is made about the B-B pairs or any other part of the order-14 case split.
