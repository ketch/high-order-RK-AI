# Check A of `realization/rkn/NOTES.md` (explicit RKN methods for y'' = f(t, y))

Checker A, 2026-12-11. Line-by-line check of NOTES.md as of 05:58 workstation time (457 lines) and of its code.
Computations ran on the workstation (`~/rk_chk_rkn_a/`, cores 15 and 16, each job memory-capped); the scripts are in
this folder. Labels: [P] proved (checked by hand here), [X] exact computation over Q, [M] modulo a prime, [N]
numerical, [H] hypothesis.

Notation (as in NOTES.md): A = abar (strictly lower triangular), C = diag(c), d = weights of y' (HNW's b),
b = weights of y (HNW's bbar), bhat = b - d(I-C), nu_j = A C^j - C^{j+2}/((j+1)(j+2)), rho_j = d C^j A - d p_j(C),
p_j = (J*)^2 t^j; E_l, F_l, Ehat_k, Fhat_k and d_l = dim F_l, dh_k = dim Fhat_k as in NOTES.md 3.1; <f> = int_0^1 f.

## Verdict

**Holds with corrections.** Every result that the task lists holds. Theorems 2 and 3, Lemmas 1-6 and the reduction of
order 7 with 6 stages to 20 systems are correct as stated; the corrections concern gaps in the write-up that are easy
to fill and two statements of secondary importance:

1. Lemma 6 uses "Theorem 2 holds for generalized tableaux (A, C, eta, d, b) with the same proof". True, but the proof
   needs eta_1 != 0 (from the spanning property, as in `lem:min`) wherever NOTES uses "first entry = P(0)" (Lemma 2,
   Lemma 3(a), (c), (d)); the generalized RKN tableau should be defined (no condition A eta = C eta is needed, unlike RK).
2. The alternative systems T_i6 (branch START only, Section 3.9 continued) impose (c_k - c_2) u_k = 0 and
   nu_2 1 = (c_2/2) u. This needs c_2 != 0, which NOTES does not show. It holds: if c_1 = c_2 = 0 then A1 = c^2/2 gives
   abar_21 = 0, so stages 1 and 2 are identical and can be merged into a 5-stage method of order 7, against Theorem 2.
   This must be added before T_i6 are used in place of G_i6. (The 20 systems E_ij, G_i6 do not depend on it.)
3. Section 3.5, branch START only of (7, 6): "dh_4 = 2" is not forced by Lemmas 1-3 (`equality_cases.py 7 6` gives
   dh_4 in {2, 3}, and by hand the only bound is the cut (I) at l = 2, k = 4: 3 + dh_4 <= 6); "all cuts are tight" is
   not right for this branch. Nothing later uses it.
4. Section 2, "no other conditions arise [H]" for y'' = M(t) y can be made [P] (argument in item 1 below). Theorem 2
   for y'' = f(t, y) does not depend on it.

## 1. Order conditions (Section 2, `rkn_trees.py`, `check_rkn.py`)

Read against HNW I, Section II.14 (`literature/hairer vol1.pdf`, pp. 283-293): (14.8), Definitions 14.2, 14.7, 14.11,
Theorem 14.12 and Table 14.3. HNW's (14.23) is sum bbar_i Phi_i = 1/((rho+1) gamma) for SN-trees with rho <= p-1 and
(14.24) sum b_i Phi_i = 1/gamma for rho <= p, with rho = number of all vertices and gamma the RK gamma (2.17) of the
underlying tree. With d = HNW b and b = HNW bbar these are NOTES (D) and (B).

- The author's polynomial form is right [P]: for the underlying tree, the polynomial of a vertex is the product of
  J applied to the polynomials of its sons, so a meagre leaf gives t and a meagre vertex with fat son sigma gives
  J^2 Q_sigma; <Q> = 1/gamma, and <(1-t) Q> = <J Q> = 1/gamma of the tree with a new root, (rho+1) gamma.
- y'' = f(t, y) is covered by the autonomous theory: the component t has t'' = 0 and its stage values are
  x_0 + c_i h whatever abar is, so no row-sum condition arises [P].
- `chk_trees.py` [X]: my own enumeration of SN-trees (different representation), gamma from (2.17) as a product of
  subtree sizes, Phi from Definition 14.7. Numbers of SN-trees of orders 1..12: 1, 1, 2, 3, 6, 10, 20, 36, 72, 137,
  275, 541 (same as the author's); linear ones: Fibonacci 1, 1, 2, 3, 5, 8, ..., 144 (same). Gammas of orders <= 5
  equal the gamma column of HNW Table 14.3 (1, 2, 3, 6, 4, 8, 24, 5, 10, 20, 30, 60, 120). At 6 random rational
  tableaux (4 and 6 stages) the multiset of residuals of all conditions of order <= 8 (122 conditions), and of the
  linear ones of order <= 10 (231), equals that of `rkn_trees.residuals_exact`.
- `chk_series.py` [X] (no trees): exact power series in h of one step on a coupled, nonlinear, non-autonomous
  polynomial problem, against the exact Taylor series. Series orders: `s1_p2` 2, `s2_p3` 3, `s5_p6_exact_q12..q15` 6,
  Nystrom order 4 and 5 (HNW Table 14.2) 4 and 5, equal to the orders from the trees.
- `check_rkn.py` reruns as stated (Nystrom 4, 5; perturbation gives 2; RK4 via (14.5) gives 4).
- **Linear problems** (y'' = M(t) y). Sufficiency of the caterpillar conditions: write the problem as y'' = f(t, y)
  with f linear in y; a fat vertex can then have at most one son with a y-index, so elementary differentials of
  non-caterpillar trees vanish. Necessity [P]: take y'_0 = 0; the elementary differential of the caterpillar with
  sequence (k_1, ..., k_m) of leaf counts is then M^(k_1) ... M^(k_m) y_0 (all leaves are t-leaves), and these
  noncommutative monomials in independent matrices M^(k)(x_0) are linearly independent. So the [H] in Section 2 can be
  replaced by this argument.

## 2. Lemmas 1-3 and Theorem 2 (Sections 3.1-3.3), `count_bound.py`

Section 3.1 [P]: the row and column polynomials, <P J^2 Q> = <((J*)^2 P) Q>, p_j = (J*)^2 t^j =
[(1-t) - (1-t^{j+2})/(j+2)]/(j+1), the reductions at the rightmost/leftmost A, the cut inequalities (I), (II) and the
uniqueness statements (pair a zero column with d C^a, a <= p-1-l >= l) are correct. Degrees: d-rows of a word u have
degree deg u, b-rows deg u + 1, and the conditions b u w 1 need deg u + deg w <= p-2; consistent.

Lemma 1 [P], checked line by line. Columns: A F_j in F_{j+2}, C F_j in F_{j+1}; nu_1 1 = A z - C^2 z/6 in F_3 (needs
j >= 1); (C^+)^2 C^2 z = z; N = 6 (C^+)^2 A strictly lower triangular, so the telescoping sum gives z in U; d z = 1/2
but d is orthogonal to F_j (j <= p-1). Rows: z = d(I-C) has polynomial 1-t; (J*)^2 (1-t) = (1-t)^3/6, so
z A - z(I-C)^2/6 has polynomial 0 and degree 3, hence lies in Fhat_3 by the reduction; z(I-C)^2 B = z; z 1 = 1/2.
Lemma 2 [P]: F_2 = span{nu_0 1} (first entry -c_1^2/2); Fhat_2 = span{bhat, bhat C, rho_0}; (dA)_n = 0; if
d_n = 0 then b_n = 0 and stage n is unused. The consequences d_{2m} >= m - [START], d_{2m+1} >= m, and the same for dh
with END, follow.
Lemma 3 [P]: (a) first entry of a column with polynomial P is P(0); zero column gives P = tR, <t^{a+1} R> = 0 for
a <= p-1-l, R = 0 when 2l <= p. (b) r e_n = omega_r(1) d_n for word rows (d: 1; b: b_n = 0; appending A: A e_n = 0 and
(J*)^2 omega vanishes at 1; appending C: c_n = 1); d_n != 0; omega = (1-t) sigma, sigma = 0 when 2k <= p. (c) e_n is
killed by Fhat_k; e_n in E_l would give <(1-t) sigma P> = 0 for sigma of degree <= m-1, m = p-1-l: P = 0 if
2l <= p-2, and for p = 2l+1 P is a multiple of the degree-l orthogonal polynomial for the weight 1-t, which does not
vanish at 0, while START gives P(0) = 0; then d_n = <P> = 0, a contradiction. (d) the mirror image, with the weight t,
omega(1) d_n = e_1^T e_n = 0 under END, and <omega> = 1. All correct.

Theorem 2 [P]: all eight cases recomputed by hand from d_q >= floor(q/2) - [START, q even >= 2] and the same for dh
with END. p = 2q+1, cut l = k = q: neither 2q or 2q+1; one of them 2q; both 2q or 2q+1 (with e_n). p = 2q, cut
l = q-1, k = q: neither 2q-1; END only 2q-1 or 2q; START and END 2q-1; START only, q even, 2q-1; START only, q odd,
cut l = q, k = q-1 with Lemma 3(a) (2q <= p): 2q. All >= p-1. **Theorem 2 holds.** The theorem is stated for a
method with the fewest stages; minimality is used only to exclude d_n = b_n = 0, which is legitimate (delete stage n).

`count_bound.py` [X]: logic matches Lemmas 1-3 (Lemma 1 steps for j >= 1; d_2 >= 1 - [START], dh_2 >= 1 - [END];
uniqueness, e_n and e_1 conditions exactly as in Lemma 3). My re-implementation with the minimal vectors in closed
form (`chk_counts.py`, part 1) gives exactly p-1 for 3 <= p <= 30 in agreement, with per-branch values
(S,E) = (0,0), (0,1), (1,0), (1,1) matching `count_bound.py v`. Since all cut counts increase with the dimensions and
the minimal vectors satisfy Lemmas 1-2 with equality, p-1 is the limit of Lemmas 1-3 for these p [X].

## 3. Theorem 3 (Section 3.6), `count_superlinear.py`

- [t, J^m] = m J^{m+1} (from tJ - Jt = J^2); [t, J^2] = 2 J^3; [t, [t, J^2]] = 6 J^4; expanded, this is
  t^2 J^2 - 2 t J^2 t + J^2 t^2 = 6 J^4, so (C^2 A - 2CAC + AC^2 - 6A^2) x has polynomial 0 and lies in E_{j+4}, hence
  in F_{j+4} by the reduction (no uniqueness needed for this step) [P]. For rows, [t, J*] = -(J*)^2 and
  [t, [t, (J*)^2]] = 6 (J*)^4; the operator is symmetric under reversal, so the same matrix identity applies [P].
- Lemma 4 [P]: entry (a, b) of C^2A - 2CAC + AC^2 is (x_a - x_b)^2 alpha_ab; induction on a-b as written is correct
  (a nonzero alpha_ak with a-k < D forces x_a = x_k by the relation at (a, k), whose right side vanishes by induction).
  Needs characteristic != 2, 3.
- Steps 1-6 [P], checked against `../superlinear/PROOF.md`: |N_E| = delta + 4 and |N_F| = delta (uniqueness for E_j,
  E_{j+4} by 2(j+4) <= p-1); R_i, G_i constant for i = j..j+4 on a block; invariance under A_I, C_I; the triangular
  basis of T = R/G (eigenspaces of C_I are coordinate subspaces with disjoint supports, echelon bases per eigenspace,
  so A is strictly lower triangular and C diagonal on T) is correct, and gives A^2 = 0 on T by Lemma 4; Step 3
  (J^4 A_s(j) in A_{s'}(j+4)); Step 4 (with T = U_i/V_i for i = j..j+4 and the eigen-decomposition (t - la) u_la in
  V_{j+1}, u has order >= m+1, indeed >= m+3); Step 5 (D_j cap I = D_{j+4} cap I). Step 6: f starts at 4, a up-steps,
  a+4 down-steps, c flat steps; the pointwise-largest path gives sum max(f-1, 0) = (3+...+(a+3)) + c(a+3) +
  ((a+2)+...+0) = (a+3)^2 - 3 + c(a+3); then j+1 <= a + (a+3)(delta+3) - 3 <= (delta+1)(delta+6). **Theorem 3 holds.**
- Corollary: (delta+1)(delta+6) >= j+1 iff delta >= (sqrt(4j+29) - 7)/2; summing steps of 4 gives d_k >= k^{3/2}/6
  - O(k), and n >= q+1 + d_q + dh_q gives (1/(3 * 2^{3/2})) p^{3/2} = 0.11785 p^{3/2} to leading order [P].
- `count_superlinear.py` [X]: logic checked (Lemma 1 steps for j >= 1, Theorem 3 steps j -> j+4 only if
  2(j+4) <= p-1; for even p the row bound dh_q uses Theorem 3 up to index q-1 and one Lemma 1 step). My
  re-implementation (`chk_counts.py`, part 2) gives the same numbers: first exceeds p-1 at p = 57 (57 stages),
  **116 at p = 100**, 310 at p = 200, 3522 at p = 1000 (ratios 0.116, 0.110, 0.111), 0.1171 at p = 10^5.
  Minor: at p = 58 the count is 57 = p-1, so "p >= 57" in the table of Section 5 means max(p-1, count).

## 4. Lemmas 5 and 6 (Sections 3.7, 6)

- Lemma 5 [P]: w C in span{w} forces support in one eigenspace; Fhat_k is orthogonal to 1 (k <= p-1); a nonzero
  vector with zero sum supported on one node value needs two stages with that node. Correct.
- `equality_cases.py` [X]: every constraint it uses is valid (monotonicity, d_0 = d_1 = 0, dh_0 = 0, dh_1 <= 1,
  d_2 <= 1, Lemma 1 for 1 <= j <= p-1, Lemma 2, dim E_k <= n under uniqueness, cuts (I), (II) with the Lemma 3
  extras, and the trivial cut without uniqueness), so its output is a superset of the possible vectors. Rerun: (7, 6)
  neither: dh = 0 0 1 1 2; END only: dh = 0 0 0 1 1; START only: dh = 0 0 1 1 {2,3}; START and END: none. (8, 7) and
  (9, 8): in every branch dh_2 = dh_3 = 1 or dh_3 = dh_4 = 1; (9, 8) neither: none. (6, 5): only neither (dh_2 = dh_3
  = 1) and START and END. I rederived the (7, 6) cases and two (9, 8) cases by hand. So the Corollary of Lemma 5 holds
  [P + X].
- Lemma 6 [P], with correction 1 above. Minimality among generalized tableaux: a 6-stage method of order 7 is minimal
  by Theorem 2 for generalized tableaux; I checked that Lemmas 1-3 hold for an arbitrary starting column eta when
  eta_1 != 0 (z = C eta; nu_0 eta has first entry -c_1^2 eta_1/2; first entries are P(0) eta_1), and eta_1 != 0
  follows from spanning since every column w eta has first entry a multiple of eta_1. Restriction to span(W eta)
  with a triangular basis works as in `lem:min`. Then: END only gives dh_2 = 0, so bhat = 0; in the branches with
  dh_2 = dh_3 = 1 also d_3 = 1 (from `equality_cases.py`), the cut (I) at l = k = 3 is tight (5 + 1 = 6), and
  bhat != 0 would give E_3 = E_4 = E_5, an invariant subspace of dimension 5 containing 1. Correct.
  The closing remark is correct as well: with bhat = 0, Fhat_2 = Fhat_3 = span{rho_0}; its last entry
  -d_n (1-c_n)^2/2 is nonzero (c_n = 1 with bhat = 0 would be END; d_n = 0 would make stage n unused), so the
  repeated node is c_n != 1.

## 5. S_RKN(6) = 5 (`exact65.py`, `methods/s5_p6_exact_q*.txt`)

- `methods/s5_p6_exact_q14.txt` is the member with nodes 0, 1/4, 1/2, 3/4, 1: d = (7, 32, 12, 32, 7)/90 (Boole's
  weights), b = d(1-c) = (7/90, 4/15, 1/15, 4/45, 0), checked by hand. Its exact order 6 is confirmed two independent
  ways [X]: my tree code (`chk_trees.py`, whose conditions equal the author's) and the exact power series of one step
  on a nonlinear non-autonomous problem (`chk_series.py`: series order exactly 6, so some order-7 condition fails).
  The same holds for q12, q13, q15 (nodes with (c2, c4) = (1/2, 3/4), (1/3, 2/3), (1/5, 4/5)). With c_1 = 0, c_5 = 1
  and the symmetric quadrature, c_3 = 1/2 follows from the orthogonality condition by symmetry.
- `exact65.py` logic read: nodes c2, c4 chosen, c3 from int t(t-c2)(t-c3)(t-c4)(t-1) = 0, d from quadrature,
  b = d(I-C), then a Groebner basis over Q for abar. Correct construction.
- **Not finished:** my symbolic check that the solution exists for generic (c2, c4) (`chk_exact65.py` parts 2-3,
  sympy) did not finish in about 6 minutes and was stopped. So "two-parameter family" is confirmed here only at the
  four rational members, not as a family. S_RKN(6) <= 5 holds [X]; with Theorem 2, S_RKN(6) = 5 [P + X].

## 6. [M] results and the reduction for (7, 6) (Sections 3.8, 3.9)

- Reduction [P]: by Lemmas 5, 6 and the branch analysis, a 6-stage method of order 7 lies in one of
  E_ij (END only: b = d(I-C), c_6 = 1, rho_0 = 0, c_i = c_j; c_i = 1 if j = 6; 15 pairs) or G_i6 (neither, or START
  only: b = d(I-C), c_i = c_6, i = 1..5). The 20 systems cover all cases. `gen_ms.py` implements these options
  correctly (substitutions applied three times to resolve chains; rho0 as 2 dA - d(I-C)^2; coefficients reduced
  modulo the prime, no parentheses). The extra structure of F_i6 (FF, ROWS) is valid in the branch "neither"
  (nu_0 1 has first entry -c_1^2/2 != 0; rho_0 has last entry != 0); that of T_i6 (TF) needs c_2 != 0 (correction 2).
- Spot check of two inputs [M, X]: `chk_ms.py` writes the systems independently (my tree code, my substitutions).
  For G_46 (`lin_p7_s6_b0_R46_65521.ms`, 26 variables, 53 polynomials) and E_25 (`lin_p7_s6_FT_R25_65521.ms`, 25
  variables, 58 polynomials) my inputs have the same variables and the same set of polynomials up to nonzero
  scalars modulo 65521 as the author's. The same holds for (p, n) = (4, 2), (5, 3), (6, 4), (7, 5).
- msolve (current-source build `~/rk_msolve/inst/bin/msolve`) on my inputs, modulo 65521 and modulo 1073741789:
  reduced Groebner basis [1] for G_46 (2-4 s, 50 MB), E_25 (23-35 s, 240 MB), and for (4, 2), (5, 3), (6, 4), (7, 5)
  (under 1 s) [M, two primes]. Positive controls: (4, 3) (Nystrom's order-4 method exists) gives a basis of 109
  elements, not [1]; a second control, (6, 5) with START, END, b = d(I-C), rho_0 = 0 (the structure of the exact
  family), gave no result: msolve was killed by the OOM killer at its 8 GB cap (MemoryMax) after about 8 minutes
  (systemd journal, 06:28:52), with no output; so it neither confirms nor contradicts anything.

## Literature

Hairer 1977 (doi:10.1007/BF01396178) is not in `literature/`. None of the checks above depends on it, but it may
already settle orders 6 with 5 stages or 7 with 6 (priority and novelty of S_RKN(6) = 5 and of the (7, 6) question).
- Author's logs (`~/rk_rkn/ms/`, read 06:15): E_ij all 15 [1]; G_12, G_13, G_14, G_46, G_56 [1]; G_36 stopped at
  1800 s; since NOTES was written, FFr_R16 and FFr_R26 (F_16, F_26 with ROWS) also finished with [1]; G_26 and FFr_R36
  were still running. So the statement "17 of 20 empty mod 65521" in Section 5 is accurate as of NOTES' time stamp.
  These are [M] results modulo one prime (two primes for G_46 and E_25 with my inputs), not proofs.
