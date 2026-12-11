# Effective order: least number of stages (working notes, 2026-12-09)

Research agent, started 2026-12-09. Not yet checked by a second agent when written (corrected 2026-12-11: checked twice, `../checks/effective_order_a/CHECK.md` and `../checks/effective_order_b/CHECK.md`; FINDINGS 171, commit 6b25f8d).

**Update 2026-12-11:** (a) The searches listed as running (Section 4 table, Section 5) were still running on the workstation at 04:50 on 2026-12-11 (workstation time): 31 of the 34 jobs in `live_jobs.txt` were alive (read-only check by a documentation agent). For (10, 13) and (10, 14) the logs had about 940 to 1,190 starts per job and no converged start (no "ok 1" line, empty `.sol` files). (b) Refinement of (9, 12) candidates continued: the workstation folder `methods_raw/` had 51 files `s12_p9_*` (the newest written at 04:41 on 2026-12-11) and one file `s11_p9_eff_vpcat_p9s11r20_1.txt` (11 stages, effective order 9, conditions of linear problems only according to the naming rule of `README.md`; its header gives a defect of 7e-103), written at 21:51 on 2026-12-10. None of these was checked or copied here. (c) Next step 1 (Groebner bases for S_eff(7) >= 8) was taken up in `lower7/` (2026-12-11); see the note there.

**Labels.** [P] proved by hand here (full argument given); [X] exact computation (rational arithmetic, or rank
modulo two large primes where stated); [N] numerical (floating point or high-precision refinement); [Q] quoted;
[H] heuristic or conjecture. A failed search is never a proof of nonexistence.

## 0. Summary

| p | S(p) (classical) | S_eff(p): lower | S_eff(p): upper (method found) | linear problems only, upper |
|---|---|---|---|---|
| 5 | 6 | 5 [P] | 5 [Q, X] Butcher 1969 | 5 |
| 6 | 7 | 6 [P] | **6 [N]** | 6 |
| 7 | 9 | 7 [P] | **8 [N]**; 7 not found | **7 [N]** |
| 8 | 11 | 8 [P] | **10 [N]**; 9 not found | **9 [N]**; 8 not found |
| 9 | 13 | 9 [P] | **12 [N]**; 11 not found | **12 [N]**; 11 not found |

(Filled in Section 4; lower bounds are only p <= S_eff(p) from the stability function, `../connections/NOTES.md`,
Proposition 2.)

Main structural finding: at (p, s) = (7, 8), (8, 10), (8, 11), (9, 12), (9, 13) and, for linear problems, (7, 7),
(8, 9), (9, 12), every method found and refined satisfies the simplifying assumption D(1), b^T A = b^T (I - C), with c_s = 1, and its conjugating character
beta satisfies the same tree relations [N]. At (6, 6) there are two kinds: 4 of the 8 refined solutions satisfy D(1)
(local dimension of the solution set 3), the other 4 do not (local dimension 1) [N]. Section 2 proves that the D(1)
tree relations define a subgroup H of the Butcher group, that for a method of effective order p, alpha is in H_{p-1}
iff beta is in H_{p-2} (Theorem 3), and that inside H the number of effective-order conditions drops from T_p + 1 to
T_p - T_{p-1} + 1 (T_n = number of rooted trees with n vertices). This count explains the dimension 3 of the D(1)
solutions at (6, 6) and the dimension 4 at (7, 7) for linear problems.

## 1. Setting and conventions

- Trees: t = [t_1, ..., t_k] is the root with subtrees t_i; • is the one-vertex tree; |t| = number of vertices;
  u∘v (Butcher product) = u with v grafted to its root as a new child, so •∘v = [v] and v∘• = v with a new
  leaf at the root. T_n = number of trees of order n (1, 1, 2, 4, 9, 20, 48, 115, 286, 719).
- Characters: B-series y_1 = y_0 + sum_t h^|t| chi(t) F(t)/sigma(t). RK method: alpha(t) = b^T Phi(t); exact flow
  e(t) = 1/gamma(t). Product chi*psi = "chi applied first, then psi":
  (chi*psi)(t) = sum over admissible cuts chi(pruned forest) psi(trunk) (Hairer-Lubich-Wanner, GNI III.1.4).
  Checked: e*e = e^2 on all trees of order <= 7 [X] (`trees.py`).
- Effective order p (Butcher 2016, Subsection 388 [Q]): there is a character beta with
  (alpha*beta)(t) = (beta*e)(t) for |t| <= p. We normalize beta(•) = 0 (replacing beta by beta*e^theta keeps the
  identity, since e^theta commutes with e) [P]. beta on trees of order p cancels from the order-p conditions [P].
- Conditions at order n are linear in beta on trees of order n-1, with an integer matrix L_n that does not depend
  on alpha (only alpha(•) = 1 enters) [P]; `effcheck.py`, `count_conditions.py`.

**Count of conditions.** rank L_n = T_{n-1} for every n >= 3 [P] (second checker, 2026-12-10: the rows of L_n at the
trees u∘•, |u| = n-1, are the rows of the matrix N in the proof of Theorem 3 below, a triangular square matrix with
nonzero diagonal; `../checks/effective_order_b/CHECK.md`, item 8). Confirmed for 3 <= n <= 9 [X, rank modulo 2^61-1
and 10^9+7, equal to the number of columns]. So the number of effective-order conditions at order n is
T_n - T_{n-1} (n >= 3), plus one each at orders 1 and 2: in total T_p + 1 through order p
(p = 5..9: 10, 21, 49, 116, 287) [P; X for p <= 9]. [H] This agrees with the expectation from the free Lie algebra
structure of the Butcher Lie algebra (ad of the one-vertex tree is injective in degrees >= 2); I have not seen
Butcher and Sanz-Serna (1996), which counts these conditions (doi:10.1016/S0168-9274(96)00028-1; not in
`literature/`). [Update 2026-12-11: the paper is in `literature/` and was read; see `LITERATURE.md` (top), `seff6/NOTES.md` and `hankel/NOTES.md`.]
For linear problems (caterpillars only; a Hopf subalgebra, `../connections/NOTES.md` Prop. 1): rank = number of
caterpillars of order n-1, so 2^{n-3} conditions at order n >= 3 and 2^{p-2} + 1 in total [X, n <= 12].

**Check on Butcher's method** [X] (`effcheck.py`): the 5-stage example of Butcher 1969 (p. 137, lambda = 1/5,
mu = 1/2; tableau in `LITERATURE.md`) has effective order exactly 5 (the order-6 system for beta is inconsistent),
with beta([•]) = beta([[•]]) = beta([•,•]) = 0 and the order-4 values 1/960, 1/480, -1/960, -1/480.

## 2. The subgroup H and the D(1) structure

For a character chi and a tree v define the defect

  delta_chi(v) = chi([v]) + chi(v∘•) - chi(•) chi(v).

(These are the symplecticity relations chi(u∘v) + chi(v∘u) = chi(u) chi(v) with u = • only.) Let
H = {chi : delta_chi(v) = 0 for all v} and H_m = {chi : delta_chi(v) = 0 for |v| <= m}.

For an RK method with sum(b) = 1: delta_alpha(v) = b^T A Phi(v) + b^T C Phi(v) - b^T Phi(v) = d^T Phi(v) with
d^T = b^T (A + C - I). So D(1) (d = 0) implies alpha in H; conversely alpha in H_m means d is orthogonal to all
Phi(v), |v| <= m, which gives d = 0 when these stage vectors span K^s [P]. (Checker, 2026-12-10: the span hypothesis is not proved in general and fails e.g. for a method with a duplicated stage; it holds for every stored method; nothing below uses this converse.)
The exact flow is in H: e([v]) + e(v∘•) = e(v) [P: with m = |v| + 1, gamma([v]) = m gamma(v) and
gamma(v∘•) = m gamma(v)/|v|, so 1/(m gamma(v)) + |v|/(m gamma(v)) = 1/gamma(v)].

**Lemma 1 [P].** For all characters chi, psi and trees v,

  delta_{chi*psi}(v) = delta_chi(v) + sum_{c} chi(P_c) delta_psi(R_c),

the sum over the admissible cuts c of v that keep the root (including the empty cut), with pruned forest P_c and
trunk R_c.

*Proof.* Expand the three products by cuts. For [v]: removing the whole tree gives chi([v]); cutting the root edge
gives chi(v) psi(•); every other cut keeps the root edge and is a root-keeping cut c of v, giving
chi(P_c) psi([R_c]). For v∘•: the whole tree gives chi(v∘•); otherwise a root-keeping cut c of v combined with
cutting the new leaf (chi(P_c) chi(•) psi(R_c)) or keeping it (chi(P_c) psi(R_c∘•)). Also
(chi*psi)(•) = chi(•) + psi(•) and (chi*psi)(v) = chi(v) + sum_c chi(P_c) psi(R_c). Insert
psi([R]) + psi(R∘•) = delta_psi(R) + psi(•) psi(R):

  delta_{chi*psi}(v) = chi([v]) + chi(v∘•) + chi(v) psi(•) + sum_c chi(P_c) [delta_psi(R_c) + (psi(•) + chi(•)) psi(R_c)]
                       - (chi(•) + psi(•)) (chi(v) + sum_c chi(P_c) psi(R_c)),

and everything cancels except delta_chi(v) + sum_c chi(P_c) delta_psi(R_c). (For v = • the two expansions are of
the same tree [•]; each expansion is still correct.) QED

**Corollary 2 [P].** H and each H_m (on characters truncated at order m+1) are subgroups. *Proof.* Closure under
products is Lemma 1 (|R_c| <= |v|). For the inverse, apply Lemma 1 to chi*chi^{-1} = 1 (delta_1 = 0): the empty cut
contributes delta_{chi^{-1}}(v) with coefficient 1 and the other cuts have |R_c| < |v|, so induction on |v| gives
delta_{chi^{-1}} = 0. QED

Checked independently with random rational characters in H through order 7 [X].

**Theorem 3 [P].** Let alpha(•) = 1 and alpha*beta = beta*e through order p, with beta(•) = 0, p >= 3. Then
alpha in H_{p-1} if and only if beta in H_{p-2}.

*Proof.* Apply Lemma 1 to both sides at a tree v with |v| <= p-1 (all trees involved have order <= p); delta_e = 0:

  delta_alpha(v) + sum_c alpha(P_c) delta_beta(R_c) = delta_beta(v).                                  (*)

The empty cut contributes delta_beta(v) on the left too, so
delta_alpha(v) = - sum_{c: P_c nonempty} alpha(P_c) delta_beta(R_c), where |R_c| < |v|.
(<=) If delta_beta = 0 on trees of order <= p-2, the right side vanishes for |v| <= p-1.
(=>) Induction on m = |u|: suppose delta_beta = 0 on orders < m <= p-2 and take |v| = m+1 <= p-1. In (*) the only
terms with |R_c| = m come from cutting a single leaf (P_c = {•}, alpha(•) = 1), so
sum_{leaves l of v} delta_beta(v minus l) = 0 for every v of order m+1. The matrix N(v, u) = number of leaves of v
whose removal gives u has full column rank: order the trees u by decreasing root degree; the row v = u∘• has a
nonzero entry at u (it equals 1 + the number of leaf children of the root of u; checker's correction of an earlier "1"), and its other nonzero entries are at trees (u minus a non-root leaf)∘•, whose root degree is
larger; so the square submatrix with rows u∘• is triangular with nonzero diagonal. Hence delta_beta = 0 on order m.
The start m = 1 is the case v = [•]: delta_beta(•) = 0, i.e. beta([•]) = 0. QED

**Counting inside H [P].** Let h_n be the space of order-n tangent directions of H: vectors xi of values on the trees of
order n with xi([w]) + xi(w∘•) = 0 for |w| = n-1 (for n = 2: xi([•]) = 0), i.e. the degree-n part of the Lie
algebra of H. Restricting beta to H loses nothing, by Theorem 3 (=>). Inside H the defect relations at order n are T_{n-1} independent linear relations among
the values on order-n trees (each contains the single-child tree [v] and no other relation does), so
dim h_n = T_n - T_{n-1} (h_1 = 1, h_2 = 0, h_3 = 1, h_4 = 2, h_5 = 5, h_6 = 11, h_7 = 28, h_8 = 67, h_9 = 171).
If alpha and beta are in H, the T_{n-1} defect combinations of the order-n conditions hold automatically, beta on
order n-1 lies in h_{n-1} and enters through L_n, which is injective and maps h_{n-1} into
V_n = {x : x([v]) + x(v∘•) = 0 for |v| = n-1} (proof by the second checker, `../checks/effective_order_b/CHECK.md`,
item 7: take alpha = e and beta' equal to xi on order n-1 and 0 elsewhere; beta' is in H, the error E on order n is
L_n xi, and Corollary 2 gives E([v]) + E(v∘•) = 0; exact check n = 3..10 [X]); so
h_n - h_{n-1} conditions remain at order n >= 3, and **T_p - T_{p-1} + 1 conditions through order p** (6, 12, 29,
68, 172 for p = 5..9), against T_p + 1 in general. For caterpillars the same argument gives 2^{p-3} + 1.

An explicit D(1) method with c_s = 1 and c_j != 1 for j < s has b determined by A (back substitution in b^T (A + C - I) = 0, normalized by
sum b = 1), so it has s(s-1)/2 - 1 free parameters for T_p - T_{p-1} conditions (orders 2..p).

| (p, s) | D(1) parameters | conditions in H | expected dim | dim observed [N] |
|---|---|---|---|---|
| (6, 6) | 14 | 11 | 3 | 3 (the 4 D(1) solutions checked; same without the D(1) ansatz) |
| (7, 7) linear problems | 20 | 16 | 4 | 4 (two solutions) |
| (7, 8) | 27 | 28 | < 0 | 1 or 2 (rank 25-26 at the solutions: conditions dependent) |
| (8, 8) linear problems | 27 | 32 | < 0 | no solution found |
| (8, 11) | 54 | 67 | < 0 | 5 and 9 (rank 45, 49) |

"dim observed" = number of parameters minus the numerical rank of the Jacobian at refined solutions (gap of at
least 10^7 in the singular values; `dimcheck.jl`). [H] So the count in H is sharp for p <= 6 (and p <= 7 for
linear problems); from p = 7 on the solution sets have extra structure, as for classical order, where simplifying
assumptions make many conditions dependent.

**Not forced.** At (6, 6), 4 of 8 refined solutions do not satisfy D(1) (defects of order 0.03 to 3.5; c_6 = 0.864, 0.420,
0.914, 0.398 (files 3, 4, 5, 7; corrected after the second check); local dimension 1, rank 19 of 20) [N]. Conjugates beta e beta^{-1} with random rational beta (beta(•) = 0) violate 16 of the 17
defect relations through order 6, so D(1) is not a consequence of effective order; it is a property of the methods
the searches find. No other symplecticity relation (u = [•], [[•]], [•,•]) holds for the methods found [N].

## 3. Class functions, linear problems, and the cut arguments

**3.1 Functions constant on conjugacy classes found so far.**
1. Stability function [P] (`../connections/NOTES.md`, Prop. 2): restriction to y' = My, a homomorphism onto the
   commutative group 1 + zK[[z]]. Gives p <= S_eff(p). It factors through the abelianization G/[G,G]; [H] the
   abelianization has more invariants (dimension 1, 1, 1, 2, 3, 8 in degrees 1..6, from
   prod (1 - x^n)^{-T_n} = sum T_{n+1} x^n and the freeness of the Lie algebra), but they are additive in log alpha,
   which is a complicated function of the tableau; I have not used them.
2. Scalar nonautonomous problems y' = lambda(t) y [P]. With beta(•) = 0 the conjugating map is y -> B(t) y with
   B = 1 + O(h^2) a series in h with coefficients polynomial in lambda, lambda', ... at t; effective order means
   B(t+h) Phi_alpha(t) = Phi_e(t) B(t), i.e. log Phi_alpha(t) - int_t^{t+h} lambda = l(t) - l(t+h), l = log B.
   So log Phi_alpha minus the exact value must be a total difference: at order h^n it must lie in the image of the
   total derivative D, i.e. have zero variational derivative. Monomials of weight n in lambda^{(k)} (weight k+1)
   are counted by partitions, so there are P(n) - P(n-1) such conditions at order n >= 2. In particular the
   quadrature conditions b c^k = 1/(k+1), k >= 1, are not necessary (they are the terms linear in lambda, all of
   which are total derivatives); Butcher's example has b c^4 = 5/24 [X].
3. First-order perturbation of constant coefficients [P, checked N]. Take M(t) = M0 + eps N e^{i omega t},
   M0 diagonal with entries mu_i, x = h mu_i, y = h mu_j, w = i h omega. To first order in eps the (i,j) entry of the
   step map is h phi(x, y, w) N_ij e^{i omega t} with phi = b^T (I - xA)^{-1} diag(e^{w c}) (I - yA)^{-1} 1, and the
   exact value is u = (e^{y+w} - e^x)/(y + w - x). The conjugating map is B0(hM0) + eps B1(t), with B0(0) = 1 a power
   series and B1 with entries h g(x, y, w) N_ij e^{i omega t}, g a power series. The first-order part of
   B(t+h) Phi = U B(t) gives phi = (e^{y+w} - e^x) [B0(y)/(y+w-x) - g]/B0(x), and on the hyperplane w = x - y
   (where e^{y+w} - e^x vanishes) phi(x, y, x - y) = e^x B0(y)/B0(x). So with
   psi(x, y) = e^{-x} b^T (I - xA)^{-1} diag(e^{(x-y) c}) (I - yA)^{-1} 1:

     effective order p  ==>  psi(x, y) = psi(x, 0) psi(0, y) + O(degree p),

   i.e. all mixed coefficients x^i y^j (i, j >= 1, i + j <= p - 1) of log psi vanish. Checked: holds through degree
   p - 1 and fails at degree p for Butcher's method (p = 5) and for a (6, 6) method [N] (`psi_check.py`). These are
   (p-1)(p-2)/2 conditions plus the stability function: too few to exclude s = p by counting (for p = 8: 29
   conditions, 36 parameters).

**3.2 Linear problems.** For y' = M(t) y effective order means gauge equivalence: Phi_alpha(t) =
B(t+h)^{-1} U(t+h, t) B(t) with B a B-series gauge [P, from beta(•) = 0: the time component is not changed].
The number of conditions through order p is 2^{p-2} + 1 [X, p <= 12], against 2^{p-1} for classical order.
Numerical result: **effective order 7 for linear problems with 7 stages exists** [N]: 30 methods refined to
residual < 1e-90 on all 64 caterpillar conditions, checked by `check_indep.py ... cat`; all satisfy D(1);
local dimension 4. Classical order 7 for linear problems needs 9 stages (`../../stage_bounds.md`). Linear effective
order 8 with 8 stages was not found (0 of about 1000 starts) [N]; with 9 stages see Section 4.

**3.3 The cut arguments of `writeup/proof/short_proofs.tex` do not survive in their present form.** They need
(a) the quadrature values b C^i 1 = 1/(i+1), which make the rows b, bC, ..., bC^k independent (Gram matrix of
the quadrature values), and (b) the residual identities b u F_l = 0, each a difference of two classical
caterpillar conditions with related right-hand sides. Under conjugation (a) is lost (item 2 above), and the number
of caterpillar conditions halves. The existence of the 7-stage linear method (3.2) shows [N] that **no argument
that uses only linear-problem conditions can give more than 7 stages at p = 7**, and by the same token
(6, 6) [N] none gives more than 6 at p = 6. A lower bound above p must therefore use either nonlinear trees
(at p = 7: the (7, 7) system for all trees) or linear problems at p >= 8, where (8, 8) was not found.

**3.4 Why (7, 7) and (8, 8) fail, heuristically [H].** Inside the subgroup H of Section 2 (D(1) methods) the
counts are: (7, 7): 20 parameters, 28 conditions; linear (8, 8): 27 parameters, 32 conditions; versus (6, 6): 14 and
11, linear (7, 7): 20 and 16. The searches find solutions exactly where the count in H allows them or where (as at
(7, 8)) the deficit is small. This is not a proof: the counts are not sharp from p = 7 on, and non-D(1) solutions
exist at (6, 6).

## 4. Numerical searches

**Programs** (workstation, Julia 1.10, NonlinearSolve.jl `LevenbergMarquardt()`, Jacobians by ForwardDiff):
- `eosearch.jl`: unknowns A, b and beta (trees of order 2..p-1); residuals gamma(t) [(alpha*beta)(t) - (beta*e)(t)],
  one per tree of order <= p.
- `eosearch2.jl`: variable projection; beta is eliminated order by order by least squares with the fixed matrices
  L_n (Section 1), leaving the T_p conditions on (A, b); about 2.7 times faster per start at p = 10. Option `d1`:
  the D(1) ansatz of Section 2 (A free with c_s = 1, b from b^T (A + C - I) = 0 and sum b = 1).
- Tree tables from `export_trees.py` (option `cat`: caterpillars only, i.e. linear problems).
- A start is a *candidate* if the max |residual| < 1e-10 in Float64. **Candidates are often spurious**: refined in
  BigFloat (`refine.jl`, 480 bits, Levenberg-Marquardt with mu = ||r||^2 and an acceptance test), a genuine solution
  converges quadratically to < 1e-90 within about 6 steps; a spurious one stalls near 1e-11 (a local minimum of the
  residual or a point near a solution at infinity). Only refined methods count below. Starting values: A, b
  normal with standard deviation 1, 0.5 or 0.3 (`initscale`); beta 0.01 times normal (eosearch.jl).
- Every refined method is in `methods/` (lines `a i j`, `b i`, `beta <tree>`; header with source and residual), and
  representative ones were checked by `check_indep.py`, which recomputes trees, cuts (as edge subsets), elementary
  weights and the conjugacy residual independently of the search code [N]. Calibration: (5, 5) succeeds (37/40 and
  39/40 starts), (5, 4) and (6, 5) fail (0/40 each), as they must.

**Results** (starts / Float64 candidates / refined genuine; several formulations pooled where noted):

| p | s | formulation | starts | candidates | genuine (refined) |
|---|---|---|---|---|---|
| 6 | 6 | full | 3000 | 724 | 8 of 9 refined (4 D(1), 4 not) |
| 6 | 6 | D(1) | 100 | 51 | (not refined) |
| 7 | 7 | full + D(1) | 3259 + 3114 | 0 | 0; best residual 9e-10 with max coefficient 1.4e3 (coefficients grow as the residual falls) |
| 7 | 8 | full | 8000 | 419 | 3 distinct of 13 refined |
| 8 | 8 | full + D(1) | 745 + 2655 | 0 | 0 |
| 8 | 9 | full / VP / D(1) / K=2 / K=3 | 1298 / 9850 / 23680 / 3256 / 5409 | 9 / 21 / 129 / 0 / 0 | 0 genuine (9 full, 8 VP, 45 D(1) refined; all stall near 1e-11) |
| 8 | 10 | full / VP / D(1) | 1153 / 4107 / 12428 | 30 / 51 / 154 | full 0 of 16; VP 4 of 51; D(1) 1 of about 60 refined |
| 8 | 11 | full | 503 | 35 | 2 of 9 refined (both D(1); classical order 4) |
| 9 | 10 | full + D(1) | 103 + 1551 | 0 | - |
| 9 | 11 | full / D(1) / K=3 / K=4 | 145 / 1243 / 945 / 944 | 0 | - |
| 9 | 12 | full / D(1) / K=3 / K=4 | 340 / 2258 / 1158 / 771 | 0 / 8 / 1 / 0 | **1 of 4 refined** (from D(1)); 4 pending |
| 9 | 13 | full / VP / D(1) / K=3 / K=4 | 236 / 1156 / 2124 / 645 / 319 | 5 / 6 / 27 / 16 / 0 | 4 of 9 refined: three with the K=3 pattern; `s13_p9_eff_c3k3_p9s13_ar2_1.txt` has b_2 = b_3 = b_4 = 0 and C(2) only from stage 5 on (stage 4 misses it by 6e-11), the K=4 pattern (second check) |
| 10 | 12-15 | VP | about 200 | 0 | 0 (about 2 min per start; stopped) |
| 10 | 13, 14 | K=4, K=5 | started 2026-12-10 | | running |

Linear problems (caterpillar conditions only):

| p | s | starts | candidates | genuine (refined) |
|---|---|---|---|---|
| 6 | 6 | 2000 | 1767 | (not refined) |
| 7 | 7 | 2192 | 570 | 30 of 30 refined (all D(1); local dimension 4) |
| 8 | 8 | 4000 | 0 | 0 |
| 8 | 9 | 834 | 59 | 36 of about 47 refined (all D(1) checked; local dimension 3-4) |
| 9 | 9 / 10 / 11 | 2458 / 1947 / 5230 (D(1) + VP) | 0 / 0 / 2 | 0 (both candidates at s = 11 spurious) |
| 9 | 12 | 1099 (D(1)) | 23 | 7 of 7 refined |
| 10 | 10-11 | 94 | 0 | 0 (stopped) |

Peak memory: every job ran under `ulimit -v 16000000` (16 GB virtual); resident size of a search or refinement
process about 1 GB [N, from ps].

**The (8, 10) methods** [N] (5 found, `methods/s10_p8_*`, checked by `check_indep.py`: max |gamma*residual| between
1e-95 and 1e-109 on all 200 trees; max |a_ij|, |b_i| between 5.8 and 153; classical order 5). All five, including
the four found without the D(1) ansatz, have the same structure:
- D(1) and c_10 = 1;
- b_2 = b_3 = 0;
- stage order 3 for stages 4..10: (Ac)_i = c_i^2/2 and (Ac^2)_i = c_i^3/3 for i >= 4;
- with q = Ac - c^2/2 (nonzero only at stages 2 and 3): (Aq)_i = 0 for i >= 4 (hence also b^T C^k q = 0 and
  b^T A q = 0, since b_2 = b_3 = 0).
This is the pattern of classical high-order constructions (simplifying assumptions C(3) on the later stages,
D(1), and the two early stages hidden from b). [H] It suggests that effective order uses the same simplifying
assumptions as classical order and gains only in the conditions that remain. The ansatz "d1c3_K" of
`eosearch2.jl` imposes this pattern (b_2..b_K = 0; C(2), C(3) and (Aq)_i = 0 for i > K) as extra residuals; on
(8, 10) it gave 2 candidates in 78 starts (2.6%, against 1.2% for D(1) alone).

**The (9, 12) method** [N] (`methods/s12_p9_eff_p9s12G_4.txt`; found by the D(1) search, seed 2122, start 530;
refined to 8e-130; `check_indep.py` at 120 digits: max |gamma*residual| = 1.3e-118 on all 486 trees; classical
order 5; max |a_ij|, |b_i| = 208; smallest nonzero nodes c_2, c_3, c_6 = 0.0093, 0.0045, 0.0056; c_8 = c_10 = 0.6783
to the digits printed). Structure: the same pattern with K = 4: D(1), c_12 = 1, b_2 = b_3 = b_4 = 0, stage order 3
(C(2) and C(3)) for stages 5..12. The four (9, 13) methods (`methods/s13_p9_*`, K = 3 imposed) have the K = 3
pattern; one checked independently (1e-80 at 80 digits).

[H] **Pattern.** S_eff(p) <= S(p) - 1 for 5 <= p <= 9, with minimal methods that look like classical constructions
(D(1), stage order 3 for the later stages, the first K - 1 stages after the first hidden from b) with one stage
fewer. Whether the gap stays 1, grows, or the growth rate changes is open; at p = 7 the gap is 1 or 2 (7 stages not
found), at p = 8 and 9 it is at least 1.

**Stage removal** (`removestage.jl`): continuation from the two (8, 11) solutions, driving column i of A to zero
(i = 7..10; within D(1) this forces b_i = 0, so stage i drops out). All 8 paths failed: the residual rose to
1e-9..1e-2 while coefficients grew to 1e3..2e4 [N].

**Observed minimal stage numbers** (upper bounds [N]; lower bounds only p [P]):
S_eff(5) = 5, S_eff(6) = 6, S_eff(7) <= 8, S_eff(8) <= 10, S_eff(9) <= 12 (S = 6, 7, 9, 11, 13); for linear problems 5, 6, 7, <= 9, <= 12 at
p = 5..9 (classical linear: 6, 7, 9, 11, 13).

[H] For linear problems the D(1) count of Section 2 (2^{p-3} conditions against s(s-1)/2 - 1 parameters) predicts
the least s as 7, 9, 12 at p = 7, 8, 9, which is what the searches found (none at 8 and 11 stages, respectively).
The count cannot stay sharp: it grows like 2^{p/2}, while classical linear order needs only about (2/3) p^{3/2}
stages (15 at p = 10 against 17 from the count).

## 5. State of the runs and next steps (2026-12-10)

Workstation folder `~/rk_effective/` (raw logs `runs/`, refinement logs `ref/`, `refd/`, refined methods
`methods_raw/`, PID files `pids_*.txt`, live jobs `live_jobs.txt`, counts of stopped runs `stopped_runs_summary.txt`).
At the time of writing, searches run for (8, 9) (D(1) and VP), (9, 11) (K = 3, 4), (9, 12) (D(1), K = 3, 4),
(10, 13) and (10, 14) (K = 4, 5), linear (9, 11); two refinement daemons refine new candidates as they appear.

Next steps [H]:
1. Lower bound S_eff(7) >= 8 (or a 7-stage method): the (7, 7) system for all trees; the linear part alone is
   solvable, so a proof must use nonlinear trees. Possible routes: Groebner bases modulo a prime of the system with
   beta eliminated (28 unknowns, 49 conditions), or first inside H (D(1): 20 unknowns, 28 conditions), then the
   non-D(1) part.
2. Linear problems at p = 8: prove that 8 stages do not suffice (the count in H says 27 parameters for 32
   conditions); the cut arguments do not transfer (Section 3.3).
3. Searches at p = 10 with the structured ansatz (S(10) = 15; is 14 or 13 possible?), and at p = 8 with 9 stages
   with other structures (K = 2, 3 failed).
4. Read Butcher and Sanz-Serna (1996), doi:10.1016/S0168-9274(96)00028-1 (not in `literature/`), to compare the
   condition count of Section 1 and to see whether the subgroup H or the D(1) reduction is known there.
