# Effective order, continued (working notes, 2026-12-11)

**Checked 2026-12-11 by two independent checkers:** `../checks/effective_order2_a/CHECK.md` (line by line) and
`../checks/effective_order2_b/CHECK.md` (own verifier); both "holds with corrections". The corrections are applied
below (Sections 1.3, 2.2, 3.1, 3.2, 5, 6), marked "corrected after the checks" where the content changed.

Research agent, 2026-12-11. Continues `NOTES.md` (not edited) and
`lower7/NOTES.md`. Labels: [P] proved here (argument given); [X] exact computation; [M] exact modulo one prime;
[N] numerical; [Q] quoted; [H] heuristic or conjecture. A failed search is never a proof of nonexistence.

Notation as in `NOTES.md` Section 1: trees t, |t| = number of vertices, • = one-vertex tree, [v] = new root with the
single child v, v∘• = v with a new leaf at its root, T_n = number of trees of order n; alpha(t) = b^T Phi(t) the
character of the method, e(t) = 1/gamma(t) the exact flow, product chi*psi = "chi first, then psi";
effective order p: (alpha*beta)(t) = (beta*e)(t) for |t| <= p, beta(•) = 0. S_eff(p) = least number of stages of an
explicit method of effective order p; S_eff^lin(p) the same for linear problems (caterpillar trees only).
"(p, s)" = effective order p with s stages. Workstation folder of this session: `~/rk_effective/eff2/`.

## 1. Harvest of the old searches (step 1)

**1.1 The 21 jobs** (started 2026-12-09/10, `~/rk_effective/live_jobs.txt`; all `eosearch2.jl`, variable
projection with beta eliminated, NonlinearSolve LM, 3000 iterations per start). Counts from the logs
`~/rk_effective/runs/<name>.log` at the time they were stopped (2026-12-11 04:59 +03); "candidate" = Float64
max residual < 1e-10; "genuine" = refined by `refine.jl` (BigFloat, 480 bits) to < 1e-60.

| jobs (cores) | (p, s), mode | starts | candidates | genuine | best Float64 residual |
|---|---|---|---|---|---|
| c3k4_p9s11_a..e (37, 22, 29, 30, 25) | (9, 11), D(1) + K=4 pattern | 40,419 | 0 | 0 | 2.5e-9 |
| c3k4_p9s12_a, b (23, 24) | (9, 12), D(1) + K=4 | 13,834 | 23 | 21 of 23 refined (1 stalled at 1e-14; 1 at 3e-13) | 1.2e-13 |
| vp_p8s9_a, b (27, 28) | (8, 9), general | 87,405 | 145 | 0 of 137 refined | 1.5e-12 |
| d1_p8s9_a, b (44, 45) | (8, 9), D(1) | 112,254 | 579 | 0 of 556 refined | 1.1e-12 |
| c3k4/c3k5_p10s13 (38, 39, 41) | (10, 13), D(1) + K=4, 5 | 3,544 | 0 | - | 2.3e-8 |
| c3k4/c3k5_p10s14 (42, 43, 48, 49, 61, 56, 57) | (10, 14), D(1) + K=4, 5 | 6,617 | 0 | - | 3.8e-10 |

At p = 10 every start ended at the iteration limit (about 83 s per start, residuals 1e-5 to 1e-9, coefficients up to
1e3). The (8, 9) candidates all stall near 1e-11..1e-13 in BigFloat (smallest stalled value 2e-13), the behavior of
the confluent near-misses described in `NOTES.md` Section 4: so after about 200,000 starts in four formulations
there is still no (8, 9) method, and nothing in the logs points toward a genuine one. Earlier stopped (8, 9) runs
(`stopped_runs_summary.txt`) add about 20,000 starts with the same outcome.

**1.2 Decision and stops.** No log showed progress toward a genuine solution at the open cases (8, 9), (9, 11),
(10, 13), (10, 14), and more (9, 12) methods do not change a bound. I stopped all 21 jobs by their recorded PIDs
(SIGTERM 2026-12-11 04:59 +03; 2672712 ignored it and was stopped with SIGKILL), recorded in
`~/rk_effective/stopped_runs_summary.txt`: 2672718 2672727 2672734 2873010 2429403 2429410 2873006 2873008 2672712
2873535 2873537 2873539 2873012 2873014 2280581 2280583 2873018 2873023 2873034 2873040 2873028.
The refinement daemon `refdaemon.sh` (PID 2430395, core 63) was left to finish the queue (see Section 6).

**1.3 Methods found by the old searches and not yet in `methods/`** (all copied to `methods/` today, 54 files):

| (p, s) | kind | number | files |
|---|---|---|---|
| (9, 11) | **linear problems (caterpillars) only** | 1 | `s11_p9_eff_vpcat_p9s11r20_1.txt` |
| (9, 12) | all trees, D(1) + K=3 search | 11 | `s12_p9_eff_c3k3_p9s12_*` |
| (9, 12) | all trees, D(1) + K=4 search | 21 | `s12_p9_eff_c3k4_p9s12_*` |
| (9, 12) | all trees, D(1) search | 1 | `s12_p9_eff_d1_p9s12_br11_1.txt` |
| (9, 12) | linear problems | 10 | `s12_p9_eff_d1cat_p9s12r{12..24}_1.txt` |
| (9, 13) | all trees | 8 + 2 | `s13_p9_eff_c3k3_p9s13_{ar4,ar5,br4,br6,br7,br9,br10,br11}_1.txt`, `s13_p9_eff_d1_p9s13_cr{11,13}_1.txt`; **`cr11` is effectively a 12-stage (9, 12) method**: b_12 = -3e-145 and a_(13,12) = 2.4e-144, so stage 12 is unused (checker A) |

**Verification [N].** Every one of the 54 files was checked with the independent checker
`../checks/effective_order_b/check_methods.py` (own trees, cuts and beta solve; mpmath, 60 digits; run on the
workstation, log `eff2/logs/check_new_p9_methods.log`): all 54 pass (max |gamma F| over orders <= 9 between 2.5e-57
and 1.2e-54; at order 10 between 0.06 and 52, so the effective order is exactly 9; beta of the file agrees with the
checker's beta to 1e-59). All satisfy D(1) to about 1e-59 (largest defect 6.3e-60; |c_s - 1| <= 4.7e-60, checker A) and have c_s = 1. Node separation (`eff2/nodegap.py`, 40
digits): in `s12_p9_eff_d1cat_p9s12r20_1.txt` (linear problems) stages 10 and 11 have the same node 0.75157 (to 40
digits; equal nodes with different rows, not a degenerate tableau); all other methods have distinct nodes, with
smallest gap 2.4e-5 to 3.1e-2 (the largest in `s12_p9_eff_d1cat_p9s12r23_1.txt`; corrected after the checks); 16
methods in total have a gap below 1e-3: 5 of them at the pair of stages (1, 2), 2 at (1, 6), and 9 at interior pairs
such as (3, 4), (8, 10), (10, 11) (checker B); `s12_p9_eff_c3k4_p9s12_ar2_1.txt` has three nodes near 0.0514. They are genuine
methods (residual below 1e-54 at 60 digits, coefficients bounded), but several are near-degenerate.

**1.4 New upper bound for linear problems: S_eff^lin(9) <= 11 [N]** (before: 12, FINDINGS 171).
`s11_p9_eff_vpcat_p9s11r20_1.txt` (found by the variable-projection search on caterpillar trees, seed 5151, start
14880, refined to 7e-103): checked independently on all caterpillar trees through order 10: max |gamma F| = 3.8e-55
through order 9, 0.38 at order 10 (effective order exactly 9 for linear problems); D(1) to 6e-61, c_11 = 1;
classical order 4 (caterpillars); max |a_ij|, |b_i| = 9.8; nodes 0, 0.1997, 0.2274, 0.3030, 0.3615, 0.2339, 0.0571,
0.5407, 0.5337, 0.7715, 1, smallest gap 0.0065 (stages 3 and 6), min |b_i| = 0.058. Not confluent.
Checker A refined it independently at 150 digits (own trees and cuts): one Levenberg-Marquardt step took the residual
from 7.3e-103 to 1.5e-149 (the working precision), moving the point by 1.6e-102, strong evidence that an exact
solution lies within about 1e-102 of the stored point [N]; checker B confirmed effective order exactly 9 on
caterpillars at 100 digits.
[H] This contradicts the heuristic of `NOTES.md` Section 4 that the D(1) count (2^(p-3) conditions against
s(s-1)/2 - 1 parameters) predicts the least s for linear problems as 7, 9, 12: at p = 9, s = 11 has 54 parameters for
64 conditions in H and a solution exists. The count is not sharp at p = 9.

Refinement totals for (8, 9) after the queue finished (daemon stopped, Section 6): D(1) searches 556 of 579
candidates refined, variable-projection searches 137 of 145; none genuine.

## 2. Upper bounds: what the data say about structure (step 2)

**2.1 No new random-start searches.** Following the supervisor's instruction of 2026-12-11 I started no blind
searches. The freed cores were used for the exact computations of Section 3 and for the checks above.

**2.2 Structure of the stored methods [N]** (`eff2/stage_struct.py` (renamed from `struct.py` after the checks: that name shadowed Python's `struct` module, so `gen_gform.py` and `test_gform.py` failed when run from `eff2/`), `eff2/rightside.py`, logs `eff2/logs/struct_run1.log`,
`eff2/logs/rightside_run1.log`; 40-60 digits). With q = Ac - c^2/2, q3 = Ac^2 - c^3/3 (stage-order defects):
- The (7, 8) methods `s8_p7_eff_p7s8A_{1,3,9}` have **no** stage-order structure: q and q3 are nonzero at almost
  all stages (sizes 1e-4 to 2), no zero weights; two of them have two stages with node 1 (c_5 = c_8 = 1, resp.
  c_7 = c_8 = 1). The (6, 6) method and the linear (7, 7), (8, 9), (9, 11) methods have no stage-order structure either.
- The (8, 10) and (9, 12) methods have the classical pattern (`NOTES.md` Section 4: D(1), b_2..b_K = 0, C(2), C(3)
  on the later stages). In the cut-word data this shows as follows: their columns have unique polynomials
  (sep = 0) up to word length 4, and the pairing of all rows b u with the columns of polynomial zero, <R_j, F_k>, is
  0 for k <= 3, as for a classical method. For the (6, 6), (7, 7)-linear, (7, 8) and (8, 9)-linear methods the
  polynomials are not unique from length 3 (6, 6), 3 (7, 7 linear) or 4 on, and <R_j, F_k> is nonzero already
  at total length j + k = 3 ((6, 6), (7, 7) linear) or 4 (the others), with rank 1.

[H] So the "classical pattern minus one stage" of `NOTES.md` is what the searches found at p = 8, 9, but at p = 7
the 8-stage methods are of a different, unstructured kind. An opening-based ansatz (D(1), c_s = 1, the classical
openings of `writeup/proof/short_proofs.tex`, lem:opening) fits the (8, 10) and (9, 12) methods, so it is a
reasonable reduction for (10, 13) and (10, 12); for (7, 7) and (8, 9) the data give no support for it (the
nearest methods, (7, 8) and the linear (8, 9), have no opening structure). I did not build such a reduced search
in this session (Section 7, item 3).

## 3. Lower bounds (step 3)

**3.1 A form of the conditions that is linear in b [P].** Let g = beta^(-1) (inverse in the Butcher group; g(•) = 0
since beta(•) = 0). Then alpha*beta = beta*e (through order p) is equivalent to g*alpha = e*g (through order p),
by multiplying with g on the left and on the right (products of truncated characters are associative and the
truncation to order <= p is a group homomorphism). In g*alpha the method's character is the second factor, so

  sum over cuts (f, R) of t of  m(f, R) g(f) alpha(R)  =  sum over cuts (f, R) of t of  m(f, R) e(f) g(R),   |t| <= p,

(R the root-keeping trunk, f the cut-off forest, alpha(empty) = g(empty) = 1, m the multiplicity) is linear in
alpha, hence **linear in b** for fixed A and g, with coefficient vector Psi_g(t) = sum_R m g(f) Phi(R). Forests
containing • contribute 0 (g(•) = 0), and g(t) cancels, so g is needed only on orders 2..p-1. In the D(1) case
alpha is in H (`NOTES.md` Section 2), so beta is in H_(p-2) (Theorem 3 there) and so is g (Corollary 2), i.e.
g([v]) = -g(v∘•) for |v| <= p-2: g is determined by its values on the trees whose root has at least two children,
19 unknowns instead of 36 at p = 7.
Program `eff2/gen_gform.py` (msolve input over GF(P), P = 2147483629; options d1, stab, rab, slice, lin).
Test `eff2/test_gform.py` [X mod P] (log `eff2/logs/test_gform.log`): at Butcher's 1969 method (rational, effective
order 5, satisfies D(1) exactly) with g = beta^(-1) computed exactly from `../effcheck.py`'s beta, all equations of
the (5, 5) system vanish (17 equations; 21 with d1; 22 and 26 with the stability equations added); with a_54
changed by 1/7, 16 of 17 (14 of 21) do not.

Sizes at (7, 7), counting the 7 stability equations (option stab), which all runs below include: general case 64
unknowns, 92 equations, total degree <= 7, at most 191 terms per equation; D(1) case 46 unknowns, 98 equations
(85 tree conditions, 6 D(1) equations, 7 stability equations), degree <= 7, at most 136 terms (against 27 unknowns, 48-55 equations with up to
7270 terms in the beta-eliminated systems of `lower7/`). (8, 8) for linear problems, D(1): 66 unknowns, 143 equations.

**msolve runs** (workstation, `~/rk_effective/eff2/gen/eff2/ms/`, `msolve -t 1 -g 1`, each capped at 32 GB
resident by systemd-run, 24 h limit):
- (5, 6) negative control (31 unknowns): **[1]**, i.e. empty modulo P [M], in under 1 s, 6 MB (as it must be: a
  5-stage method cannot have effective order 6, by the stability function).
- **(7, 7) D(1)** (46 unknowns; the target D(1) case, msolve PID 710737): **killed by the OOM killer at its 32 GB
  resident cap at 2026-12-11 05:48:33 +03**, after about 35 minutes of CPU time, **with no result** (empty output;
  the kill took the whole scope, so `runms.sh` wrote no exit line; found by checker B from the kernel log and
  `journalctl --user`). It is on the `FUTURE_TASKS.md` list of jobs to rerun with a higher memory cap.
- Positive controls, still running at 06:27 +03 (checker B), no output yet: (5, 5) D(1) (17 unknowns; contains
  Butcher's method; PID 710736, 74 min, 5.4 GB) and (6, 6) D(1) with 3 random affine slices (28 unknowns; the D(1)
  solutions at (6, 6) have local dimension 3 [N]; PID 710731, 74 min, 27.9 GB, close to its 32 GB cap).
- Stopped by me to stay within the shared machine's memory (9 runs at up to 32 GB each would have exceeded the
  free memory): (7, 7) general, (7, 7) general with the Rabinowitsch variable, (7, 7) D(1) with Rabinowitsch,
  (6, 6) general with 3 slices, (7, 7) linear D(1) with 4 slices, (8, 8) linear D(1). They reached 1.3-4.5 GB in the
  first minute; no result.
[H] That the positive control (5, 5) D(1) needs minutes suggests that positive-dimensional systems are hard for
msolve in this form too. The (7, 7) D(1) system did not finish within 32 GB either. A result [1] would be [M] only
and would need the controls and a second prime first.
Fixing c_s = 1 in the d1 option loses no D(1) solution when s = p [P, checker B]: the D(1) equation for column s
reads b_s (c_s - 1) = 0, and b_s = 0 would make the stability function of degree < s = p, contradicting
R(z) = e^z + O(z^(p+1)).

**3.2 Why Butcher's s = p argument cannot transfer: the quotient of "chain" trees [P, X].** For m >= 1 let
T_m = {Gamma^j(v) : j >= 0, |v| <= m} (Gamma(v) = [v]). This set is closed under the cut operations (the trunk and
the pieces of a cut of Gamma^j(v) are again of this form, because the trees of order <= m are closed under taking
subtrees and root-keeping subtrees), so the effective-order equations at trees of T_m involve alpha and beta on
T_m only. Count of the conditions that remain after beta is eliminated, i.e. the number of independent
conditions on alpha restricted to T_m: at order n it is |T_m of order n| minus the rank of L_n restricted to T_m.
**Claim:** for n > m this is exactly 1, the tall-tree condition (stability function). *Proof* (wording corrected
after the checks, items (a) and (b)). For n > m every non-tall tree of T_m of order n can be written uniquely as
t = Gamma^J(w) with w of root degree != 1 (J maximal; then J >= 1 and |w| <= m, since w is a subtree of any v with
t = Gamma^j(v), |v| <= m). (a) Uniqueness needs root degree != 1, not just "v not tall": for example
Gamma^j([[•,•]]) = Gamma^(j+1)([•,•]). Its row of L_n (`NOTES.md` Section 1: L(t, u) = number of leaves of t whose
removal gives u, minus 1 if t = [u]) has the entry -1 at Gamma^(J-1)(w), which has depth exactly J-1, and its other
(positive) entries at the trees Gamma^J(w minus a leaf). (b) These have depth **at least** J, not exactly J: removing
a leaf can leave a root with a single child, and the result can even be tall. Ordering the rows by decreasing J and
the columns by depth, the non-tall rows form a triangular block with diagonal -1, so the rank is the number of
non-tall rows; the tall column is the diagonal of no row, and the tall row is zero (its leaf removal and the
single-child term cancel). The one remaining equation is the tall-tree condition, which is the classical one (the
restriction to tall trees is a homomorphism onto a commutative group, so conjugation acts trivially). QED.
Computed [X] (`eff2/quot.py`, exact rational ranks; run on the workstation in `~/rk_effective/eff2/quot/`;
reproduced with their own code by both checkers, for p <= 10 and m <= 8):

| p | all trees | caterpillars | T_3 | T_4 | T_5 | T_6 |
|---|---|---|---|---|---|---|
| 7 | 49 | 33 | 7 | 8 | 12 | 22 |
| 8 | 116 | 65 | 8 | 9 | 13 | 23 |
| 9 | 287 | 129 | 9 | 10 | 14 | 24 |

(number of conditions through order p; per order, T_m gives the full count 1, 1, 1, 2, 5, 11 through order m and then
1 per order.) Butcher's proof of s > p for p >= 5 (Butcher 2016, Theorem 324B [Q]) uses only conditions at
chain trees Gamma^j(v) with |v| <= 5 and j >= p-5 (the products b^T A^(p-4) X, b^T A^(p-5) X in its proof). By the
claim, for effective order the conditions at these trees of order > 5 reduce to the stability function, so
Butcher's argument as written gives nothing for effective order.
**Consequence (corrected after the checks).** On T_5, effective order p is equivalent to effective order 5 together
with R(z) = e^z + O(z^(p+1)). The count alone does not show that the T_5 conditions can be met with p stages; this
needs a p-stage method with effective order 5 and the exponential stability function through order p. For p = 5, 6
the known (5, 5) and (6, 6) methods are such methods. For p = 7 checker A found one [N]
(`../checks/effective_order2_a/s7_effo5_stab7_seed1.txt`: all 35 equations on T_5 trees through order 7 hold to
2.3e-58, effective order 6 fails), and checker B constructed such methods for p = s = 7, 8, 9 [N]
(`../checks/effective_order2_b/t5_examples.log`). So **any proof that p stages do not suffice for effective order p
(p = 7, 8, 9) must use trees outside T_5** [N for p <= 9; H for p >= 10]. In particular a proof of S_eff(7) >= 8
must use trees outside T_5 at orders 6 and 7, i.e. **trees whose first vertex with two or more children is the root
(order 6) or the root or the root's child (order 7)**, and (by `NOTES.md` 3.3) trees that are not caterpillars.
(The earlier wording "branching below the root's child" was wrong.)

**3.3 The cut-word dimension framework (technique A of the supervisor) [P, N].** The framework of
`../superlinear/PROOF.md` and `../growth12/NOTES.md` works with columns w1 and rows bu for words in A and C, i.e.
with the caterpillar trees only (stated in `../superlinear/PROOF.md`: only the caterpillar conditions are used).
Its right side (E_k, F_k: depends on A and c) is unchanged by conjugation, as the supervisor says. But every
statement it can produce is a statement about linear problems, and S_eff^lin(7) = 7 ([N]: the 30 refined (7, 7)
linear methods of `NOTES.md` 3.2). So **no version of the framework, with or without a deficit term, can show
S_eff(7) >= 8**; this is the observation of `NOTES.md` 3.3, made precise here. At p >= 8 it could raise the lower
bound through linear problems (S_eff(p) >= S_eff^lin(p)); there the known values are S_eff^lin(8) <= 9 and
S_eff^lin(9) <= 11 (Section 1.4) against the lower bound p.

What the corrected relation looks like (data at stored methods, `eff2/logs/rightside_run1.log` [N]): with
F_k = columns with polynomial zero and R_j = span of the rows bu, |u| <= j, the classical framework has
<R_j, F_k> = 0 for j + k + 1 <= p. For an effective-order method, b u x for x = sum l_w w1 in F_k equals
sum l_w (alpha - e)(uw), which is not zero; its rank is small:

| method | rank <R_j, F_k> at (j, k) = (1, 2), (2, 2), (1, 3), (2, 3), (3, 3) | uniqueness of polynomials fails from length |
|---|---|---|
| (6, 6) file 1 | 1, 1, 2, 4, 4 | 3 |
| (7, 7) linear, file C_1 | 1, 1, 2, 4, 4 | 3 |
| (7, 8) file A_1 | 0, 1, 1, 3, 3 | 4 |
| (8, 9) linear, file D_1 | 0, 1, 1, 3, 4 | 4 |
| (9, 11) linear | 0, 1, 1, 3, 3 | 4 |
| (8, 10), (9, 12) (K-pattern) | 0, 0, 0, 0, 0 | > 4 |

Two things fail at once: the left-side annihilation (as the supervisor expected) and, from word length 3 or 4,
the uniqueness of polynomials (lem:sep), on which |D_i| = i + 1 and the map phi rest; lem:sep is proved from
left-side conditions (pairing with the rows bC^a, i.e. b c^k = 1/(k+1)), so it is lost too. [H] A corrected count would therefore need (i) a replacement for phi on
E_k (columns whose polynomial is defined only modulo the polynomials of the zero combinations, dimension sep_k)
and (ii) the bound on rank <R_j, F_k>. On linear problems (alpha - e) on caterpillars of order n is L_n beta plus
lower terms, with beta in a space of dimension 2^(n-3) (`NOTES.md` Section 1), so rank <R_j, F_k> <= the number of
caterpillars carrying beta on the orders involved; the observed ranks (at most 4 at total length 6) are far
below that, so this crude bound gives nothing at p = 8. I did not find a usable corrected inequality.

**3.4 First defect order [P]** (a sharpening of `NOTES.md` Theorem 3, from its proof). Write
delta_chi(v) = chi([v]) + chi(v∘•) - chi(•)chi(v) and d = b^T (A + C - I), so delta_alpha(v) = d^T Phi(v). Let m0 be
the least order of a tree u with delta_beta(u) != 0, and suppose m0 <= p-2. Then delta_alpha(v) = 0 for |v| <= m0,
and on the trees of order m0 + 1:
  delta_alpha(v) = - sum over leaves l of v of delta_beta(v minus l)     (|v| = m0 + 1),
so the vector (d^T Phi(v))_{|v| = m0+1} lies in the image of the leaf-removal matrix N (T_(m0+1) x T_(m0), full
column rank), and is not zero. *Proof:* identity (*) in the proof of Theorem 3: all terms with |R_c| < m0 vanish,
the only terms with |R_c| = m0 come from cutting one leaf, and alpha(•) = 1; nonzero because N is injective.
Consequence for explicit s-stage methods: d is orthogonal to Phi(v) for all |v| <= m0, in particular to
1, A1, ..., A^(m0-1) 1; when s = p these vectors are linearly independent (A^k 1 has its first nonzero entry
c_2 a_32 ... a_(k+1,k) != 0 at stage k+1, by `lower7/NOTES.md` 1.1), so the non-D(1) case with large m0 is
strongly restricted. [H] This gives a natural case split for exact computations (m0 = 1, ..., p-2, or D(1)), but I
did not reach a contradiction in any case by hand. (Small m0 is the generic case: the non-D(1) (6, 6) methods have
d^T c = 0.0185, 0.0086, -0.0189, 0.0276 (files 3, 4, 5, 7; 40 digits), so delta_alpha([•]) != 0 and m0 = 1 [N].)

**3.5 Literature.** Butcher and Sanz-Serna (1996), doi:10.1016/S0168-9274(96)00028-1 (now in `literature/`), was
read: Corollary 1 there gives T_p + 1 conditions [Q], which agrees with `NOTES.md` Section 1, and their Theorem 1
is the triangular elimination of beta used in `NOTES.md` Theorem 3 (same ordering by root degree). Their Section 4
notes that the tall-tree conditions are necessary (the linear constant-coefficient case), which is the stability
function argument behind S_eff(p) >= p. They do not discuss D(1), subgroups or stage numbers.

## 4. Summary of results of this session

- Harvest: 54 new methods of effective order 9 stored and checked independently [N]; among them **S_eff^lin(9) <= 11**
  (linear problems; before 12) [N]. No genuine method at the open cases (8, 9), (9, 11), (10, 13), (10, 14) after
  about 200,000, 40,000, 3,500 and 6,600 starts; all 21 old jobs stopped.
- Lower bounds, no proof of S_eff(7) >= 8. Proved: the conditions are linear in b in the form g*alpha = e*g (3.1);
  in the cut-closed families of chain trees Gamma^j(v), |v| <= m, effective order imposes nothing above order m
  except the stability function (3.2; so Butcher's s = p argument cannot transfer, and, by 7-, 8- and 9-stage
  examples of the checkers [N], a proof must use trees whose first branching is at the root or the root's child); the first defect order m0 and the image-of-N constraint (3.4). Shown: the cut-word
  framework is caterpillar-only and so cannot give S_eff(7) >= 8 (3.3), with data on how the left side fails.
- Exact computation: a new, much sparser msolve formulation (3.1), validated at Butcher's method and by the (5, 6)
  control; the (7, 7) D(1) run was killed at its 32 GB memory cap without a result; the two positive controls were
  still running (Section 6).

## 5. Files (this session)

In `realization/effective_order/`:
- `NOTES2.md` (this file); `methods/`: 54 new method files (Section 1.3).
- `eff2/gen_gform.py` (linear-in-b system generator), `eff2/test_gform.py` (its test), `eff2/genall.sh`, `eff2/runms.sh`
  (workstation drivers), `eff2/quot.py` (condition counts in cut-closed quotients), `eff2/rightside.py` (cut-word
  data E_k, F_k, rows, pairings), `eff2/stage_struct.py` (stage-order defects; renamed from `struct.py`, see 2.2), `eff2/nodegap.py` (node separation).
- `eff2/logs/`: `check_new_p9_methods.log` (independent checks of the 54 methods), `test_gform.log`, `genall.log`
  (system sizes), `rightside_run1.log`, `struct_run1.log`.
Workstation: `~/rk_effective/eff2/` (check/, rs/, quot/, gen/eff2/ms/ with the msolve inputs, logs and outputs),
PID files `~/rk_effective/eff2/pids_eff2.txt` (launcher PIDs) and `pids_msolve_children.txt` (msolve PIDs).

## 6. Jobs

Stopped (by recorded PID): the 21 old searches (Section 1.2) and `refdaemon.sh` 2430395 (core 63, idle after its
queue; `refd/state.txt` shows all candidates processed). Not touched: `refdaemon2.sh` 2672765 (core 53, not in my
list of cores).
Started (all in `~/rk_effective/eff2/`): independent checks on cores 22-25 (finished); `genall.sh` on core 29
(finished); ten msolve runs on cores 22, 23, 24, 25, 27, 28, 30, 37, 38, 39 (launcher PIDs 710688-710697): (5, 6)
finished ([1]); six stopped by me for memory (msolve PIDs 710730, 710733, 710734, 710735, 710738, 710739).
**Corrected after the checks:** msolve 710737 (core 27, **(7, 7) D(1)**) did **not** keep running: it was killed by
the OOM killer at its 32 GB resident cap at 05:48:33 +03 (about 35 min of CPU time), with empty output (checker B);
it is on the `FUTURE_TASKS.md` rerun list (higher memory cap). Still running at 06:27 +03 (checker B): msolve 710736
((5, 5) D(1) control; launched for core 23, checker B saw it on CPU 25; 5.4 GB) and 710731 (core 24, (6, 6) D(1)
with 3 slices, control; 27.9 GB, close to its cap), each capped at 32 GB resident and 24 h; outputs
`~/rk_effective/eff2/gen/eff2/ms/out_<name>.txt`, logs (with peak memory from /usr/bin/time) `log_<name>.txt`.
How to read a future (7, 7) result: "[1]" in out_s7p7d1.txt means no D(1) method with 7 stages and effective order 7 exists
modulo P = 2147483629 [M]; it counts only if both controls finish with a basis different from [1], and then needs a
second prime and a certificate over Q.

## 7. Next steps [H]

1. Rerun (7, 7) D(1) with a higher memory cap (it failed at 32 GB) and read the two control results. If (7, 7) D(1) gives [1] and the controls do not: repeat with a second prime, then
   certify over Q (Singular/Macaulay2 are not installed on the workstation; a certificate 1 = sum h_i f_i could be
   produced modulo several primes and lifted). If msolve runs out of memory, split the D(1) case further (e.g. by
   which c_j equal 1, or by fixing the zero pattern of b), or eliminate b by the D(1) back substitution.
2. The non-D(1) case: split by the first defect order m0 (3.4); each case adds d^T Phi(v) = 0 for |v| <= m0 and the
   image-of-N constraint at order m0 + 1, linear in d.
3. Upper bounds with structure: a reduced (10, 13) / (10, 12) ansatz inside H with the K-pattern of the (8, 10) and
   (9, 12) methods (D(1), c_s = 1, b_2..b_K = 0, C(2), C(3) and Aq = 0 on the later stages), reduced by hand to the
   conditions that remain in H, with node separation and bounded coefficients enforced. Not built in this session.
   For (7, 7) and (8, 9) the data give no structure to impose (Section 2.2).
4. Linear problems at p = 8: S_eff^lin(8) >= 9 would raise the lower bound S_eff(8) >= 9. The cut-word framework
   needs a replacement for lem:sep (Section 3.3) before it can be used there.
