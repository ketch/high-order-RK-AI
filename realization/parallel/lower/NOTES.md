# Lower bounds on P(p): three tools, an upper bound for linear problems at depth p + O(p^{1/2}), and what a proof must do

Date: 2026-12-11. Research agent for the realization supervisor. Everything runs on the laptop in seconds; no
workstation jobs.

**Checked twice, corrections applied (2026-12-11).** Check A (`../../checks/parallel_lower_a/CHECK.md`): Proposition 4,
its table (own code, two other primes), Observation 5 and Section 4.1. Check B (`../../checks/parallel_lower_b/CHECK.md`):
Lemmas 1-3, Corollary 3a, the data of Section 2 (midpoint extrapolation reproduced over Q), Section 4.2 and Section 5,
with tests of the lemmas over Q and in high precision (no violation). Not checked by either: the "level version of
Theorem 1" and the single-node-steps paragraph of Section 2 (read by B only). Changes are marked inline
"[corrected, check A/B]" or "[added from check A/B]". Not peer reviewed.

**Labels.** [P] proved here by hand (complete proof in this file); [X] exact computation over Q; [M] exact computation
modulo a prime; [N] numerical; [Q] quoted (file and location); [H] heuristic or interpretation.

## 0. Summary

1. **No lower bound on P(p) growing faster than p^{1/2} was found, and no better constant.** I have no proof of any
   new general bound. What I have is below.
2. **Upper bound for linear problems slightly above the least depth [P, with M witnesses] (Section 3).** For every
   R >= 1 and p = R(R+1) + 2 there is an explicit method with rational coefficients that satisfies the caterpillar
   conditions of order p (the order conditions for y' = M(t)y) and runs in **p + 2R - 2 steps on R processors**.
   [corrected, check A: that it fails at order p+1 is [M] for R <= 10 only, not proved for general R; for general R
   the proof also relies on the proof of z_s != 0 in `../../checks/quadratic_construct/CHECK.md`, which needs a second
   reader (Section 3); for R <= 10 all z_s != 0 [M].] R is about p^{1/2}. Examples: order 32 in 40 steps on 5
   processors, order 58 in 70 steps on 7, order 112 in 130 steps on 10. The method is the joined pipeline of
   `../../quadratic/construct/NOTES.md` (Theorems 1 and 2 there), built with the choices made in the proof of its
   Theorem 1; the new part is that this choice gives a schedule layer by layer. With the counting bound this gives
   **P_lin(p, p + 4p^{1/2} + O(1)) = Theta(p^{1/2})**, where P_lin(p, D) is the least number of processors for linear
   order p in D steps. Before: Theta(p^{1/2}) was known only at depth about 2p (`../DEPTH_OF_CONSTRUCTION.md`).
3. **Consequence for proofs [P for the implication, H for its use] (Section 4).** Every lower-bound tool known in the
   project for P (order <= depth, the prefix lemma, the counting bound, Lemma 1 below, and the arguments of
   `../NOTES2.md`, Section 3) loses at most a bounded number of orders per extra step of depth. Any argument of that
   kind gives at most O(p^{1/2}) for linear problems, because of item 2. A bound growing faster than p^{1/2} for
   linear problems (the conjecture P(p) = ceil(p/4) of `../NOTES2.md`, Section 6, would need one at least for classical
   order) must use the depth exactly p in a way that collapses when the depth grows by about 2p^{1/2}. The small
   cases show such a collapse: at p = 9 two processors fail numerically at depth 9 and succeed at depth 10 for linear
   order 9 (`../NOTES2.md`, Section 4.2 [N]).
4. **Three tools for methods with a schedule [P] (Section 1):** Lemma 1 (columns of words of length <= k cannot vanish
   on the first 2k + (D-p) steps unless their polynomial is 0), Lemma 2 (the cut of `short_proofs.tex` holds step by
   step), Lemma 3 (the block argument of the superlinear theorem with steps in place of stages: across a window of
   steps without new pivots, polynomials pass with two letters, J^2, however long the window). Section 2 explains
   why they give nothing beyond the counting bound and records the profile of midpoint extrapolation [M; X in check B],
   where d_k = k(k-1)/2.
5. **Within the family of joined layer systems (the family of item 2), [P in that model]:** with D = p + Delta steps and
   layer width W, W (Delta + 2) >= p - 2 (Section 4.2). So in that family depth exactly p needs W >= (p-2)/2 in the
   layer schedule. This is a statement about one construction family, not a lower bound for methods.
6. **P(17) >= 3 reduces to one open small case [P, conditional] (Section 5).** Two processors at depth 17 force 33
   stages = S_lin lower bound, hence a minimal end; NOTES2 Lemma 3.4 excludes the minimal opening d_4 = 3 at such an
   end. What remains is an end with d_4 = 4, d_5 = 5 (growth by one from degree 4 to 5), which the project has not
   excluded for tableau ends either (`../../checks/growth_measure_b/CHECK.md`). [corrected, check B: the first version
   did not cover d_4 = 4 at the reflected end (widths 2, 2, 2); check B's lemma (at most one zero column under D(1) in a
   minimal tableau) shows that the reflected case cannot occur, so only the column end with widths 1, 2, 2 remains;
   that lemma is checked once, by check B only.]

## Notation

As in `../NOTES2.md` and `writeup/proof/short_proofs.tex` (called SP). A method (A, b), c = A1, C = diag(c),
explicit, of *linear order p*: b w 1 = <Q_w> for all words w in A, C with |w| <= p-1 (the caterpillar conditions;
<f> = integral of f over [0,1], Q_w = w(J,t)1, J = integration from 0, row polynomials use J* f(t) = integral from t
to 1). A *schedule in D steps*: a map g from stages to {0, ..., D-1} with a_ik != 0 => g(k) < g(i); n_l = number of
stages at step l; processors = max n_l. Stage 1 has a zero row; we put it at step 0 and (as in `../PREFIX_LEMMA.md`)
assume it is the only stage at step 0. P(p) uses D = p. V_j = columns that vanish at every stage of step < j;
R_{<=m} = rows that vanish at every stage of step > m. E_k, F_k, Ehat_k, Fhat_k, d_k = dim F_k as in SP. For 2k <= p
every column x in E_k has a unique polynomial phi(x) (SP lem:sep). For 2k <= p put

  A_j(k) = phi(E_k cap V_j),   g_k(j) = dim A_j(k)   (polynomials of degree <= k carried by columns that start at step j).

P_k = polynomials of degree <= k. "Pivots of a column space X at step l" = dim(X cap V_l) - dim(X cap V_{l+1}); for a
row space Y, "last pivots at step l" = dim(Y cap R_{<=l}) - dim(Y cap R_{<=l-1}). Fact used throughout (NOTES2 Lemma 3.1,
which holds for any schedule): A maps V_j into V_{j+1}; a row b u whose word u has a letters A lies in R_{<=D-1-a}.

## 1. Three tools

### Lemma 1 (exact budget) [P]

*Let a method of linear order p have a schedule in D = p + Delta steps (Delta >= 0). Let 2k <= p, 1 <= j <= D, and
m = j - k - Delta. Then every Q in A_j(k) satisfies Q(0) = 0, and Q = tQ' with <t (1-t)^{D-j} Q' t^i> = 0 for
0 <= i <= m-1. Hence g_k(j) <= max(0, min(k, 2k + Delta - j)); in particular A_j(k) = 0 for j >= 2k + Delta.*

*Proof.* Let x in E_k cap V_j with polynomial Q. Stage 1 is at step 0 < j, so x_1 = 0; the first entry of any column
expression is Q(0) (nonempty words give columns with first entry 0 and polynomials vanishing at 0; the empty word gives
1 and 1). So Q(0) = 0, Q = tQ' with deg Q' <= k-1. Let a = D - j >= 0 and u = A^a C^i with i <= m-1. Then |u| = a + i
<= D - j + j - k - Delta - 1 = p - 1 - k, so by SP eq. (eq:pair) (b u) x = <P_u Q>, where the row polynomial of b A^a C^i
is (1-t)^a t^i / a!. The row b u has a letters A, so it vanishes at every stage of step > D-1-a = j-1, while x vanishes
at every stage of step < j. So (b u) x = 0, i.e. <t (1-t)^a Q' t^i> = 0 for 0 <= i <= m-1. The bilinear form
(Q', r) -> <t (1-t)^a Q' r> on P_{k-1} x P_{m-1} has a positive weight on (0,1), so its Gram matrix on the smaller of
the two spaces is positive definite (its entries are rational, so the rank is the same over every field of
characteristic 0); its rank is min(k, m). So Q' lies in a space of dimension k - min(k, m). QED

For Delta = 0 and j = 2k this is SP lem:sep applied to the weighted prefix tableau of `../PREFIX_LEMMA.md` (levels
0..2k-1, order 2k); I state it separately because the dimension bound for j < 2k is used with Lemma 3. Test [M]: no
violation in the profiles of midpoint extrapolation (p = 8, 12, 16; `profile.py`, `check_lemmaA`); the same test with
a wrongly assumed larger order reports violations (positive control).

### Lemma 2 (the cut, step by step) [P]

*Let X be a space of columns and Y a space of rows with y x = 0 for all y in Y, x in X. Then for every step l,
(pivots of X at l) + (last pivots of Y at l) <= n_l.*

*Proof.* Let X_l be the restriction of X cap V_l to the stages of step l; its dimension is the number of pivots of X
at l (the kernel of the restriction is X cap V_{l+1}). Let Y_l be the restriction of Y cap R_{<=l} to the stages of
step l; its dimension is the number of last pivots of Y at l. For x in X cap V_l and y in Y cap R_{<=l}, x vanishes
before step l and y after step l, so 0 = y x = (restriction of y)(restriction of x). So X_l and Y_l are orthogonal
subspaces of K^{n_l}, and their dimensions add to at most n_l. QED

With X = E_l, Y = Fhat_k (or X = F_l, Y = Ehat_k), l + k <= p-1, summing over the steps gives SP eq:cut-bounds. The step
form is stronger only if the pivots of the two spaces are forced onto the same steps; I found nothing that forces this.

### Lemma 3 (quiet windows) [P]

*Let 2(k+2) <= p and let j < j' be steps. Call the window [j, j') quiet if E_k and E_(k+2), and F_k and F_(k+2), have
the same number of pivots in the window (the steps j, ..., j'-1). Then J^2 A_j(k) is contained in A_{j'}(k+2), and the
inclusion is strict if A_j(k) != 0. Hence g_{k+2}(j') >= g_k(j) + 1 if g_k(j) > 0.*

[corrected, check B: the earlier wording, "for i = k and i = k+2, the spaces E_i and F_i have the same number of
pivots", could be read as #pivots(E_i) = #pivots(F_i); the proof uses the condition as now stated. Pivot counts per
step do not decrease with the degree, so equality over the window is equality at each step of it.]

This is Steps 2-4 of the proof of Theorem 1 in `../../superlinear/PROOF.md` with "vanishes on the stages <= s" replaced
by "lies in V_j". I give the whole proof.

*Proof.* Let W be the set of stages with steps in [j, j'). For i = k, k+1, k+2 let R_i be the restriction of
E_i cap V_j to W and G_i that of F_i cap V_j. dim R_i = dim(E_i cap V_j) - dim(E_i cap V_{j'}) is the number of pivots
of E_i in the window, which increases with i; it is the same for i = k and k+2, so the same for k+1, and R_k, R_{k+1},
R_{k+2} are equal (nested, same dimension): call it R. Likewise G_i = G.
A and C act on R: for x in E_k cap V_j, Ax and Cx are in E_{k+1} cap V_j, and their restrictions to W are A_W x_W and
C_W x_W, where A_W, C_W are the diagonal blocks on W, because x vanishes at the stages before W (A only uses earlier
steps). Since R = R_k, every element of R is such a restriction, so A_W R and C_W R lie in R_{k+1} = R; in the same way G
is invariant. On T = R/G, C_W induces a diagonalizable map (C_W is diagonal and R, G are C_W-invariant) and A_W a
nilpotent one (A_W is strictly lower triangular in the stage order).
The column (CA - AC - A^2) x, for x in E_k cap V_j, lies in E_{k+2} cap V_j and has polynomial (tJ - Jt - J^2) phi(x) = 0,
so it lies in F_{k+2} cap V_j and its restriction lies in G. So on T, C_T A_T - A_T C_T = A_T^2. By the Lemma in
`../../superlinear/PROOF.md` (C diagonalizable, A nilpotent, CA - AC = A^2 imply A^2 = 0), A_T^2 = 0. So for
x in E_k cap V_j there is y in F_{k+2} cap V_j with (A^2 x - y)_W = 0. Then A^2 x - y lies in E_{k+2} cap V_{j'} and has
polynomial J^2 phi(x). This proves the inclusion.
Strictness. Put U_i = A_j(i), V_i = A_{j'}(i) for i = k, k+1, k+2. phi maps E_i cap V_j onto U_i with kernel F_i cap V_j,
and maps E_i cap V_{j'} + F_i cap V_j onto V_i; so T = R/G = (E_i cap V_j)/(E_i cap V_{j'} + F_i cap V_j) is identified
with U_i / V_i for each i, compatibly with the inclusions, and C_T corresponds to multiplication by t from
U_i/V_i to U_{i+1}/V_{i+1}. Suppose J^2 U_k = V_{k+2} and U_k != 0. Let m be the least order of vanishing at 0 of a
nonzero element of U_k and u in U_k of order m. All elements of V_{k+2} = J^2 U_k have order >= m+2, and so do those of
V_k and V_{k+1} (contained in V_{k+2}). Since C_T is diagonalizable, u = v + sum over lambda of u_lambda with v in V_k,
u_lambda in U_k and (t - lambda) u_lambda in V_{k+1}. So v has order >= m+2; for lambda != 0, u_lambda has order >= m+2;
for lambda = 0, t u_lambda has order >= m+2, so u_lambda has order >= m+1. Hence u has order >= m+1, a contradiction.
The dimension statement follows because J is injective. QED

**Corollary 3a [P].** *With D = p and 2(k+2) <= p: if g_k(j) > 0, then some step in [j, 2k + 3 - g_k(j)]
carries a new pivot of E or F from degree k to degree k+2.* Proof: put g = g_k(j) and j' = 2k + 4 - g. Then j' > j
(for j >= 1 Lemma 1 at (k, j) gives g <= 2k - j, so j' >= j + 4; for j = 0, g <= k + 1), and j' <= p since
2k + 4 <= p. If no step in [j, j') = [j, 2k + 3 - g] carries such a pivot, the window [j, j') is quiet, and Lemmas 3
and 1 (at (k+2, j')) give g + 1 <= g_{k+2}(j') <= 2(k+2) - j' = g, a contradiction. QED
[corrected, check B: the first version stated the range [j, max(j, 2k + 2 - g_k(j))] and used j' = 2k + 3 - g_k(j),
for which Lemma 1 gives only g_{k+2}(j') <= g + 1, so there is no contradiction (off by one). The stated range is
neither proved nor refuted: it held in all 2,326 cases check B tested, but there the first new pivot always came at
least 2 steps before 2k + 2 - g, so the tests do not distinguish the two forms.]
(This says only that the "noise" needed by the superlinear theorem must occur in the first 2k+3 steps (steps
0..2k+2, since g_k(j) >= 1), not that there is much of it.)

## 2. Why these tools give nothing beyond the counting bound, and one data set

- **A level version of Theorem 1 of `../../superlinear/PROOF.md`, weaker than the stage version [H, sketch only;
  corrected, check B: it was labeled [P], but only a sketch is given, and neither check verified the inequality].**
  With Lemma 3 in place of Steps 2-4, Steps 5-6 seem to go through with windows of steps in place of blocks of
  stages, except that a step that contains a new pivot can also contain up to n_l old pivots, each of which can carry
  a polynomial drop. The result would be k+1 <= (delta+1)^2 + delta + (2 delta + 2) P with delta = d_{k+2} - d_k,
  which is never better than the stage version. The depth does not enter.
- **The budget principle [P for each instance, H as a principle].** Every argument above that uses only exact values
  (the pairing <P_u, Q_w>) pays at least one letter per step of depth: to make a column vanish on the first j steps
  costs j letters A (or polynomial factors q_l(C) of degree >= 1 that kill step l), and to make a row vanish after
  step j costs D - j letters. With D = p the total is >= p > p-1, the longest word with a known value. This is the
  reason why order <= depth is sharp (Iserles-Norsett), why Lemma 1 stops at j = 2k, and why the window arguments of
  `../NOTES2.md`, Section 3.6, cannot bound the rank. Any processor bound has to come from the dimensions of the
  residual spaces F_k, Fhat_k, as NOTES2 already says; Lemmas 2 and 3 are the residual-space statements I could prove
  step by step, and they only redistribute the global count.
- **Single-node steps do not force width either [P, short].** If all stages of a step l have the same node
  lambda != 0, then A_{l+1}(k+1) contains J U + (t - lambda) U for U = A_l(k), and this has dimension >= dim U + 1 when
  U != 0 (an equality would give an eigenvector u of (t-lambda)^{-1} J, i.e. J u = mu (t-lambda) u, whose only polynomial
  solutions are (t-lambda)^n with lambda = 0). Iterating along the diagonal gives g_k(l) >= k for l <= k, i.e. drops are
  postponed, but Lemma 1 still allows one drop per step from step k to step 2k, which costs no width.
- **Data: midpoint extrapolation [M; X in check B] (`profile.py`, `logs/profile_midpoint_p*.log`).** For Gragg
  extrapolation with step numbers 2, 4, ..., p as one tableau (`../../checks/literature_a/check_midpoint_extrap.py`),
  with the wrap-around schedule on floor(p/4)+1 processors (p = 8, 12, 16): d_k = k(k-1)/2 for every k <= p/2
  (residual spaces grow quadratically, not like k^{3/2}); all pivots of E_k lie in steps <= k. The lists g_k(j) below
  start at j = 0 (g_k(0) = k+1; for j >= 1, g_k(j) <= k by Lemma 1). g_k(j) = k+1-j (until it reaches 0) except for
  k = 4 at p = 8, k = 5, 6 at p = 12, and k = 5, 6, 7, 8 at p = 16, where some drops are postponed (p = 16: g_5 = 6, 5,
  4, 4, 2, 1, 0; g_6 = 7, 6, 6, 5, 4, 2, 1, 0; g_8 = 9, 8, 8, 8, 8, 8, 7, 7, 4, 0). [corrected, check B: the first
  version gave the exceptions as k = p/2 and p/2 - 1, which is wrong for p = 8 and p = 16, and did not say where the
  lists start; check B's independent code gives the same tables over Q.] Whether depth exactly p forces d_k to grow
  faster than k^{3/2} is the natural question that this suggests; I could not prove anything about it. (Small data
  against a strong form [N, check B]: the 11- and 12-stage depth-8 tableaux of NOTES2 have d_4 = 4, between the
  minimum 3 and the extrapolation value 6; the 13- and 15-stage two-processor ones have d_4 = 5 and 6. [corrected,
  check B: the first version said that all the depth-8 two-processor tableaux have d_4 = 4; NOTES2 Section 3.7 states
  it correctly.])

## 3. Linear problems: order p in p + 2R - 2 steps on R processors

**Proposition 4.** *Let R >= 1, k = R(R+1)/2 and p = 2k + 2 = R(R+1) + 2. There is an explicit Runge-Kutta method with
rational coefficients, c = A1, with 2 N1(k) stages (N1(k) as in `../../quadratic/construct/NOTES.md`, Theorem 1), that
satisfies all caterpillar conditions of order p and has a schedule in p + 2R - 2 steps on R processors.*
Status: [P] from Theorems 1 and 2 of `../../quadratic/construct/NOTES.md` [Q, checked there and in
`../../checks/quadratic_construct/CHECK.md`] and the support argument below, for parameters outside a proper algebraic
subset, **and, for general R, from the proof that all z_s != 0 in the section "z_s != 0 [P]" of
`../../checks/quadratic_construct/CHECK.md`** (pipeline, no unit column in F_k, and joining), which its author marks as
needing a second reader [corrected, check A]. Theorems 1 and 2 do not cover the condition z_s != 0, which is needed for
the rescaling to c = A1, inside each part and after joining; if it failed, the repair of construct Section 4 would add
stages and could break the schedule. (FINDINGS 53 relies instead on `ORDINARY.md`, which uses k extra stages and does
not give 2 N1(k) stages with width R.) Check A verified that the freedom used in that proof (null rows added to the row
of the first stage of a layer, generic nodes, generic extensions B_d in the join) is available under the restricted
choices made here, so the proof applies as used; its own correctness is outside both checks of this note. For
R <= 10 the dependency does not arise: [M] for one parameter choice for R = 1, ..., 10 (p = 4 to 112): all caterpillar
conditions hold through order p and fail at order p+1, all z_s != 0 (no stage needs the repair), the schedule is valid
(`pipeline_layers.py`, `logs/pipeline_layers.log`), which suffices by (d). Failure at order p+1 is [M] for these R only;
for general R the proof gives order >= p, and nothing below needs "exactly p" [corrected, check A].

*Proof.* (a) *The pipeline with the choices of its proof.* Theorem 1 of construct builds a system admissible at k in
h = k + r_k - 1 layers (r_i = least r with r(r+1)/2 >= i; here r_k = R), after stage 1 (node 0). Layer n has stages
i = f_{n-1}+1, ..., n (f_n = number of i >= 1 with i + r_i - 1 <= n, capped at k), each added by Lemma 1 of
`../../quadratic/lower/NOTES.md`: the new stage s gets the row g + m A_O of A, where g and m' are rows of order i-1
realizing the functionals psi_n p_i J and -psi_n p_i (t - x_i), and m = m'(C_O - x_i)^{-1}. In the proof of Theorem 1,
g is a combination of rows of earlier layers (rows of order f_{n-1} at the front, which exist after layer n-1, or rows
psi_{n'} q of layers n' = n-1-u <= n-1), and m' is -r_{i-1}, the row of the previous stage of the same layer, or for
the first stage of the layer a row of order f_{n-1} of earlier layers. *Claim: the row of A of every stage of layer n
is supported on stages of layers < n.* Induction over the stages in the order of construction. A row r of a stage of
layer n' is supported on that stage and on supp(m) for its m. supp(g) lies in layers < n. supp(m) = supp(m') is
{previous stage of layer n} union supp(m_{previous}), or a set of stages of earlier layers; by induction it is a set
of stages of layer n added before s and of earlier layers. m A_O is a combination of rows of A at the stages of
supp(m), which by induction are supported on layers < n (rows of layer-n stages) or on even earlier layers. So
g + m A_O is supported on layers < n. This is a statement about supports, valid over any field.
(b) *Schedule of one part.* Put stage 1 at step 0 and layer n at step n. By (a) this is a schedule in h + 1 = k + R
steps. Layer n has n - f_{n-1} stages. Let i* = f_{n-1}; if i* < k then i* + 1 + r_{i*+1} - 1 > n - 1, so
n - i* <= r_{i*+1} <= r_k = R. If f_{n-1} = k, layer n has n - k <= h - k = R - 1 stages [added from check A]. So every
step has at most R stages. (Checked for R <= 60 by direct count, and by check A for R <= 200: the maximum is exactly R
and f_h = k.)
(c) *Joining.* Theorem 2 of construct joins two systems admissible at e = e' = k into a method of order e+e'+2 = p.
In its proof the joined matrix is block lower triangular, [[A1, 0], [X, A2]] (after the block change of coordinates,
which keeps this form), where A2 is the reflection of the second system (transposed, stages reversed). If stage i of
the second system is at step g2(i) in the schedule (b), then in A2 the reversed stage depends only on stages with
larger g2, so h - g2 is a schedule of A2. Put the first part at its steps 0..h and the second part at steps
h + 1 + (h - g2). This is a schedule of the joined method in 2(h+1) = 2(k + R) = p + 2R - 2 steps, with at most R
stages per step. The final rescaling A -> D A D^{-1} (D diagonal, needs z_s != 0) does not change supports.
(d) *Over Q.* The construction is a sequence of linear solves and divisions whose success conditions (nonvanishing of
determinants and of the z_s) are polynomial inequations in the free parameters (the functional psi and the nodes).
Theorems 1 and 2 of construct state that the nonvanishing of the determinants holds outside a proper algebraic subset;
for the z_s this is the separate proof cited in the status line [corrected, check A: the first version attributed both
to Theorems 1 and 2]. For R <= 10 the computation modulo the prime of `tools.py` exhibits a point where all of them
hold, and checks order p and failure at p+1. The passage from that computation to Q, made precise [added from check A]:
lift the parameters to integers and run the same operations over Q with the same pivot positions. The pivots, the z_s
and the ranks of the front rows are nonzero modulo P, hence nonzero rationals, and all values are P-integral and reduce
to the modular ones. The solves at the first stage of a layer are consistent over Q because the front rows span the
dual of P_f (full rank modulo P implies full rank over Q); the other solves are consistent over Q by the proof of
Theorem 1. So the construction succeeds over Q at that point, Theorems 1-2 give order p over Q, and the supports give
the schedule over Q. Failure at order p+1 and the longest chain transfer from P to Q because a nonzero residue comes
from a nonzero rational. QED

Computed (all [M], one parameter choice each):

| R | k | linear order p | stages | steps = p + 2R - 2 | processors | longest chain (mod P) |
|---|---|---|---|---|---|---|
| 1 | 1 | 4 | 4 | 4 | 1 | 4 |
| 2 | 3 | 8 | 14 | 10 | 2 | 8 |
| 3 | 6 | 14 | 36 | 18 | 3 | 18 |
| 4 | 10 | 22 | 74 | 28 | 4 | 28 |
| 5 | 15 | 32 | 132 | 40 | 5 | 40 |
| 6 | 21 | 44 | 214 | 54 | 6 | 54 |
| 7 | 28 | 58 | 324 | 70 | 7 | 70 |
| 8 | 36 | 74 | 466 | 88 | 8 | 88 |
| 9 | 45 | 92 | 644 | 108 | 9 | 108 |
| 10 | 55 | 112 | 862 | 130 | 10 | 130 |

For R >= 3 the longest dependency chain (computed modulo P, a lower bound for the depth over Q) equals the number of
steps, so these methods have depth exactly p + 2R - 2. Check A's independent program (no project imports, two other
primes) reproduces every entry of the table; its R = 2 method has longest chain 10 rather than 8, because the choices
in the solves differ [added from check A]. For orders not of the form R(R+1)+2 use the next one:
**P_lin(p, p + 4 p^{1/2} + 4) <= p^{1/2} + 1** for all p [P, from Proposition 4 with the least R with R(R+1)+2 >= p,
and a method of linear order p' >= p has linear order p]. Minimality of R gives R(R-1) + 2 < p, so
R < p^{1/2} + 1/2, and the method has R^2 + 3R <= p + 4R - 3 < p + 4p^{1/2} steps on R processors. [corrected, check A:
the first version used R <= p^{1/2}, which is false (p = 15 gives R = 4 > 15^{1/2}; also p = 23, 24, 33, ...); the
bound itself still holds, and check A also verified it for every p <= 10^5.] With the counting bound
(S_lin(p) - 1)/(D - 1) >= about 0.236 p^{3/2}/(p + 4p^{1/2}) this is Theta(p^{1/2}).

**Not covered:** classical (nonlinear) order. The nonlinear constructions built from these systems
(`../../nonlinear/PROOF.md`, FINDINGS 55) add a dense predictor; their depth was not examined. For comparison, the
conjecture P(p) = ceil(p/4) at depth exactly p would give 8, 15, 28 at p = 32, 58, 112, against 5, 7, 10 processors
here with 8, 12, 18 extra steps (linear order only).

## 4. What a lower-bound proof must do

### 4.1 Observation 5 [P for the implication; H for the reading]

Let P_lin(p, D) be the least number of processors for linear order p in D >= p steps; it does not increase with D.
Suppose an argument proves, for all p and all Delta >= 0, P_lin(p, p + Delta) >= f(p - c Delta) with a nondecreasing f
and a constant c (it "loses at most c orders per extra step"). Then with p = R(R+1)+2 and Delta = 2R - 2,
Proposition 4 gives f(p - 2c(R-1)) <= R, so f(m) <= m^{1/2} + O(1). All tools in the project are of this kind with
c <= 1: order <= depth (an extra step allows one more order); the prefix lemma (with D steps, the first m+1 steps are a
weighted tableau of order m + 1 - Delta, `../PREFIX_LEMMA.md`, Lemma 1, with a = D - 1 - m); Lemma 1 here (2k becomes
2k + Delta); the counting bound (only after giving up a constant factor in f, see below); NOTES2 Lemmas 3.1-3.4 (not
rechecked by check A). [corrected, check A: the first version said the counting bound "loses a factor (p-1)/(D-1),
even less". Written as P_lin(p, p+Delta) >= f(p - c Delta) with f(m) = (S(m) - 1)/(m - 1) itself (S(m) ~ a m^{3/2}),
it needs c >= 2 (to first order in Delta/p); with f halved, c = 1 works, since the maximum over 0 <= x <= 1 of
(1+x)(1-x)^{1/2} is about 1.09 < 2. The implication holds for every fixed c, so the conclusion is unchanged.]
**So for linear problems no argument built from these can prove more than O(p^{1/2}).** A linear lower bound, if true,
needs an argument whose conclusion drops from order p to order p^{1/2} when about 2p^{1/2} steps are added. For
classical order the nonlinear conditions might supply it; the small-p numerics of NOTES2 (P(9) = 3 likely, failing already for linear
order 9) suggest that at p = 9 the linear conditions already have this "cliff" (two processors: depth 9 fails, depth 10
succeeds, `../NOTES2.md`, Section 4.2 [N]).

### 4.2 The trade-off inside the joined layer family [P in the model]

Model: systems built by the general layers of `../../quadratic/construct/NOTES.md`, Section 3, one layer per step (as
in Proposition 4), joined by its Theorem 2. In that model a layer n with front f = f_{n-1} has top order tau_n <= n
(tau = f+1 <= n, or tau <= tau' + 1 for a parent layer n' < n, by induction), its stages have orders <= tau_n, and it
supplies v_n - i + 1 <= (number of its stages) functionals of order >= i for f < i <= tau_n. The front reaches e only
when e functionals of order >= e besides f -> f(0) are available (the count of that section). They come from layers
n >= e (tau_n >= e), and before the front reaches e each such layer supplies at most W of them (W = largest layer).
So if the front reaches e at layer N, then (N - e + 1) W >= e. A joined method of order p = e + e' + 2 uses
(N + 1) + (N' + 1) steps, so with Delta = steps - p = (N - e) + (N' - e'): W(Delta + 2) >= W((N - e + 1) + (N' - e' + 1))
>= e + e' = p - 2 (using W(N - e + 1) >= e and the same for e'). The pipeline is near the other end of this trade-off
(W = R, Delta = 2R - 2, W(Delta+2) = 2R^2 ~ 2p). At Delta = 0 the model needs W >= (p-2)/2 in the layer schedule
(Euler-type layers); rescheduling, as for extrapolation methods (McNaughton's wrap), may halve this. [H] This matches
the conjectured slope p/4 at depth exactly p, but it is a property of one construction family. [added from check B: in
the model the front advances only by the count of construct Section 3, with the orders of rows as the construction
assigns them; combinations of rows whose errors cancel at a higher order are outside the model.]

## 5. P(17) >= 3 up to one small case [P, conditional; Lemma Z below checked once, by check B only]

*Claim.* If no tableau end with d_4 = 4 and d_5 = 5 can have steps of widths 1, 2, 2 at its start (the stages of the
first three steps), then P(17) >= 3, already for linear order 17. (The case that remains is the column end of a
33-stage tableau with bA != b(1-C).)

**Lemma Z [P; added from check B, which proved it; checked once].** *If a generalized tableau of order p >= 2 has the
fewest stages and satisfies D(1) (bA = b(1-C)), then at most one stage has a zero column of A.* Proof: let Z be the set
of stages with a zero column. For i in Z, (b u A)_i = 0 for every row b u, so (b w)_i = 0 for every word w that
contains A, and (b C^m)_i = b_i c_i^m. D(1) at stage i reads 0 = (bA)_i = b_i (1 - c_i), so b_i c_i^m = b_i. Hence the
restrictions to Z of the rows b w span at most the line of b restricted to Z, while SP lem:min says that the rows b w
span all rows. So |Z| <= 1. QED (The same argument for columns: in a column-spanning tableau at most one stage has a
zero row, since c_i eta_i = 0 there; this also gives "one stage at step 0" below without merging.)

*Proof of the reduction.* Two processors and 17 steps allow at most 1 + 2*16 = 33 stages, and linear order 17 needs at
least 33 (FINDINGS 166, `../../one_more/order17_32/NOTES.md` [Q], for generalized tableaux). So s = 33, every step
1..16 has exactly 2 stages, step 0 has one stage (more zero-row stages could be merged, giving 32 stages), and the
tableau has the fewest stages, so SP lem:min applies (it is column- and row-minimal, and NOTES2 Lemma 3.3 is not
needed: the realization is the method itself). The two stages of step 16 have zero columns (no stage is at a later
step), so by Lemma Z the tableau does not satisfy D(1): bA != b(1-C). Section 2.1 of the order-17 proof [Q] gives, for
33 stages with bA != b(1-C): n >= 20 + 1 + 12 or 20 + 13 with dim E_8 = 9 + d_8 >= 20, so d_8 = 11 at the column end.
At that end d_5 >= 5 (SP cor:surplus) and d_{k+1} >= d_k + 2 for 5 <= k <= 12 (`../../growth/PROOF.md`, Lemma 2 [Q])
give d_5, d_6, d_7 = 5, 7, 9, and 3 <= d_4 < d_5 (SP lem:growth) gives d_4 in {3, 4}. If d_4 = 3 (then
d_1..d_3 = 0, 1, 2), NOTES2 Lemma 3.4 [Q, checked twice] gives at most three stages on steps 1 and 2 at the column end,
against 2 + 2, a contradiction. So only d_4 = 4, d_5 = 5 at the column end, whose first three steps have widths 1, 2, 2,
remains. QED
[corrected, check B: the first version also treated the case bA = b(1-C), where 33 >= 9 + d_8 + 1 + dim Fhat_8 puts
d_8 = 11 at the column end or at the column end of the reflected tableau (SP lem:reflection), and excluded d_4 = 3 at
the reflected end with NOTES2 Lemma 3.4. But the reflected schedule starts with widths 2, 2, 2 (the original steps 16,
15, 14), so the case d_4 = 4 at that end was not covered by the hypothesis of the claim, and the reduction was
incomplete. Lemma Z closes the gap by excluding D(1) altogether.]
What is known about that case: `../../growth/PROOF.md`, Lemma 1 [Q], gives that F_4 restricts isomorphically to stages
2..5 and F_5 to stages 2..6. With widths 1, 2, 2 this already forces A^2 mu_2 1 = 0 (a column of F_4 that vanishes on
stages 1..5) and that F_4 cap V_2 is 2-dimensional, spanned by two columns determined by their values at stages 4, 5.
The three columns A mu_2 1, C A mu_2 1, A C mu_2 1 lie in it, so they satisfy a linear relation; it has the form
A C mu_2 1 = alpha A mu_2 1 + beta C A mu_2 1 if A mu_2 1 and C A mu_2 1 are independent [corrected, check B: the
condition was missing]. I did not finish this case analysis. The same reduction at p = 16 (s = 30 or 31, cap 31)
and for P >= 4 at p = 57..60 (S lower bound within one stage of 1 + 3(p-1)) would need to know how a non-minimal opening raises the count at those orders; not attempted.

## 6. Files and reproduction

- `profile.py`: level profiles (pivots of E_k and F_k per step, g_k(j)) modulo 2^61-1, and `check_lemmaA`. Run
  `python3 profile.py 16` (midpoint extrapolation, imports `../../checks/literature_a/check_midpoint_extrap.py`). Logs:
  `logs/profile_midpoint_p8.log`, `_p12`, `_p16`.
- `pipeline_layers.py`: Proposition 4 (subclass of `System` in `../../quadratic/construct/tools.py` that restricts the
  solves to the choices of the proof and asserts that no row uses a stage of its own layer). Run
  `python3 pipeline_layers.py 1 3 6 10 15 21 28 36 45 55` (10 s). Log: `logs/pipeline_layers.log`.
- `pipeline_depth.py`: the same with the original `System` (unrestricted solves) and longest-chain levels; it gives the
  same step counts. Not needed for the proposition.
- Methods: none stored (no method of classical order >= 9 was found; the linear-order systems are regenerated in
  seconds and live modulo a prime).

## 7. Open, and a paper to get

- The main question is unchanged: is P(p) (or P_lin(p)) larger than C p^{1/2}? After Section 3 the question for linear
  problems is whether the excess of about 2p^{1/2} steps can be removed with O(p^{1/2}) or o(p) processors. A
  construction at depth exactly p with o(p) processors would refute ceil(p/4) for linear order; a proof would need the
  "cliff" of Section 4.1. The natural first experiment: the layer model of Section 4.2 with McNaughton-type
  rescheduling allowed, and the joined pipelines with the two parts overlapping in steps (in Theorem 2 the second part
  depends on all of the first through X; whether X can be made to depend only on early steps of the first part was not
  examined).
- Whether depth exactly p forces faster growth of d_k (Section 2, extrapolation data).
- The case d_4 = 4, d_5 = 5 of Section 5.
- [added from checks A and B] A second reader for the proof of z_s != 0 in `../../checks/quadratic_construct/CHECK.md`
  (Proposition 4 for R > 10 depends on it), and for Lemma Z (checked once). Whether the range [j, 2k+2-g_k(j)] of the
  first version of Corollary 3a holds (neither proved nor refuted).
- **Paper:** R. D. Skeel and H.-W. Tam, *Limits of parallelism in explicit ODE methods*, Numer. Algorithms 2 (1992)
  337-349, doi:10.1007/BF02139473 (already listed in `../LITERATURE.md` as worth getting). Kiehl credits it with the
  depth bound; it may also discuss processors. A web search on 2026-12-11 found no published lower bound on the number
  of processors.
