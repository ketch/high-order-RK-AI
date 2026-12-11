# Hankel rank profiles of conjugates of the exact flow (effective order, linear problems)

Research agent, 2026-12-11. Task: NEW_APPROACHES.md Section 5, "next experiment". **Checked twice** (2026-12-11):
`../../checks/hankel_a/CHECK.md` (check A: every [P] item and the status of the main conclusion; quotes checked
against the paper) and `../../checks/hankel_b/CHECK.md` (check B: the computations redone with independent code;
it did not check the hand proofs of Section 5, the tangent-space dimensions of `classical_locus.py`, or the quotes).
Both: "holds with corrections". The corrections are applied below and marked "[corrected, check A]",
"[corrected, check B]", "[added from check A]" or "[added from check B]"; the original evidence is kept. Not peer
reviewed.
Everything here concerns the caterpillar trees (linear problems y' = M(t) y), so every lower bound obtained this way
bounds S_eff^lin(p), hence S_eff(p) >= S_eff^lin(p).

**Labels.** [P] proved here (argument given); [X] exact rational computation; [M] exact computation modulo a prime
(2^61-1, repeated with 10^9+7 where stated; check B used 2^31-1 and 998244353); [N] numerical; [Q] quoted
(location given); [H] heuristic or conjecture.

**Notation** (as in `../NOTES.md` Section 1 and `../../strategy_review/NEW_APPROACHES.md`). Words u, v in the letters
A and C = diag(A1); t_w = caterpillar of the column w1 (|t_w| = |w| + 1; words that differ only in the last letter
give the same tree, so columns are indexed by words ending in A). Effective order p: alpha*beta = beta*e through
order p, beta(.) = 0, i.e. alpha = gamma_beta := beta*e*beta^(-1) through order p (product "chi first, then psi").
Hankel block H_{j,k}(gamma) = (gamma(t_{uv})) over rows |u| <= j and distinct columns |v| <= k;
r(j,k) = its rank; the **profile** is the table r(j,k), j + k <= p-1. For a method of effective order p these are
the matrices (b u v 1). H = D(1) subgroup (`../NOTES.md` Section 2); S_n = D(1..n) subgroup (`../subgroup_BD/`), here
imposed on beta through order p-1 (on caterpillars: k beta(t_{C^(k-1) A w}) + beta(t_{C^k w}) = 0).
S_eff^lin(p) = least number of stages for effective order p on linear problems.

## 0. Summary

1. **Coordinates on the orbit [X for p <= 10, Q].** The values gamma(t_w) at the words w starting with C are free
   coordinates on the set {gamma_beta} (restricted to caterpillars); the values at words starting with A are
   polynomial functions of them. This is the caterpillar case of Butcher and Sanz-Serna (1996), Theorem 1.
   [added from check A] It holds for every p [P]: the triangular argument of that theorem restricts verbatim to
   caterpillars (Section 1).
2. **Generic profile [M, two primes]:** full rank, r(j,k) = min(2^(j+1) - 1, 2^k) (k >= 1). Generic beta in H:
   r(j,k) = min(2^j, 2^k), also full rank once the D(1) row relations are used.
3. **Smallest profile [P]:** r(j,k) >= min(j,k) + 1 for every beta (the stability block), with equality for all
   (j,k) at beta = 0. It is not attained at beta = 0 only: at p = 5, 6 a curve of nonzero beta through 0 has the
   classical profile [N]; at p = 7 a search found none (inconclusive) [N]. [added from check B] The curve has a
   closed form, polynomial in theta = beta([.]), with the classical profile through p = 6 for every theta != 0 [X];
   it does not continue to p = 7 except possibly at finitely many theta [X] (other p = 7 branches are not
   excluded). [corrected, check B] At p = 5 the curve is not the whole classical-profile set: it also contains a
   set of local dimension 2 inside H [N], and dimension >= 2 follows from the generic-in-H profile [P given M].
4. **Stored methods [N]:** 2 to 8 distinct profiles per p (Section 3). All (7,7) and (7,8) methods have the
   H-profile except r(3,3) = 7 instead of 8. The methods with the classical-type stage structure ((8,10), (9,12),
   (9,13)) have much smaller ranks than the linear-problem methods.
5. **A bound that uses ranks and triangularity, s >= W(gamma) [P]** (Section 4; [corrected, checks A and B] the
   lemma needs a + a' <= s, which holds automatically for gamma_beta, so no W value changes). W is large for
   generic beta: 9, 16, 18 at p = 7, 8, 9 (9, 10, 17 in H) [M] (random point; [corrected, check A], formerly
   implied [P given M]). So a p-stage method needs a very special beta. But **W = p** at beta = 0 ([X] for
   p = 5..10, check A) and at generic points of the S_{p-5} stratum (dimension 7 at p = 7, 8, 9) [M] (also [X] at
   one exact rational point per p, check A) ([corrected, check A]: formerly "on the whole S_{p-5} stratum"), and
   W <= s holds at all 150 stored methods, with equality at the 30 (7,7) linear methods [N].
6. **Answer to the question of the experiment** [corrected, check A]. **The window bound W cannot prove
   S_eff^lin(p) > p for p = 7, 8, 9 [P given X]**: W(e) = p (beta = 0) [X], and W = p also at generic points of
   the S_{p-5} strata [M] and at one exact rational point of each [X] (indeed W(e) = p for p = 5..10 [X], while
   gamma = e needs more than p stages for p >= 5 by the classical bounds of `writeup/proof/short_proofs.tex`, so W
   is not sharp there). Other uses of ranks and supports, such as the
   growth arguments of Section 5 and lem:growth, lem:end of `short_proofs.tex` (which give the classical bounds and
   are themselves rank-plus-support arguments), are not covered by this statement. (The original item said that
   "rank profiles, alone or combined with the support structure of explicit tableaux" cannot prove the bound; check
   A: that was not shown.) At p = 7 this is consistent with the known (7,7) linear methods.
   A proof of S_eff(p) > p would have to add arguments that a given formal kernel element is not an actual relation
   (the analogue of lem:growth in `writeup/proof/short_proofs.tex`), stratum by stratum [H]. Two pieces of this are
   proved here (Section 5): the generalized growth lemma, and "D(1) and D(2) as tableau identities force
   s >= p + 1". [H] From the count's point of view S_eff^lin(8) = 8 is not excluded; I found nothing that points
   either way.

## 1. The orbit on caterpillars and the paper of Butcher and Sanz-Serna

**Paper read** (`literature/s0168-9274%2896%2900028-1.pdf`): J. C. Butcher, J. M. Sanz-Serna, The number of
conditions for a Runge-Kutta method to have effective order p, Appl. Numer. Math. 22 (1996) 103-111. What is in it:
- [Q, p. 106, Table 1] numbers of conditions: classical o_p, effective e_p = 1, 2, 3, 5, 10, 21, 49, 116, 287, 720
  for p = 1..10. [Q, p. 109, Corollary 1] e_p = u_p + 1 (u_p = number of trees with p vertices), for any B-series
  method, after normalizing d(tau) = 0 (p. 109: d(tau) only shifts the processor by a flow, so it is a free
  normalization). Agrees with `../NOTES.md` Section 1 ("T_p + 1").
- [Q, p. 108, Theorem 1] Split the trees of order n >= 3 into F_n (the root has a leaf child) and S_n (the rest).
  For any choice of the method's values on F_n (all n <= p) and of d(tau), the effective-order equations determine
  the method's values on S_n and the processor d on orders 2..p-1, by a triangular linear system (trees ordered by
  the number of children of the root). This is the elimination used in `../NOTES.md` Theorem 3.
- [Q, p. 109] "For an RK method the e_p conditions on the B-series coefficients lead to as many independent
  equations on the tableau coefficients" (stated, not proved there).
- [Q, pp. 109-110, Section 4] The tall-tree condition is necessary (linear constant-coefficient problems, where
  processing commutes with the method). This is the stability-function argument behind S_eff(p) >= p.
- [Q, pp. 110-111] For symplectic methods with symplectic processors the count is "one more than the number of
  nonsuperfluous free trees with p vertices" (stated, "it is possible to prove", no proof given).
- Nothing on stage numbers, on simplifying assumptions, or on S_eff(p). (This confirms `../NOTES2.md` 3.5.)

**Caterpillar version [X].** For caterpillars, F_n = trees t_w with w starting with C (2^(n-3) of them at order n),
S_n = w starting with A. The map beta -> gamma_beta is triangular by order, and the part of gamma on order n that
depends on beta of order n-1 is linear with a constant matrix (beta(.) = 0, so beta of order n-1 can only meet e).
`free_coords.py`: the square block (beta on the 2^(n-3) caterpillars of order n-1) -> (gamma on the C-leading trees
of order n) has full rank for every n = 3..10 (exact, over Q). Hence the C-leading values of gamma are free
coordinates on the orbit through order p <= 10, and the A-leading values are polynomials in them [P given X].
[added from check A] This holds for every p [P]: the block is -N, with N(t,u) the number of leaves of t whose
removal gives u (Jacobian of `catlib.conjugate` at beta = 0 checked against -N at n = 6 [X]); removing a leaf from a
caterpillar gives a caterpillar, so Butcher and Sanz-Serna's ordering by root degree makes the block triangular
with nonzero diagonal, and their proof restricts verbatim. Exact full rank also for orders 11, 12 [X]; check B
reproduced n = 3..10 modulo two primes [M].
Consequence: the rows u = C u' of every Hankel block are an arbitrary Hankel-structured array; this is why the
generic profile is full rank.

## 2. Generic and smallest profiles

`profiles.py <p> <kind> <n> [seed] [prime]` (random beta modulo the prime; kind = generic, H, S2, S3, ...).
Every run with several samples gave a single profile; repeated with a second prime and another seed for p = 9
(logs `logs/profiles_p9_*`): identical [M].

**Generic** (p = 9 shown; the tables for p = 7, 8 are the upper-left parts, since r(j,k) depends only on gamma
through order j + k + 1):

```
      k=  0   1   2   3   4   5   6   7   8
j=0      1   1   1   1   1   1   1   1   1
j=1      1   2   3   3   3   3   3   3
j=2      1   2   4   7   7   7   7
j=3      1   2   4   8  15  15
j=4      1   2   4   8  16
j=5      1   2   4   8
```
(rows j >= 5 continue 1, 2, 4, 8, ...). This is r(j,k) = min(2^(j+1) - 1, 2^k) for k >= 1: the number of rows or of
distinct columns, whichever is smaller [M].

**Generic in H** (D(1) on beta, equivalently on alpha, `../NOTES.md` Theorem 3): r(j,k) = min(2^j, 2^k) [M] (p = 9
and p = 10 checked). The D(1) row relation b = bA + bC (as a relation of Hankel rows: gamma(uv) = gamma(Auv) +
gamma(Cuv)) leaves the 2^j rows that start with C or are empty.

**Strata S_2, S_3, S_4 at p = 9** [M]: anti-diagonal j + k = 8 ranks (j = 1..7): S2: 2, 3, 5, 9, 8, 4, 2 with
r(4,4) = 9; S3: r(3,3) = 4, r(4,4) = 6; S4: r(3,3) = 4, r(4,4) = 5, r(5,3) = 7 (full tables in the logs). The S_n
impose row relations only, so the short-row blocks become classical while long-row blocks stay large.

**Smallest profile [P].** For every beta, r(j,k) >= min(j,k) + 1: rows b A^i and columns A^m 1, i, m <= q = min(j,k),
give the block (gamma(t_{A^(i+m)})) = (1/(i+m+1)!) (the tall-tree values are invariant under conjugation:
Butcher and Sanz-Serna, Section 4 [Q]; `../../connections/NOTES.md` Prop. 2), and this (q+1) x (q+1) matrix is
nonsingular (exact check for q <= 9 [X], enough for p <= 19). [added from check A] It is nonsingular for every q
[P]: 1/(i+m+1)! = <(1-t)^i/i!, t^m/m!> with <f,g> = int_0^1 f g, so the block is the Gram matrix of two bases of
the polynomials of degree <= q under a positive definite inner product (the fact used in lem:sep); exact check
q <= 20 [X]. So the bound holds for every p. At beta = 0, gamma = e and r(j,k) = min(j,k) + 1
(`test_catlib.py`, exact). So the smallest profile is the classical one. [added from check A] The upper bound
r(j,k) <= min(j,k) + 1 at beta = 0 is [P]: e(t_{uv}) = <P_u, Q_v> with deg P_u <= |u|, deg Q_v <= |v|; whole
classical profile rechecked for p = 5..10 by row and column polynomials [X].

Where is it attained? `classical_locus.py` [X]: the Zariski tangent space at beta = 0 of the locus
{all r(j,k) = min(j,k)+1} has dimension 4, 5, 7 at p = 5, 6, 7 (31 unknowns, 212 conditions, rank 24 at p = 7).
`classical_curve.py` [N] (Schur complements of the stability block set to zero, plus |beta| = eps, scipy
least_squares): at p = 5 and 6 every start converged to a nonzero beta with the classical profile (residual 1e-15,
|beta| = 0.05; local dimension 1, i.e. a curve, from the Jacobian's single small singular value 3e-10, 7e-10);
the beta found has beta([.]) = 0.049 and gamma differs from e from order 3 on (by 0.1). At p = 7, 24 starts at
eps = 0.02 and 0.05 stalled at residuals 9e-6 and 1e-4 (growing like eps^2.6), so no such beta was found; this does
not show that none exists. Log `logs/classical_curve.log`.

[added from check B] **Closed form of the curve [X]** (`../../checks/hankel_b/curve_theta.py`, `curve_exact.py`,
`curve_rank_exact.py`). Check B reproduced the curve numerically (residual 1e-151 at 150 digits; rank gap: kept
singular values >= 0.005, dropped <= 1e-101 of the largest; local dimension 1 [N]), then fixed
theta := beta([.]) instead of the norm and recognized the solutions as rationals. With theta free:
beta([.]) = theta; beta = 0 on order 3; on order 4, on the trees of the words AAA, ACA, CAA, CCA
([[[.]]], [[.,.]], [., [.]], [., ., .]): (-theta/120 + theta^2/2, -theta/60 - theta^2, -theta/40 - theta^2/2,
-theta/20 - 3 theta^2); beta = 0 on order 5. All 10 (p = 5) and 46 (p = 6) Schur-complement equations vanish
identically in theta, and gamma([.,.]) - 1/3 = -2 theta, so for every theta != 0 this beta is nonzero,
gamma_beta != e, and gamma_beta has the classical profile through p = 6 [X] (direct exact ranks at theta = 1/20
and -3/7 agree).
**It does not continue to p = 7 for generic theta [X, for this branch]:** keeping the curve on orders <= 5 (near
the curve the p = 6 solution is isolated for fixed theta [N]) and taking the 16 values of beta on order 6 as
unknowns, the 56 equations of degree <= 1 among the p = 7 conditions are inconsistent over Q(theta) (ranks 16 and
17 for A and [A|b] at theta = 1/20, 3/7, -2/11). So the curve does not continue to p = 7 except possibly at finitely
many theta (theta = 0 is one; the finite set was not computed). Other p = 7 branches are not excluded.

[corrected, check B] **At p = 5 the classical-profile set is more than a curve.** Besides the curve, 7 of 10 random
starts of check B converged to nonzero beta in H (beta([.]) = 0, beta(t_{Aw}) = -beta(t_{Cw})), where the Jacobian
of the rank conditions has two singular values below 1e-101 (the others >= 2): local dimension 2 [N, assuming
smoothness there]. Reason [P given the M profile]: in H at p = 5 the only block whose generic rank exceeds the
classical one is (2,2) (4 against 3), so the classical locus in H is one determinant condition on a 3-dimensional
space through 0, of dimension >= 2. At p = 6 none of 10 starts found such points in H (8 found the curve, 2 stalled
at residual 2.5e-3) [N; not a proof that there are none].

## 3. Profiles of the stored methods [N]

`stored.py <p> <files>` computes (b u v 1) from each tableau (mpmath, 60 digits; rank threshold 1e-35 relative;
in all 150 files the largest ratio sigma_(r+1)/sigma_r over all blocks is below 6e-53, and the smallest retained
singular value is at least 7e-10 times the largest entry of its block) and, as a positive control
of `catlib.conjugate`, recomputes gamma from the beta lines of the file: max |alpha - gamma| over caterpillars of
order <= p is at most 6e-58 in all 150 files. Logs `logs/stored_p{6,7,8,9}.log`. Profiles (only the entries that
differ from the generic-in-H profile min(2^j, 2^k) are listed). [added from check B] Check B recomputed all 150
files with its own code (80 digits; largest dropped singular value 6.9e-78, smallest kept 2.2e-10, relative to
the largest entry of the block; conjugation control within 2.3e-78) and found the same classes, apart from the two
corrections marked in the table:

| (p, s) files | number | differs from H-generic at |
|---|---|---|
| (6,6) files 1, 2, 6, 8 (D(1)) | 4 | none |
| (6,6) files 3, 4, 5, 7 (not D(1)) | 4 | r(1,k) = 3, r(2,3) = 6 (generic: 7) |
| (7,7) linear, all 30 | 30 | r(3,3) = 7 (H: 8) |
| (7,8), all 3 | 3 | r(3,3) = 7 (H: 8) |
| (8,9) linear | 13 / 13 / 10 [corrected, check B: 36 files; formerly 13 / 14 / 10, a typo, since `logs/stored_p8.log` gives 13 / 13 / 10] | r(3,3), r(3,4), r(4,3) = (7,7,8) / (7,8,7) / (8,8,8) |
| (8,10), all 5 | 5 | r(j,2) = 3 (j >= 2), r(j,3) = 4 (j >= 2), r(3,4) = 6 |
| (8,11) | 1 + 1 | `p8s11C_14`: as the second (8,9) group (7,8,7); `p8s11C_10`: r(j,2) = 3, r(3,3) = r(4,3) = 5, r(3,4) = 8 |
| (9,11) linear | 1 | r(3,3..5) = 7, r(4,3) = 7, r(4,4) = 11, r(5,3) = 7 [corrected, check B: r(5,3) was omitted] |
| (9,12) linear | 7 / 4 / 5 / 1 | r(4,4) = 12 and r(3,3) = 7 in all; (r(3,4), r(3,5), r(4,3)) = (7,7,8) / (8,8,7) / (7,7,7) / (7,7,7) with r(2,2) = 3 in the last file (`r2`); r(5,3) = 7 in the 4 + 5 + 1 files with r(4,3) = 7 [corrected, check B: omitted before] |
| (9,12), (9,13) all trees | 30 / 11 / 7 | r(2,2) = 3, r(3,3) = 4, r(3,4) = r(4,4) = 6, r(3,5) = 8 or 7, (r(2,3) = 3 in 7 files) |

Observations. (a) The (7,8) methods have r(3,3) = 7 although 8 stages would allow 8, and a random explicit D(1)
tableau with 8 stages has r(3,3) = 8 [X, scratch test]; so this rank drop is a property of the methods found, not of
D(1) or of the size. I do not know its cause. (b) The (8,10) and (9,12) methods (D(1), C(2), C(3) on the later
stages, `../NOTES.md` Section 4) are close to the classical profile; the linear-problem methods are close to the
generic-in-H profile.

## 4. A lower bound from ranks and triangularity: s >= W(gamma)

**Lemma W [P].** Let (A, b) be explicit with s stages, c = A1, and suppose b u v 1 = gamma(t_{uv}) whenever
|u| + |v| <= p - 1. For integers a, a' >= 0 **with a + a' <= s** [corrected, checks A and B] let R_a(j) = rows b u
with |u| <= j and #A(u) >= a, and X_{a'}(k) = columns
v 1 with |v| <= k and #A(v) >= a' (v written with last letter A; for a' >= 1 only nonempty v; for a' = 0 all v,
including 1). Let r_{a,a'}(j,k) be the rank of the Hankel block R_a(j) x X_{a'}(k). Then for j + k, j1 + k, j + k1
all <= p - 1:

    s >= W := a + a' + r_{a,a'}(j1, k) + r_{a,a'}(j, k1) - r_{a,a'}(j, k).

[corrected, checks A and B] The condition a + a' <= s was missing; the lemma was stated for all a, a' >= 0. It is
false without it: if a + a' > s, all blocks vanish and the formula gives W >= a + a' > s. Counterexample [X, check
A]: s = 1, A = (0), b = (1), p = 4 realizes its own gamma, and (a, a', j, k, j1, k1) = (0, 3, 0, 3, 0, 3) gives
W = 3 > 1; among 400 random tableaux, the 186 with W > s all had a + a' > s at the maximizer, and with the condition
added there were no violations in 300 more (check A, part E2) [X/M]. Check B's form of the fix: require a <= j and
a' <= k. For gamma with the tall-tree values 1/(n+1)! (in particular gamma_beta) this implies a + a' <= s - 1,
because the block then contains b A^(a+a') 1 = gamma(t_{A^(a+a')}) = 1/(a+a'+1)! != 0, while b A^m 1 = 0 for
m >= s. `tri_bound.window_bound` imposes a <= j and a' <= k, so **no W value in these notes changes**. (j1 >= j and
k1 >= k are not needed for the proof, check A.)

*Proof.* Each letter A moves the last nonzero entry of a row b u up by at least one, and C keeps it, so rows in
R_a(.) vanish on stages s-a+1..s. The column A1 = c vanishes at stage 1 (c_1 = 0); each further A moves the first
nonzero entry down by at least one, and C keeps it; so columns in X_{a'}(.) with a' >= 1 vanish on stages 1..a'.
Hence every pairing of a row of R_a with a column of X_{a'} is a sum over the window of w = s - a - a' stages
a'+1..s-a, and we may restrict rows and columns to the window. In K^w, let X = span of the restricted columns
X_{a'}(k) and Y = span of the restricted rows R_a(j). Then dim X >= r(j1, k) and dim Y >= r(j, k1) (the pairing of
X with the rows R_a(j1) factors through X, and similarly for Y), and the rows of Y that annihilate X form a space of
dimension dim Y - r(j,k) inside the annihilator of X, of dimension w - dim X. So w >= dim X + dim Y - r(j,k). QED.

With a = a' = 0 this is the pure Hankel count s >= r(p-1-l, l) + r(k, p-1-k) - r(k, l); with j1 = j, k1 = k it is
s >= a + a' + r_{a,a'}(j,k). W(gamma) below is the maximum over all admissible (a, a', j, k, j1, k1)
(`tri_bound.window_bound`, run by `wb_run.py <p> <kind> <n> [seed]`; admissible: a <= j, a' <= k, j1 >= j, k1 >= k,
and j + k, j1 + k, j + k1 <= p - 1 [corrected, check A and B: stated explicitly]). It needs no minimality and holds
for every explicit tableau that realizes gamma on caterpillars through order p, so s >= W(gamma_beta) for every
method of effective order p with conjugating character beta (for linear problems; a fortiori for all trees).
[added from check A] W(gamma_beta) >= p for every beta [P]: the tuple (0, p-1, 0, p-1, 0, p-1) gives (p - 1) + 1,
the stability bound.

**Positive control [N].** `stored_wb.py`: W <= s at all 150 stored methods (log `logs/stored_wb.log`); W = s at
all (6,6), (7,7), (7,8), (8,9) methods and at the (9,11) method; W = 8 at the (8,10) methods, 9 and 10 at the two
(8,11) methods; W = 10 (34 files) or 12 (17 files) at the (9,12) methods, 10 or 11 at (9,13).

**Values on strata [M]** (2 samples each, seeds 1 and 5, identical; log `logs/window_bound_strata.log`; dim =
dimension of the beta space through order p - 1):

| stratum of beta | p = 7: dim, W | p = 8: dim, W | p = 9: dim, W |
|---|---|---|---|
| generic | 31, 9 | 63, 16 | 127, 18 |
| H (D(1)) | 15, 9 | 31, 10 | 63, 17 |
| S_2 | 7, **7** | 15, 10 | 31, 11 |
| S_3 | 3, 7 | 7, **8** | 15, 11 |
| S_4 | 1, 7 | 3, 8 | 7, **9** |
| S_5 | 0, 7 | 1, 8 | 3, 9 |
| beta = 0 | 7 | 8 | 9 |

[added from checks A and B] Reproduced: check A with the prime 10^9+7 and another seed (p = 7: generic/H/S_2
9/9/7; p = 8: H/S_2/S_3 10/10/8; p = 9: S_4 9) [M]; check B with independent code and the primes 2^31-1 and
998244353, the whole table [M], plus p = 10: generic 32, H 19 [M]. Check A: W(e) = p exactly for p = 5..10, and
W = p at one exact rational point of S_{p-5} for p = 7, 8, 9 (stratum dimensions 7, 7, 7 as nullspaces over Q) [X]
(`../../checks/hankel_a/exact_stratum_W.py`).

So for generic beta (also generic in H) a method of effective order p needs at least 9, 16, 18 stages (10 and 17
in H at p = 8, 9) [M] (random point) ([corrected, check A]: formerly [P given M]; one random point modulo a prime
gives the generic ranks only with high probability, and since W contains -r(j,k), specialization can move W either
way). Every method with fewer stages has its beta in the proper subvariety {W(gamma_beta)
<= s}; at p = 7 with s = 7, the stored methods sit in H with r(3,3) = 7. But W = p at generic points of the
S_{p-5} strata (dimension 7 for p = 7, 8, 9) [M], at one exact point of each [X], and at beta = 0 [X]
([corrected, check A]: formerly "on the S_{p-5} strata"; W can be larger at special points).

## 5. What a proof of S_eff(p) > p would need

**The window bound is exhausted [P given X]** ([corrected, check A]: formerly "The rank side is exhausted [P, M]",
which claimed more than was shown). Every bound of the form of Lemma W is at most W(gamma_beta), and W = p at
beta = 0 [X] and at generic points of positive-dimensional strata of beta (Section 4 table) [M; X at one point
each], for p = 7, 8, 9. This does not cover other uses of ranks and supports. The classical stage bounds
(6, 7, 9, ... at p = 5, 6, 7) come from arguments that a residual column such as A c - c^2/2 is a nonzero vector
(lem:growth, lem:sep and lem:end of `writeup/proof/short_proofs.tex`: nonvanishing at stage 2 and at the last
stage), i.e. that a formal kernel element of a Hankel block is not an actual linear relation among the stage
vectors; these are also rank-plus-support arguments, and they act exactly where the ranks are small.

**Generalized growth lemma [P].** Take a generalized tableau (A, C, eta, b) with the fewest stages among those
that realize gamma on caterpillar words of length <= p-1 (lem:min of `short_proofs.tex`; its reduction preserves
all b w eta, so it applies here). Let E_l = span{w eta : |w| <= l} and F'_l = {x in E_l : b u x = 0 for all
|u| <= p-1-l} (the image of the formal kernel of H_{p-1-l, l}). Then F'_l is contained in F'_(l+1), A F'_l and
C F'_l lie in F'_(l+1), and dim E_l = r(p-1-l, l) + dim F'_l. If F'_j = F'_(j+1) =: U for some j <= p-2, then U is
invariant under A and C and annihilated by b, hence by every row b w, so U = 0 by minimality. Hence: once F'_j is
nonzero, dim F'_l >= l - j + 1 for j <= l <= p-1. (In the classical case F'_2 is nonzero because A c - c^2/2 is.)
The count then reads s >= r(p-1-l, l) + dim F'_l + r(k, p-1-k) + dim F^_k - r(k, l) (rows analogous).
Certifying that F'_j is nonzero needs stage information: in a minimal generalized tableau c_2 and eta_2 are
nonzero (otherwise the columns restricted to stages 1, 2 span at most one dimension), an actual relation
sum_v lambda_v v eta = 0 has lambda_empty = 0 at stage 1 and sum_m lambda_(C^(m-1) A) c_2^m = 0 at stage 2; so if the
polynomials sum_m lambda_(C^(m-1)A) z^m over the formal kernel have no common nonzero root, F'_j is nonzero. I did
not turn this into a program; that is the natural next step (Section 6).

**An exclusion for the D(2) strata [P].** If an explicit tableau satisfies D(1) and D(2) as tableau identities
(sum_i b_i c_i^(k-1) a_ij = b_j (1 - c_j^k)/k, k = 1, 2), then b_s a_(s,s-1) = 0, so the stability polynomial has
degree < s and the effective order is at most s - 1. *Proof:* column s of D(1) gives b_s (1 - c_s) = 0; if b_s = 0 we
are done, else c_s = 1. Column s-1 of D(1) and D(2) gives b_s a_(s,s-1) = b_(s-1)(1 - c_(s-1)) =
b_(s-1)(1 - c_(s-1)^2)/2, so b_(s-1)(1 - c_(s-1))^2 = 0, hence b_s a_(s,s-1) = 0. QED.
For a method with s = p whose alpha lies in S_2 through order p (equivalently beta in S_2 through order p-1,
`../subgroup_BD/` Theorem 5), the D(2) row b C A - b(I - C^2)/2 annihilates the caterpillar columns of length
<= p-3; if these span K^p, D(2) holds as a tableau identity and s = p is impossible. [H] So the S_{p-5} strata of
the table above are probably excluded at s = p when p >= 7 (S_{p-5} is contained in S_2 [corrected, check A];
formerly "S_{p-5} contains S_2": the S_n are cut out by D(1..n), so they decrease with n), but I have not proved the
spanning condition there.
[added from check A] Check A verified both hand proofs of this section line by line [P]: the growth lemma also on
200 random tableaux (1,110 (tableau, l) cases; a non-minimal tableau stalls, so minimality is needed) [M], and the
D(1)/D(2) exclusion by an explicit radical-membership certificate for s = 3, 4, 5 [X]. The count with dim F'_l needs
k + l <= p - 1 (implicit above). Check B did not check this section.

## 6. Open, and suggested next steps [H]

1. Program the certification of Section 5 (formal kernels of all blocks, stage-1/stage-2 and last-stage
   conditions for actual relations, growth) as a bound G(gamma) >= W(gamma), check G <= s at the stored methods,
   check G at beta = 0 against the classical count (6, 7, 9, 10, 12 at p = 5..9), and then evaluate G on the
   strata where W <= p. If G > p on all of them at p = 8, the remaining question is whether the strata list is
   complete, which is a finite-dimensional algebraic question about {beta : W(gamma_beta) <= 8}.
2. Decide whether the curve with the classical profile (p = 5, 6) continues to p = 7 (exact or higher-precision
   computation), and what it is (it has beta([.]) != 0 and beta = 0 at odd orders in the solution found).
   [added from check B] Partly answered: closed form, and no continuation to p = 7 except possibly at finitely many
   theta (Section 2). Open: that finite set, other p = 7 branches, the 2-dimensional part in H at p = 5, and
   whether it has an analogue at p = 6.
3. Explain the rank drop r(3,3) = 7 at the (7,8) methods.
4. Direct test of S_eff^lin(8) = 8 restricted to the loci W <= 8 (S_3 stratum, H with the rank drops that W forces):
   a small least-squares search with beta in the stratum (unknowns: 36 tableau entries plus 7 stratum parameters).

## 7. Files and how to reproduce

All in this folder; Python 3 with mpmath, numpy, scipy; each run takes seconds on the laptop.
- `catlib.py`: caterpillars, cuts, product, inverse, conjugate, Hankel blocks, ranks (modular, rational).
- `test_catlib.py`: tests (product = `../trees.py` on caterpillars through order 7; e*e = e_2; inverse; classical
  profile through p = 8; Butcher's 1969 method: conjugate(beta) = alpha through order 5). All pass.
- `free_coords.py 10`: Section 1. `profiles.py`: Section 2. `classical_locus.py <p>`, `classical_curve.py`: Section 2.
- `stored.py`, `stored_wb.py`: Sections 3, 4 (positive controls). `tri_bound.py`, `wb_run.py`: Section 4.
- `logs/`: outputs quoted above. `classical_curve_best_p*.npy`: last points of the curve search (regenerated by
  `classical_curve.py`; binary, not for committing).
- [added from checks A and B] Checks: `../../checks/hankel_a/` (`check_hankel.py all`, `exact_stratum_W.py`) and
  `../../checks/hankel_b/` (independent code; the closed form of the curve and the p = 7 test are there).
No workstation jobs were run.
