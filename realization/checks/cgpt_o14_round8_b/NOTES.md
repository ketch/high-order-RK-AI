# Notes: check B of ChatGPT's round 8, ordinary II-beta / II-beta (order 14, 24 stages)

Checker B (independent recomputation), 2026-12-13. Verdicts: `CHECK.md`. This file: method, results with labels,
reproduction, what is open.

Input read (not run, not imported): `cgpt/order14-24/bb/round8/README.md` and `checks.log` (for the curve digest and
ChatGPT's tree strings, used only for comparison after our own computations). Our code: `code/`; logs: `logs/`.
Our round-5/6/7 checker code reused unchanged: `core.jl` (pairing, six-moment inverse, local identity, reflected
plane, tau), `iib7.jl`, `iibtest.jl`, `dual.jl`, `ps.jl` (Laurent series with precision tracking), copied from
`realization/checks/cgpt_o14_round7_b/code/`.

Notation. k opening parameter, X opening node, D double node, T simple node, c scale, s, beta the local constants,
n_1..n_6 the opening moments (our normalization: the II-beta opening formula of `iib7.jl` made primitive),
tau = det(tr(LS) I - tr(S) L) the reflected trace (core.jl). q = 6k^2 - 15k + 10. For a branch with parameter t,
e is the ramification (order of k - k*, or of 1/k at infinity), and vD, vT, vc, vtau are orders in t.
C(k, X) is the moving plane curve. A leaf string like `1/1d2m10 1/2d2m1` lists the Newton-polygon steps of our
Puiseux tree: slope n/e, absolute degree of the field after the step, multiplicity of the edge root (the same
format as ChatGPT's log, without its root values).

## 1. The moving plane curve, recomputed (own equations)

`code/setup.jl` (log `logs/setup_report.log`) [X]: from the opening moments and the recurrence rows 1-6 (our
round-7 derivation, `d2_derive.py`), rows 4-6 solved for (T, s, beta) by Cramer (cofactors t, sg, bb, u; common
content k^5 X^5 removed), E = u rho_3 (cubic in D; content k X delta/6 removed, bidegree (9, 7) in (k, X)),
P = u rho_2 (degree 6 in c, 3 in D), Q = u rho_1 (degree 7 in c, 3 in D; this differs from ChatGPT's degree-6-in-D
row, since we keep theta(c) in row 1). Check: theta = sum A_j c^j n_j with A = (54, -675, 3300, -7425, 7722, -3003).

H'(k, X) = Res_D(E, Res_c(P, Q)) has bidegree at most (780, 702). `code/explore2.jl` (log `logs/explore2.log`) [M]:
at k = 12345 modulo 2147483587, H'(k0, X) has degree 702 and factors as X^58 delta^38 L25^13 L3^3 L11 L22 times a
part of degree 324, where each extraneous factor is identified by the guard resultant it divides (L25: all four
cofactors vanish; L3: the factor of n_6; L11: E(D = 0); L22: Res_D(E, t)). `code/forced.jl`, `forced_write.jl`
(log `logs/forced_write.log`) [X]: these bivariate factors over Q, with total degrees 25, 3, 11, 22 (the same total
degrees as the forced factors of the first-pivot proof; our multiplicities differ because our Q differs).

C' = H' / (X^58 delta^38 L25^13 L3^3 L11 L22 k^58) has bidegree at most (324, 420). `code/crtprime.jl` computes C'
modulo 120 primes below 2^31 on a 427 x 330 grid (Res_c by a Euclidean chain in F_p[D]/E, norm to F_p, interpolation
with 5 and 6 held-out checks in X and k, all passed) [M]; `code/crtcombine.jl` (log `logs/crtcombine.log`) combines
them by CRT (3,720-bit modulus; symmetric reconstruction stable over the last 10 primes; largest coefficient 1,361
bits; content 228 bits; primitive part 1,133 bits, 112,820 nonzero coefficients, degrees exactly 324 in X and 420 in
k).

**[X] Our primitive C is identical to ChatGPT's curve:** the SHA-256 of our coefficients written in ChatGPT's file
layout (rows X^0..X^324, each k^0..k^420, signed decimal) is 46ae311d...28643, the digest in ChatGPT's `checks.log`.
Two independent computations from different elimination formulas give the same 112,820 integers. (Our own
correctness argument for the CRT: the coefficient bound 2^3397 from |E|_1^39 |P|_1^21 |Q|_1^18 and the bidegree
factor 2^744, given that the division by the extraneous factors is exact; the modulus exceeds 2^3398. The exact
division over Q is checked only modulo the primes [M]; the digest match makes the point moot.)

## 2. Branches over the base points (exact Newton-Puiseux on C)

`code/puiseux.jl` (tree), `code/exactfib.jl` (driver), `code/branchseries.jl` (series and tau).

Tree [X]. For base k* in {0, 1, 2} the local table is the exact Taylor shift C(k* + kappa, X* + xi); at infinity
kappa = 1/k (reversal); at q the base field is K0 = Q(a), 6a^2 - 15a + 10 = 0, and the table is the exact Taylor
expansion over K0. Multiple points X* of the fibre: factorization of C(k*, X) over Q (FLINT), at q the norm to Q
and exact division by (X - a). At each node the lower Newton polygon from (0, v_0) to (m, 0) is followed; edge
polynomials are factored over the current number field by the norm (Trager) method; the substitution
t = z^(-j) v^e, W = z^((1-jn)/e) v^n (1 + W1), jn = 1 mod e, adjoins only the edge root (proof of primitivity as in
ChatGPT's README, which we rederived: the e choices of v differ by e-th roots of unity, and the leading quotient
W^e/t^n = z recovers z). The precision of a child is min(eS - M, cap); columns that cannot contribute below the new
precision are dropped (their weight e v_b + n b - M is at least the new precision). A node with m = 1 is a smooth
branch (formal implicit function theorem). Sheet bookkeeping: sum over leaves of e times the number of geometric
branches equals the multiplicity of X* in every tree run (logged as "sheets accounted"). Nodes whose field degree
exceeds a cap (8 or 12) were not expanded ("pruned"; their sheets are counted but their branches are not computed).

Series [X]. Along each leaf: W by Newton on the leaf polynomial, then k(t), X(t) by back substitution (exact
monomials and series over the leaf field L). Source point by our own formulas: the cubic E(D) by interpolation of
u rho_3 at D = 0..3 (Laurent series), its roots in L((t)) by a recursive Newton polygon (simple edge roots by
Newton, multiple ones by Taylor shift and recursion); (T, s, beta) from rows 4-6; theta from row 2; the scale
polynomials P(c), Q(c); c = a root of P in L((t)) with Q(c) = 0 to a precision at least 6 above the scale of the
terms of Q. Exactly one (D, c) passes for every leaf reported below. Then the local-identity residual E (all eight
coefficients zero to their precision) and tau with least-valuation complete pivoting for the kernel (same
definitions as `core.jl`; plane membership checked to precision). The order of tau is reported only when its
leading coefficient is visible (nonzero element of L); otherwise the precision is raised (20, 40, 80, ...).

Numerical cross-check [N] (`numcheck` in `branchseries.jl`): the exact series is evaluated at t = 10^-3 and 10^-4
under one complex embedding of L, X is corrected by Newton on the exact C(k, X), and (D, c, tau) are recovered by an
independent numerical route (numerical roots of the cubic and of P, common-root test with Q), at 1,500 bits;
orders = slopes of log10|.| per decade.

RESULTS: see the tables in section 3 (filled in from `logs/`).

## 3. Results per base point

All rows below are from our exact series [X] (field arithmetic over Q or the branch's number field, Laurent series
with tracked precision; tau's leading coefficient visible, i.e. a nonzero element of the field, at the stated
order). "Leaf" is our Puiseux tree string. Branches = number of geometric branches per base point (per root of q).
[N] marks rows also confirmed by the numerical cross-check (slopes within 0.07 of the integers). Logs (in `logs/ws/`): `s_2.log`,
`s_1.log`, `s_1_hi.log`, `s_inf.log`, `f_inf.log`, `s_0.log`, `s_q.log`, `f_q.log`, `x_q.log`.

| Base | X* | Our leaf | e | (vD,vT,vc) | Branches | vtau | Contribution | ChatGPT row | Verdict |
|---|---|---|---:|---|---:|---:|---:|---|---|
| 2 | 0 | 5/3d1m1 | 3 | (3,5,-3) | 1 | 4 | 4 | X->0, e 3 | agrees |
| 2 | 0 | 3/2d2m1 | 2 | (3,2,-2) | 2 | 2 | 4 | X->0, e 2 | agrees [N] |
| 2 | 4 | 1/1d1m3 1/3d1m1 | 3 | (0,4,-1) | 1 | 1 | 1 | X->4 | agrees |
| 1 | inf (X^-1 order 2) | 2/1d1m2 1/1d2m1 | 1 | (0,0,2) | 2 | 4 | 8 | X(k-1)^2 -> 1/2 | agrees [N] |
| 1 | 1 | 1/1d2m10 1/1d2m10 1/2d2m1 | 2 | (-3,0,3) | 2 | 6 | 12 | X->1, e 2 | agrees |
| 1 | 1 | 1/1d2m10 1/1d2m10 1/2d2m2 1/1d2m2 1/1d2m2 1/2d2m1 | 4 | (0,0,6) | 2 | 22 | 44 | X->1, e 4 | agrees (relative precision 160) |
| 1 | 1 | 1/1d2m4 1/1d4m2 1/1d8m1 (first) | 1 | (0,0,1) | 8 | 3 | 24 | X->1, tau 3 | agrees |
| 1 | 1 | 1/1d4m2 1/1d4m2 1/1d4m2 1/1d8m1 | 1 | (0,0,1) | 8 | 2 | 16 | X->1, tau 2 | agrees |
| inf | inf (X/k -> 3/2) | 1/1d1m78 1/1d1m42 1/1d4m6 1/3d8m1 | 3 | (0,0,1) | 8 | 2 | 16 | X/k->3/2, e 3 | agrees |
| inf | inf (X/k -> 3/2) | 1/1d1m78 1/1d6m6 1/6d6m1 | 6 | (0,0,1) | 6 | 2 | 12 | X/k->3/2, e 6 | agrees |
| inf | 1 | 1/2d1m2 1/1d2m1 | 2 | (0,0,2) | 2 | 4 | 8 | X->1 | agrees [N] |
| 0 | 0 (X/k -> 2) | 1/1d1m42 1/1d6m6 1/6d6m1 | 6 | (6,6,-5) | 6 | 2 | 12 | X/k->2 | agrees |
| 0 | 0 (quadratic X/k) | 1/1d2m6 2/3d4m1 | 3 | (0,3,-2) | 4 | 2 | 8 | quadratic X/k | agrees [N] |
| 0 | 5/4 | 1/1d1m42 2/3d2m1 | 3 | (3,2,-2) | 2 | 2 | 4 | X->5/4, e 3 | agrees |
| 0 | 5/4 | 1/1d1m42 3/5d1m1 | 5 | (3,5,-3) | 1 | 4 | 4 | X->5/4, e 5 | agrees |
| 0 | 5/4 | 1/1d1m24 1/1d4m6 1/2d12m1 (first) | 2 | (2,2,-1) | 12 | 2 | 24 | (X-5/4)/k, one of the two | agrees |
| 0 | 5/4 | 1/1d1m24 1/1d4m6 1/2d12m1 (second) | 2 | (2,2,-1) | 12 | 2 | 24 | the other | agrees |
| 0 | 0 (degree-16 X/k) | node 1/1d16m6 (96 sheets), not expanded | - | - | (32) | - | (64) | degree-16 X/k | **not computed** |
| q | k (X -> k) | 1/2d2m2 1/1d4m1 (first) | 2 | (0,0,2) | 2 | 4 | 8 | h 16, tau 4 | agrees (det H order 16) |
| q | k | 1/2d2m2 1/1d4m1 (second) | 2 | (0,0,2) | 2 | 5 | 10 | h 17, tau 5 | agrees (det H order 17) |
| q | k | 1/2d2m2 1/1d4m1 (third) | 2 | (0,0,2) | 2 | 6 | 12 | h 15, tau 6 | agrees (det H order 15) |
| q | k | 1/2d6m1 | 2 | (0,0,2) | 3 | 4 | 12 | h 16, 3 branches | agrees (det H order 16) |

Our tree strings coincide with the strings in ChatGPT's `checks.log` for every computed group (ours lack the root
values in parentheses; at X* = infinity at k = 1 our first slope is 2/1 in 1/X where ChatGPT writes -2/1 in X).
The leaf fields and branch counts agree as well. Our det H orders coincide with ChatGPT's h column at q; elsewhere
they differ (different normalization of the kernel; h is basis dependent, as the README says), which does not
affect tau.

Totals [X arithmetic on our rows]: k = 2: 9; k = 1: 104; k = infinity: 36; q: 8 + 10 + 12 + 12 = 42 per root (84);
k = 0: 12 + 8 + 4 + 4 + 24 + 24 = 76 computed, plus ChatGPT's 64 not computed (140 claimed). Computed independently:
9 + 104 + 36 + 76 + 84 = 309 of the 373; the remaining 64 (the 32 branches at k = 0 over the degree-16 factor) rest on
ChatGPT's separate origin computation [Q], which we did not redo. Our tree only confirms that this node carries
96 = 16 x 6 sheets, consistent with 32 branches of ramification 3.

Every other branch we computed over these base points with c a zero or a pole has tau of order <= 0 (so it adds
nothing to the zero divisor); e.g. at k = 1 the second leaf 1/1d2m4 1/1d4m2 1/1d8m1 has vc = 1, vtau = 0 (the eight
branches with v(b) = 10 the README mentions), at k = 2 all leaves through X = 4 except the e = 3 one have vc = -1 and
vtau = 0, at infinity 2/3d1m1 (vc = -1, vtau = -6) and the X -> infinity leaf 1/1d1m78 1/1d1m42 1/1d1m18 1/1d1m6
2/3d2m1 (vc = 2, vtau = -2). Leaves with large residue fields were not expanded ("pruned" in the logs: at k = 1 the
point X = 0 (54 sheets) and two nodes over X = 1 (32 + 16 sheets); at infinity two nodes (17 + 35 sheets); at q four
nodes (80 sheets per root); at k = 0 the degree-16 node). We make no statement about the zeros of tau on those.

Numerical cross-check [N]: agreement for the rows marked [N] and for many non-table leaves (see logs). For several
rows it could not be run (Arb's root isolation and our fallback failed in big residue fields) or was not reliable
(k = 2, leaves 1/1d1m3 1/3d1m1 and 5/3d1m1: the Newton correction moved X by a relative amount 0.06 and 2.8, i.e.
the truncated series was not accurate at t = 10^-3, so the numerical point was not on the branch; we discard those
two numerical results). The exact results do not depend on the numerical check.

Internal consistency of each exact row: exactly one (D, c) pair in L((t)) solves the cubic, P and Q; the eight
coefficients of the local-identity residual vanish to their precision; plane membership holds to precision. For the
two groups at infinity with ramification 6 and 3 the absolute precision of the residual check is low at relative
precision 40 (see `s_inf.log`); `f_inf.log` repeats two of the three infinity rows at relative precision 80 (same orders; tau known to absolute precision 64 and 45, residual zero to absolute precision 67 and 2); the run for the e = 3 row at precision 80 was stopped, so that row rests on precision 40 (tau known to absolute precision 22, residual zero to absolute precision 4).

## 4. Disjointness from round 7

`code/disjoint.jl` (log `logs/disjoint.log`). [M + P] The base supports of round 7 avoid k = 0, 1, 2 and the roots
of q: the 13,829-point base polynomial h and the degree-110 and degree-80 scale-zero supports (modulo 1,000,003,
from our round-7 check data) do not vanish at 0, 1, 2 and are coprime to q; a lifted point reduces to its residue,
so its k is not 0, 1, 2 or a root of q (and is finite). [X] The exact supports (sextic, the two cubics,
(2k-1)(3k^2-3k-1), 6k^2-7k-6, 22k^3-23k^2-11k-13, 18k^2-17k-17, 3k-5, 2k-3) do not vanish at 0, 1, 2 and are
coprime to q over Q. No round-7 branch lies over k = infinity. So round-8 branches (all over k in {0, 1, 2,
infinity, roots of q}) are disjoint from every round-7 branch. Within round 8, branches over one base point are
distinct leaves of one Newton-Puiseux tree (distinct leaves are distinct places), and different base points give
different places.

## 5. Task 3: the q-fibre branches and the positive-dimensional scale-zero component

Round-7 check B found, over each root of q, the line {X = T = k, s = 3, beta = 0, D free} of solutions of the
scale-zero rows. `logs/ws/x_q.log` (our exact series, EXTRA output) gives the limits of the four q groups [X]:

| Group (per root of q) | Branches | vtau | v(X-k), v(T-k), v(D-T) | limit s, beta | Limit point |
|---|---:|---:|---|---|---|
| 1/2d2m2 1/1d4m1 | 2 | 4 | 1, 1, 1 | 10, -14 | D = T = X = k |
| 1/2d2m2 1/1d4m1 | 2 | 5 | 1, 1, 1 | 8, -10 | D = T = X = k |
| 1/2d2m2 1/1d4m1 | 2 | 6 | 1, 1, 1 | 9, -12 | D = T = X = k |
| 1/2d6m1 | 3 | 4 | 1, 1, 0 | 3, 0 (orders 2, 2) | on the line: X = T = k, s = 3, beta = 0, D = D0 != k |

On all four, n_1 is a unit and beta + 2s - 6 has order 2, so the limits satisfy the case-A scale-zero equations
(beta = 6 - 2s). [X] Only the 3-branch group ends on the positive-dimensional component: its three branches per
root of q meet the line at three points D0 (conjugate over Q(a); the residue field has degree 6 over Q, i.e. 3 over
Q(a)), each with tau of order 4, giving 12 of the 42. The other three pairs (30 of the 42) end at points where all
three nodes coincide with k and s = 8, 9, 10, which are not on the line (s != 3). All have X = k, so they were
excluded from round-7 check B's saturated msolve system (saturation by X - k) and they are not among round 7's
scale-zero points; this explains why the 42 per root were unassigned in round 7. [H] We did not determine whether
the points with D = T = X = k and s = 8, 9, 10 are isolated solutions of the scale-zero system or lie on further
positive-dimensional components; it does not matter for the count, which is local along the branches.

## 6. Unsuccessful route (kept for the record)

`code/numfibre.jl`, `code/aberth.jl`: numerical monodromy of all 324 sheets on circles around each base point
(Aberth iteration and continuation at 2,000 bits). It failed: at radius 10^-4 the sheets near the multiple points
(up to 100 sheets at k = 1, X = 1) form clusters with separations down to 10^-18, and continuation steps had to be
far too small even with a tangent predictor. We replaced it by the exact Puiseux trees plus the per-branch numerical
check. No result of this file depends on `numfibre.jl`.

## Reproduction

Workstation, Julia 1.10, Nemo 0.57 (environment copied from our round-6 check), single-threaded, memory capped.
In a work folder with `code/`, `data/`, `logs/`, `env/`:

    julia --project=env code/setup_report.jl          # equations and degrees (seconds)
    julia --project=env code/explore2.jl              # factor pattern of H'(k0, X) and guard resultants
    julia --project=env code/forced_write.jl          # data/forced.txt, norm bound
    julia --project=env code/crtprime.jl 1 30         # four such ranges (1, 31, 61, 91): 120 primes, about 4 s each
    julia --project=env code/crtcombine.jl            # data/C.txt and the digest comparison (about 1 min)
    # trees and series (environment variables as in the logs):
    PRUNEDEG=8 SCAP=100 SERIES=20,40,80 MAXDEG=8 NUMCHECK=1 julia --project=env code/exactfib.jl 2 421
    PRUNEDEG=8 SCAP=200 SERIES=20,40,80 MAXDEG=8 NUMCHECK=1 julia --project=env code/exactfib.jl 1 421
    ONLY="1/1d2m10 1/1d2m10 1/2d2m2 1/1d2m2 1/1d2m2 1/2d2m1" PRUNEDEG=8 SCAP=300 SERIES=160,240 MAXDEG=8 \
        julia --project=env code/exactfib.jl 1 421
    PRUNEDEG=12 SCAP=150 SERIES=20,40,80 MAXDEG=12 NUMCHECK=1 julia --project=env code/exactfib.jl 0 421
    PRUNEDEG=12 SCAP=400 SERIES=20,40,80 MAXDEG=12 NUMCHECK=1 julia --project=env code/exactfib.jl inf 421
    PRUNEDEG=8 SCAP=100 SERIES=20,40,80 MAXDEG=8 julia --project=env code/exactfib.jl q 300   # EXTRA=1 for Section 5
    julia --project=env code/disjoint.jl DIR          # DIR: our round-7 check data (points-1000003.txt, boundary.txt)

Costs: the CRT about 10 core-minutes; each tree 1-10 minutes; series 2 s to 9 min per leaf (the e = 4 leaf at k = 1
at relative precision 160: 9 min); peak memory below 4 GB per job. `code/launch.sh` is our launcher;
`code/queue8.sh` ran two of the jobs in sequence.

## Open

- The 64 contributions at k = 0 over the degree-16 factor (32 branches, e = 3, residue field of degree 32): our tree
  stops at the node with field degree 16 and multiplicity 6 (96 sheets); not computed.
- Completeness of the fibres (not claimed by round 8): the pruned nodes listed in Section 3 were not expanded.
- The upper bound d <= 14,757 (pencil), not part of this check.
