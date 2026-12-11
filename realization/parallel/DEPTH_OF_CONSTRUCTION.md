# Linear problems: order p in about 2p steps on O(p^{1/2}) processors

Date: 2026-12-09. Research agent (parallel RK). Proof by hand from the construction of
`../quadratic/lower/NOTES.md` (called LOWER below; checked there and in `../checks/quadratic/CHECK.md`), and a
computation. Not checked by anyone else when written (corrected 2026-12-11: checked in `../checks/parallel_a/CHECK.md`, Section 3: the schedule statement is correct; the [H] remark on processors at depth exactly p was found inconsistent there). Labels as in `NOTES.md`.

**Checked three times:** `../checks/parallel_a/CHECK.md` (2026-12-09, Section 3), `../checks/parallel_prefix_a/CHECK.md`
(2026-12-11, Section 2) and `../checks/parallel_prefix_b/CHECK.md` (2026-12-11, Section 3). All three find that the
proposition holds; the corrections of the two later checks are minor (a two-sided form of the depth statement, one
unneeded clause in the proof, the direction of the caveat on the modular computation) and are marked below.

**Proposition [P].** *Let M >= 1 and p = M(M+1)/2 + 1. The explicit method of LOWER, Theorem 1, which has
n = 1 + M(M+1)(4M-1)/6 stages and linear order p (the caterpillar conditions of order p, i.e. order p for
y' = M(t)y), has a schedule in M^2 + 1 = 2p - 1 - M steps with at most 2M - 1 stages per step.*

So for linear problems, with about twice the least depth, about 2 sqrt(2p) processors suffice. With depth d, a method
of linear order p needs at least (S_lin(p) - 1)/(d - 1) processors (the counting bound of `README.md` with d steps),
which is about 0.118 p^{1/2} for d about 2p (S_lin(p) >= 0.236 p^{3/2} - O(p), `stage_bounds.md`). **So at depth
about 2p the number of processors for linear problems is Theta(p^{1/2}).** Precisely: for depth at most
d(p) = 2p + ceil(sqrt(2p)), the least number of processors of a method of linear order p is Theta(p^{1/2}). The upper
bound 2M-1 holds at depth M^2+1 for the least M with M(M+1)/2 + 1 >= p; that depth is 2p' - 1 - M with
p' = M(M+1)/2 + 1 >= p, which can exceed 2p by up to about M - 3, i.e. about sqrt(2p), and stays below d(p). The lower
bound (S_lin(p) - 1)/(d - 1) is of order p^{1/2} for every d <= c p. [corrected, check parallel_prefix_b, correction 3:
"about 2p" hid a one-sided condition.] This says nothing about depth exactly p, which P(p) is about, and nothing about
nonlinear problems.

*Proof.* I use only the dependency structure of the construction, as stated in LOWER, Lemmas 1 and 2 and the proof
of Theorem 1. Stage 1 is at step 0. Block m = 1, ..., M (one application of Lemma 2 with e = m(m-1)/2, a = m,
h = 2m-1) adds layers l = h-1, h-2, ..., 0, in this order; layer l has stages i = 1, ..., h-l. Let D = (m-1)^2 be the
last step used before block m (D = 0 for m = 1). Assign stage 1 of every layer to step D+1, and stage i >= 2 of
layer l to step D+h-l.

By Lemma 1, the new stage gets the row g + m A_O, with m = m'(C_O - x)^{-1}; so it depends on the support of g and on
the predecessors of the stages in the support of m', i.e. of m. In Lemma 2:
- for i = 1, g and m' are rows of order e of the old system (any functional on P_e is available there), so stage 1 of
  every layer depends only on old stages (steps <= D);
- for i >= 2, m' = -r_(i-1), and r_i = delta_i - m_i with m_i supported on the support of r_(i-1) (or of old rows for
  i = 1); so the support of r_(i-1) is {stages 1, ..., i-1 of layer l} plus old stages. And g is a combination of
  rows r_(i') of layers l' = l+1+u > l (supported on stages of layer l' and old stages); it needs no old rows (LOWER,
  Lemma 2, and `build.py`) [corrected, check parallel_prefix_a, Section 2.1: the earlier text said "and old rows",
  which is not needed; the conclusion is unaffected].
Induction over the stages in the order of construction: the predecessors of stage i >= 2 of layer l are old stages
(steps <= D), stages of layers l' > l (steps <= max(D+1, D+h-l') <= D+h-l-1, since l' >= l+1 and l <= h-2 when
layer l has a stage i >= 2), and predecessors of stages 1, ..., i-1 of layer l, whose steps are smaller than those
stages' steps, which are <= D+h-l. So every predecessor has step <= D+h-l-1. Stage 1 of a layer has only old
predecessors. So the assignment is a schedule. Block m uses steps D+1, ..., D+h = m^2; step D+1 holds h stages and step
D+h-l (l = 0, ..., h-2) holds the h-l-1 stages i >= 2 of layer l, i.e. 1, ..., h-1 stages. Hence at most
h <= 2M-1 stages per step, and the last step is M^2, so the method runs in M^2 + 1 steps. Finally
M^2 + 1 = 2(p-1) - M + 1. The weights b are a row, not a stage, and play no role. QED

**Computation [X, modulo 2^31-1].** `depth_of_construction.py` builds the matrices with LOWER's `build.py`
(M = 1..7) and finds: the depth of the dependency graph is exactly M^2 + 1, the largest level has 2M - 1 stages, and
the schedule above is valid for the computed sparsity pattern. (A residue that is nonzero modulo the prime comes from
a nonzero rational entry, so the dependencies seen modulo the prime are a subset of those over Q, for the rational
system obtained by lifting the same parameter choices; every division in `build.py` is by a nonzero residue, hence by
a nonzero rational. So the computed depth is a lower bound for the depth of that rational system deterministically,
and with the proof's upper bound that depth is exactly M^2 + 1. A residue that is zero modulo the prime could hide a
nonzero rational entry, so the schedule check modulo the prime alone would not prove the schedule over Q; the proof
above does not depend on the computation. [corrected, check parallel_prefix_a, Section 2.2: the earlier text said the
computed depth is a lower bound "only with high probability"; the caveat goes the other way.])

| M | linear order p | stages | steps (= depth) | processors 2M-1 | counting bound at this depth (S_lin(p)-1)/(d-1), with S_lin from `stage_bounds.md` |
|---|---|---|---|---|---|
| 2 | 4 | 8 | 5 | 3 | 1 |
| 3 | 7 | 23 | 10 | 5 | 1 |
| 4 | 11 | 51 | 17 | 7 | 1 |
| 5 | 16 | 96 | 26 | 9 | >= 2 (S_lin(16) >= 30) |
| 6 | 22 | 162 | 37 | 11 | >= 2 (S_lin(22) >= 48) |
| 7 | 29 | 253 | 50 | 13 | >= 2 (S_lin(29) >= 70) |

**Remarks [H].**
- At depth exactly p this construction gives nothing: in its family a block that raises the degree of admissibility
  by a uses h >= a + r - 1 layers with r(r+1)/2 >= e + a, so every block except Euler-type steps (e -> e+1 with e+1
  parallel stages) costs extra depth. A small dynamic program over plans of such steps (`tradeoff_model.py`, model as just stated) gives at depth exactly p only Euler-type steps, i.e. about p processors (width 29 at p = 30; corrected after the check, the earlier text said p/2), and a smooth trade-off in between
  (for p = 30: max level width 29, 18, 14, 11, 9 at depths 30, 39, 46, 54, 65). This is a property of one family of
  constructions, not a lower bound.
- The nonlinear construction (`../nonlinear/PROOF.md`) also adds stages in layers; its depth was not examined.
