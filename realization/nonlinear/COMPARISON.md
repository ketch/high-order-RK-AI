# Comparison with M. Moenius, "Explicit Runge-Kutta methods of order p need Theta(p^{3/2}) stages"

Zenodo, doi:10.5281/zenodo.24887326, version 1, published 2026-12-06. Read in full from the TeX source on 2026-12-07 (supervisor). Its author states that AI agents wrote the proofs and that no human specialist has checked them, and that Theorem 1.1 and the classical-order part of Theorem 1.2 are proved in Lean 4, in files that are not yet public. We have not seen the Lean files. (The Lean claim covers the lower bound with the constant 1/12 and the upper bound 201 p^{3/2}, not the sharper constants.)

**Checked here:** an independent agent rederived all main theorems, implemented both constructions from the text and found no error (`../checks/moenius/CHECK.md`); the supervisor read the finite upper bound.

**Current status (2026-12-12):** the lower bounds in the column "here" of the table under "Priority" (39, 89, 267 at p = 20, 40, 100) are those of 2026-12-07; current values are 42, 106 and 351 (FINDINGS 163, 161, 173, 205; `../../figures/lower_bounds.txt`). The better constructions mentioned at the end of "Upper bounds" were worked out in `build/` (FINDINGS 55, 56).

a(p): least number of stages for classical order p (nonlinear problems). S(p): the same for the caterpillar conditions only (linear problems y' = M(t)y). S(p) <= a(p).

## Priority

The preprint was published one day before our superlinear results (2026-12-07). It has the p^{3/2} lower bound for a(p), and more: the matching upper bound for nonlinear problems. Our notes do not use it and the arguments differ, but the theorem a(p) = Theta(p^{3/2}) is Moenius's.

## Lower bounds

| | Moenius | here (`../superlinear/PROOF.md`, `../growth/PROOF.md`) |
|---|---|---|
| leading constant | sqrt2/6 = 0.2357 | the same, 1/(3 sqrt2) = 0.2357 |
| explicit form, q = floor(p/2) | (2/3) q^{3/2} - (3/2) p | (2/3)(q-3)^{3/2} - q/2 |
| inequality | one degree: m+1 <= (2g_j+3)(2u_j+3), m = min(j,p-1-j) | two degrees: j+1 <= delta^2 + 3 delta + 1 |
| conditions used | claimed for classical order; a remark says that linear ones seem to suffice. The proof does give this (checked) | caterpillar conditions only, so it holds for linear problems |
| fields | claimed over the reals, complex in a remark. The proof gives every field of characteristic 0 (checked) | every field of characteristic 0 |
| diagonally implicit methods | a remark; the proof gives the same bound (checked) | not studied |
| continuous methods of uniform order p | between 1/3 and 4 sqrt2/3 (times p^{3/2}) | lower bound with the leading constant 1/3 (`../superlinear/general/NOTES.md`) |
| distinct nodes | 1/3 instead of 0.2357 | nothing separate |
| small orders | improves p+3 from p = 118 on | 19, 22, 24, 27, ... from p = 12 on; exact values for p <= 11 |

Common ground: both filter the columns by degree and study the space of columns with polynomial zero (there: defects D_j; here F_k), both use uniqueness of polynomials ("separation"; there at all levels j <= p-1, for degrees up to min(j, p-1-j)) and the triangular form of A through an ordering of the stages. Both exploit that diagonal C cannot represent multiplication by t together with the other operator: there differentiation, with (d/dt)t - t(d/dt) = 1; here integration, with tJ - Jt = J^2.

Differences in the argument:
- *Where the obstruction is found.* Moenius inverts integration: on polynomials of degree <= m, differentiation becomes a matrix T whose commutator with the diagonal matrix X of nodes is -I up to small rank. The matrix lemma N <= (2q+1) rank(I + XT - TX), with q the largest rank of the upper right blocks of T, is sharp and of independent interest.
  We cut the stages into blocks without new pivots, where CA - AC = A^2 holds exactly modulo F, so A^2 = 0 there, and count how many polynomials fit in a block. This uses only that a diagonalizable and a nilpotent matrix cannot satisfy this relation nontrivially.
- *How the count is closed.* Moenius adds the growth of the column spaces over all degrees 0..p-1, with reflected separation. We add columns up to degree p/2 and rows up to degree p/2. The leading terms agree.
- *Lower-order terms.* Ours are better (p = 100: 190 against 86 from the closed forms; 134 if Moenius's inequality is summed with integers; 267 with our growth lemma), and the growth lemma and the opening lemmas have no counterpart there.

| p | 20 | 40 | 100 | 200 | 400 | 1000 | 10000 |
|---|---|---|---|---|---|---|---|
| Moenius, (2/3)q^{3/2} - (3/2)p | - | 0 | 86 | 367 | 1286 | 5954 | 220703 |
| here (`short_proofs.tex`, Sections 10 and 11) | 39 | 89 | 267 | 699 | 1919 | 7487 | 235749 |

## Upper bounds

- **Nonlinear problems (Moenius): a(p) <= 201 p^{3/2} for all p, and a(p) <= (4/3) p^{3/2} + O(p^{5/4}).** We had nothing for nonlinear problems and expected that branching trees might force more stages. The idea that we missed: if Y is a dense approximation of order k, the correction Z = y - Y satisfies the *linear* equation Z' = F + MZ, M = h f'(Y), up to O(h^{2k+3}), and M(x)v is given by a difference of evaluations, h f(Y(x)+v) - h f(Y(x)), to the same accuracy (two evaluations per product in the finite bound, one in the sharper construction). So doubling the order is a linear problem.
- Linear problems: ours are better, S(p) <= (2/3) p^{3/2} + O(p) (`../quadratic/construct/`). The "join lemma" of Moenius and our joining theorem (Theorem 2 there) are the same construction with the same proof, for different inputs and outputs: there circuits on all polynomials of degree < N, which can be joined repeatedly; here one initial vector and the integral over [0,1], which needs fewer stages.

- A simpler step from order q to order p <= 2q+2 for nonlinear problems, which applies a linear method directly to the correction equation, is in `cgpt/nonlinear-asymptotic-exponent.md`. Better constructions are being worked out in `build/`.
