---
layout: default
title: Lower bounds
description: How the lower bounds on the number of stages of explicit and DIRK Runge–Kutta methods are proved.
---

Notation: a method with \\(s\\) stages has coefficients \\(A\\) (\\(s\times s\\)), \\(b\\) and \\(c = A\mathbf 1\\);
\\(C = \mathrm{diag}(c)\\) and \\(\mathbf 1\\) is the vector of ones. For explicit methods \\(A\\) is strictly lower
triangular. \\(S(p)\\) is the least number of stages of an explicit method of order \\(p\\).

## What the proofs use: the conditions for linear problems

The best lower bounds known from order 9 on use only the *caterpillar* conditions

$$b^T w(A, C)\,\mathbf 1 = \text{exact value}$$

for all products \\(w\\) of at most \\(p-1\\) factors \\(A\\) and \\(C\\). These are the order conditions for linear systems \\(y' = M(t)y\\), a small subset of all the conditions:
those of the rooted trees in which every vertex has at most one child that is not a leaf. In such a tree the vertices
with children form a path that starts at the root, with leaves attached, hence the name (figure below). So the bounds
hold already for linear problems, and they hold over every field of characteristic 0, not only over the real numbers.

<figure>
  <img src="{{ '/assets/figures/caterpillars.svg' | relative_url }}" alt="Four rooted caterpillars with their words C cubed, A cubed, CAC and C squared A C A C squared, and four rooted trees that are not caterpillars, in each of which one vertex has two children that are not leaves. Each tree is labeled with its elementary differential.">
  <figcaption>Rooted caterpillars and their conditions \(b^T w(A,C)\mathbf 1\). Read the word \(w\) from the left,
  starting at the root (drawn at the bottom): \(C\) attaches a leaf to the current vertex, and \(A\) attaches a
  child and moves to it. A tree with \(n\) vertices has a word of \(n-1\) letters. Below each tree is its
  elementary differential for \(y' = f(y)\): a leaf gives \(f\), and a vertex with children \(\tau_1, \dots, \tau_m\)
  gives \(f^{(m)}(F(\tau_1), \dots, F(\tau_m))\), where \(F(\tau_i)\) is the elementary differential of the subtree
  \(\tau_i\). For a caterpillar it has the form \(f^{(m_1)}(f, \dots, f, f^{(m_2)}(f, \dots))\): each derivative has at
  most one argument other than \(f\). In each tree that is not a caterpillar, the orange vertex has two children
  that are not leaves; in its condition, products and powers of vectors are taken componentwise
  (\(Ac^2 = A(c^2)\)). For a linear problem \(y' = M(t)y\), written in autonomous form with
  \(t' = 1\), the elementary differential of every other tree vanishes. The reason is that \(f\) is linear in
  \(y\), so a derivative of \(f\) is zero when two of its arguments point purely in the \(y\)-direction. An
  argument that contains a derivative of \(f\) does point purely in the \(y\)-direction, because the derivatives
  of the constant \(t' = 1\) vanish. So only the conditions of the caterpillars are needed for linear
  problems.</figcaption>
</figure>

Each vector \\(w(A,C)\mathbf 1\\) approximates a polynomial in the nodes \\(c\\); for example \\(AC\mathbf 1\\)
approximates \\(c^2/2\\). The difference is the *defect* of \\(w\\). Let \\(F_k\\) be the space spanned by the
defects of all words with at most \\(k\\) letters, and \\(\hat F_k\\) the same for row vectors
\\(b^T w(A,C)\\). The order conditions say that \\(b\\) is orthogonal to \\(F_{p-1}\\). The proofs show that these
spaces must grow quickly with \\(k\\), at both ends of the tableau, and a large space needs many stages.

## Results

| order \\(p\\) | lower bound | proof | source | Details |
|---|---|---|---|---|
| 5, 6 | 6, 7 | | Butcher ([1964](https://doi.org/10.1017/S1446788700023387), [1965](https://doi.org/10.1090/S0025-5718-1965-0179943-X)) | |
| 7 | 9 | | [Butcher (1965)](https://doi.org/10.1090/S0025-5718-1965-0179943-X) | |
| 8 | 11 | | [Butcher (1985)](https://doi.org/10.1007/BF01935372) | |
| 9 | 13 | by hand | high-order-RK-AI (2026) | 40 |
| 10, 11 | 15, 17 | by hand; \\(\lceil 3p/2 \rceil\\) for every \\(p \ge 11\\) | high-order-RK-AI (2026) | 37–43 |
| 12 | 19 | by hand: the last step is that an integral involving the Lobatto nodes has 5-adic valuation \\(-1\\), so it is not 0 | high-order-RK-AI (2026) | 46 |
| 13 | 22 | by hand, from the growth of \\(F_k\\) | high-order-RK-AI (2026) | 49, 60 |
| 14 | **25** | computer-assisted | high-order-RK-AI (2026) | 265, 266 |
| 16, 17, 18 | 30, 33, 36 | separate proofs that exclude 29, 32 and 35 stages | high-order-RK-AI (2026) | 151, 166, 164 |
| general | see below | counting arguments on \\(\dim F_k\\) | high-order-RK-AI (2026) | 49–51, 153, 160, 161, 163, 173, 205 |

D. K. Zhang ([RKResearch](https://github.com/dzhang314/RKResearch)) states the bounds 13 and 15 at orders 9 and 10,
\\(\lceil 3p/2 \rceil\\) for \\(p \ge 11\\), and 19 at order 12, over the real numbers and for the conditions of all
rooted trees. The table on the page [Bounds]({{ '/bounds/' | relative_url }}) has the best lower bound at every order
up to 100.

**Linear growth with slope 5/2, then 3.** If \\(F_k\\) grew by only one dimension from \\(k\\) to \\(k+1\\), some
rows of the tableau would act on polynomials as an integral, an evaluation and a derivative at the same node, which
contradicts the fact that \\(C\\) is diagonal. So \\(\dim F_{k+1} \ge \dim F_k + 2\\) in the middle range, which gives
\\(5q-11\\) stages for \\(p = 2q \ge 12\\) and \\(5q-8\\) for \\(p = 2q+1 \ge 11\\) (FINDINGS 49). Sharper versions
of the same argument give \\(6q-18\\) for \\(p = 2q \ge 18\\), and \\(6q-14\\) (\\(q\\) even) or \\(6q-15\\) (\\(q\\)
odd) for \\(p = 2q+1 \ge 19\\) (FINDINGS 153, 160, 163).

**Faster than linear.** On blocks of stages between new pivots, the relation \\(CA - AC = A^2\\) (modulo columns with
polynomial defect zero) forces \\(A^2 = 0\\), and such a block has room for few independent polynomials. This gives
at least \\(\tfrac23 (q-3)^{3/2} - q/2\\) stages with \\(q = \lfloor p/2 \rfloor\\), about \\(0.236\,p^{3/2}\\)
(FINDINGS 50); further counting arguments give larger values from order 32 on (FINDINGS 51, 173, 205). The constant
of this counting argument is exactly \\(1/(3\sqrt 2) \approx 0.236\\) (FINDINGS 222), so a larger constant needs a
different argument. M. Moenius proved a lower bound with the same leading constant
([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)).

## Linear problems need as many stages as nonlinear ones, up to order 14

For linear problems \\(y' = M(t)y\\) the least number of stages is 19, 22 and 25 at orders 12, 13 and 14
(FINDINGS 63, 60, 265), the same as for general problems; at all lower orders this holds as well (for methods with
\\(c = A\mathbf 1\\)). For large \\(p\\) the best constructions have the same leading term: about
\\(\tfrac23 p^{3/2}\\) stages for the linear conditions (FINDINGS 52, 53), and at most
\\(\tfrac23 p^{3/2} + 3p\\) for all conditions (FINDINGS 55, 268).

## Order 14: 24 stages are impossible

No explicit method with 24 stages and coefficients in a field of characteristic 0 has order 14, even if order is
required only for linear problems. With the 25-stage method of order 14 (FINDINGS 74) this gives \\(S(14) = 25\\).
The proof is computer-assisted: a case split, in which every case is excluded by exact computations over the
rational numbers and number fields (FINDINGS 265).

## Lean formalization

All the bounds in the table for orders 5 to 13 are proved in Lean 4 with Mathlib, using only the standard axioms
and no `sorry` (folder [`lean/`]({{ site.tree }}lean/), library `RKShort`; FINDINGS 269). The library formalizes
every theorem of the hand proofs: 6, 7, 9, 11, 13 and 15 stages at orders 5 to 10 (order 10 over the real numbers),
at least \\(\lceil 3p/2 \rceil\\) for \\(p \ge 11\\), and at least \\(5q-11\\) stages for \\(p = 2q \ge 12\\)
and \\(5q-8\\) for \\(p = 2q+1 \ge 11\\) (theorems `classical_general`, `classical_higher_even` and
`classical_higher_odd`), over every field of characteristic 0 except where stated. A second library, `RKBound`,
proves \\(S(p) \ge p+4\\) for every \\(p \ge 9\\), \\(S(9) = 13\\) over the real numbers with Moenius's 13-stage method
as the witness (`stage_bound_unconditional` in `RKBound/Final.lean`, `smin_nine_unconditional` in
`RKBound/Witness/Final.lean`), and Butcher's bounds of [1975](https://doi.org/10.1137/0712025) and
[1985](https://doi.org/10.1007/BF01935372). Not formalized: the proof for order 14, the separate proofs for orders
16 to 18, and the counting bounds for large \\(p\\).

## Diagonally implicit (DIRK) methods

The same argument applies when \\(A\\) is lower triangular with any diagonal: at least \\(5q-15\\) stages for
\\(p = 2q \ge 12\\) and \\(5q-12\\) for \\(p = 2q+1 \ge 13\\) (FINDINGS 58), with better values from order 26 on
(FINDINGS 157, 165). With DIRK methods of 20 and 23 stages (FINDINGS 70, 75) this gives the minimum over the real
numbers at orders 14 and 15. If no diagonal entry is zero, as in SDIRK methods, at least \\(p(p+2)/8\\) stages are
needed (D. K. Zhang).

Each "details" link leads to the record of the result, which names the files with the full proof.
