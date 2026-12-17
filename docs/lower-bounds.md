---
layout: default
title: Lower bounds
description: How the lower bounds on the number of stages of explicit and DIRK Runge–Kutta methods are proved.
---

<p class="lead">There are 53,272 Runge–Kutta order conditions through order 14.
Just 8,192 of them suffice to rule out every explicit method with 24 stages. These are the conditions for
linear systems \(y'=M(t)y\), where the matrix can vary with time.</p>

## Why order 14 needs 25 stages
{: #order-14-24-stages-are-impossible }

**Count from both ends.** Each condition specifies the value of a product. Split the product in two.
One end gives a column describing what the stages compute. The other gives a row describing how the
result depends on those stages. By subtracting conditions with matching right-hand sides, the proof
finds rows and columns whose dot products must vanish. This turns
[Jim Verner’s construction technique]({{ '/ai/#when-the-pieces-cannot-fit' | relative_url }})
into a test for impossibility, using a dimension count adapted from
[David K. Zhang](https://github.com/dzhang314/RKResearch).

**What happens at 24?** With up to seven factors on the column side and six on the row side,
the [count]({{ site.blob }}writeup/order14/sections/sec2_setting.tex) gives at least 17 independent
columns and at least seven independent rows orthogonal to all of them. In 24 dimensions there are
exactly seven independent directions perpendicular to a 17-dimensional space. One more independent
row or column would already rule out 24 stages.

**Equality restricts both ends.** Repeating the count from the other end forces equality there too.
Each end must have one of two types, with just four possible patterns for its opening stages.
The coefficients can still vary, but only finitely many pairs of patterns need checking. Some pairs
can be excluded by hand. For the others, exact computations rule out the remaining parameters by
eliminating variables in polynomial equations or by counting zeros and poles on algebraic curves.

The [proof and its checks]({{ site.blob }}writeup/order14/sections/sec8_verification.tex) cover every
field of characteristic zero. Two AI agents independently checked each case. The proof still awaits
formalization in Lean and full review by a human expert.

**Can 25 stages work?** A [numerical construction]({{ site.blob }}realization/one_more/order14_nonlinear2/NOTES.md)
led to a system of 18 equations in 18 unknowns. An
[existence certificate]({{ site.blob }}realization/checks/order14_nonlinear/CHECK.md) proves that an
exact real solution lies near the computed one. That method satisfies all 53,272 conditions, so
[25 stages are both necessary and sufficient]({{ '/bounds/?p=14' | relative_url }}).

## The conditions for linear problems
{: #what-the-proofs-use-the-conditions-for-linear-problems }

A method with \\(s\\) stages has coefficients \\(A\\) (\\(s\times s\\)), \\(b\\) and \\(c = A\mathbf 1\\);
\\(C = \mathrm{diag}(c)\\) and \\(\mathbf 1\\) is the vector of ones. For explicit methods \\(A\\) is strictly lower
triangular. \\(S(p)\\) is the least number of stages of an explicit method of order \\(p\\).

The best lower bounds known from order 9 on use only the *caterpillar* conditions

$$b^T w(A, C)\,\mathbf 1 = \text{exact value}$$

for all products \\(w\\) of at most \\(p-1\\) factors \\(A\\) and \\(C\\). These are the order conditions for linear
systems \\(y' = M(t)y\\), a small subset of all the conditions: those of the rooted trees in which every vertex has
at most one child that is not a leaf. In such a tree the vertices with children form a path that starts at the root,
with leaves attached, hence the name. The figure shows examples, each with its order condition and its elementary
differential. To get the tree of a word \\(w\\), read \\(w\\) from the left, starting at the root (drawn at the
bottom): \\(C\\) attaches a leaf to the current vertex, and \\(A\\) attaches a child and moves to it. A tree with
\\(n\\) vertices has a word of \\(n-1\\) letters. In each tree that is not a caterpillar, the orange vertex has two
children that are not leaves; the conditions of these trees are written with componentwise products and powers of
vectors (\\(Ac^2 = A(c^2)\\)).

<figure>
  <img src="{{ '/assets/figures/caterpillars.svg' | relative_url }}" alt="Four rooted caterpillars and four rooted trees that are not caterpillars, each labeled with its order condition and its elementary differential. In each tree that is not a caterpillar, one vertex has two children that are not leaves.">
</figure>

For \\(y' = f(y)\\), the elementary differential of a leaf is \\(f\\), and a vertex whose children have the
elementary differentials \\(g_1, \dots, g_m\\) has \\(f^{(m)}(g_1, \dots, g_m)\\). In a caterpillar each derivative
therefore has at most one argument other than \\(f\\): the elementary differential has the form
\\(f^{(m_1)}(f, \dots, f, f^{(m_2)}(f, \dots))\\). Write a linear problem \\(y' = M(t)y\\) in autonomous form, with
\\(t' = 1\\). Then \\(f\\) is linear in \\(y\\), so a derivative of \\(f\\) is zero when two of its arguments point
purely in the \\(y\\)-direction. An argument that contains a derivative of \\(f\\) does point purely in the
\\(y\\)-direction, because the derivatives of the constant \\(t' = 1\\) vanish. So the elementary differential of
every tree that is not a caterpillar vanishes, and only the conditions of the caterpillars are needed: the bounds
hold already for linear problems. They also hold over every field of characteristic 0, not only over the real
numbers.

Each vector \\(w(A,C)\mathbf 1\\) approximates a polynomial in the nodes \\(c\\); for example \\(AC\mathbf 1\\)
approximates \\(c^2/2\\). The difference is the *defect* of \\(w\\). Let \\(F_k\\) be the space spanned by the
defects of all words with at most \\(k\\) letters, and \\(\hat F_k\\) the same for row vectors
\\(b^T w(A,C)\\). The order conditions say that \\(b\\) is orthogonal to \\(F_{p-1}\\). The proofs show that these
spaces must grow quickly with \\(k\\), at both ends of the tableau, and a large space needs many stages.

## Results

David K. Zhang’s [lower bounds](https://github.com/dzhang314/RKResearch) established the optimality
of Marlon Moenius’s 13-stage method at order 9 and Misha Stepanov’s 15-stage method at order 10.
Zhang gave both the method and the matching lower bound at order 11, as well as the 19-stage lower
bound at order 12. The [short proofs]({{ site.blob }}writeup/proof/short_proofs.tex) linked here obtain
these lower bounds using only the linear conditions. At order 9 the key contradiction fits into
[a single integral]({{ '/ai/#when-the-pieces-cannot-fit' | relative_url }}).

In the column "proof", *human* means proved by people, and *AI-assisted* means found and written with AI agents
(not peer reviewed). "Lean" means that the bound is proved in Lean 4 (section [Lean formalization](#lean-formalization)).

{% assign L = site.data.bounds.lean %}
| order \\(p\\) | lower bound | proof | Lean | source |
| --- | --- | --- | --- | --- |
| 5, 6 | 6, 7 | human | [yes]({{ site.blob }}{{ L.o567 }}) | Butcher ([1964](https://doi.org/10.1017/S1446788700023387), [1965](https://doi.org/10.1090/S0025-5718-1965-0179943-X)) |
| 7 | 9 | human | [yes]({{ site.blob }}{{ L.o567 }}) | [Butcher (1965)](https://doi.org/10.1090/S0025-5718-1965-0179943-X) |
| 8 | 11 | human | [yes]({{ site.blob }}{{ L.o8 }}) | [Butcher (1985)](https://doi.org/10.1007/BF01935372) |
| 9 | 13 | AI‑assisted | [yes]({{ site.blob }}{{ L.o9 }}) | high-order-RK-AI (2026), FINDINGS 40 |
| 10, 11 | 15, 17 | AI‑assisted | yes: [order 10]({{ site.blob }}{{ L.o10 }}) (over the real numbers), [order 11]({{ site.blob }}{{ L.general }}) | high-order-RK-AI (2026), FINDINGS 41, 42 |
| 12 | 19 | AI‑assisted | [yes]({{ site.blob }}{{ L.higher_even }}) | high-order-RK-AI (2026), FINDINGS 46 |
| 13 | 22 | AI‑assisted | [yes]({{ site.blob }}{{ L.higher_odd }}) | high-order-RK-AI (2026), FINDINGS 49 |
| 14 | **25** | AI‑assisted<sup>*</sup> | no | high-order-RK-AI (2026), FINDINGS 265, 266 |
| 16, 17, 18 | 30, 33, 36 | AI‑assisted<sup>*</sup> | no | high-order-RK-AI (2026), FINDINGS 151, 166, 164 |
| general | see below | AI‑assisted<sup>*</sup> | partly: [\\(\lceil 3p/2 \rceil\\)]({{ site.blob }}{{ L.general }}), [\\(5q-11\\)]({{ site.blob }}{{ L.higher_even }}), [\\(5q-8\\)]({{ site.blob }}{{ L.higher_odd }}) | high-order-RK-AI (2026), FINDINGS 49–51, 153, 160, 161, 163, 173, 205 |

<p class="small"><sup>*</sup> Part of the proof is an exact computation by a program: computer algebra at order 14
(every step checked twice), a few exact computations over the rational numbers at orders 16 to 18, and some steps of
the general bounds.</p>

Zhang also gives the bound \\(\lceil 3p/2 \rceil\\) for \\(p \ge 11\\) over the reals using the full
order conditions. The [Bounds table]({{ '/bounds/' | relative_url }}) gives the best lower bound at
each order through 100.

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

## Lean formalization

The [`RKShort` library]({{ site.tree }}lean/RKShort/) proves the lower bounds in the table for orders
5 to 13 in Lean 4 with Mathlib, using only the standard axioms and no `sorry`. It also proves that real
methods attain these bounds at orders 5 through 10 (FINDINGS 269–271).

The formalized lower bounds include 6, 7, 9, 11, 13 and 15 stages at orders 5 to 10 (order 10 over the real numbers),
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
