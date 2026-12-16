---
layout: default
title: Lower bounds
description: How the lower bounds on the number of stages of explicit and DIRK Runge–Kutta methods are proved.
---

Notation: a method with \\(s\\) stages has coefficients \\(A\\) (\\(s\times s\\)), \\(b\\) and \\(c = A\mathbf 1\\);
\\(C = \mathrm{diag}(c)\\) and \\(\mathbf 1\\) is the vector of ones. For explicit methods \\(A\\) is strictly lower
triangular. \\(S(p)\\) is the least number of stages of an explicit method of order \\(p\\).

## What the proofs use: the conditions for linear problems

All lower bounds of this project from order 9 on use only the *caterpillar* conditions
$$b^T w(A, C)\,\mathbf 1 = \text{exact value}$$ for all products \\(w\\) of at most \\(p-1\\) factors \\(A\\) and
\\(C\\). These are the order conditions for linear systems \\(y' = M(t)y\\), a small subset of all the conditions (the
rooted trees that are paths with leaves attached, hence the name). So the bounds hold already for linear problems,
and they hold over every field of characteristic 0, not only over the real numbers.

Each vector \\(w(A,C)\mathbf 1\\) approximates a polynomial in the nodes \\(c\\); for example \\(AC\mathbf 1\\)
approximates \\(c^2/2\\). The difference is the *defect* of \\(w\\). Let \\(F_k\\) be the space spanned by the
defects of all words with at most \\(k\\) letters, and \\(\hat F_k\\) the same for row vectors
\\(b^T w(A,C)\\). The order conditions say that \\(b\\) is orthogonal to \\(F_{p-1}\\). The proofs show that these
spaces must grow quickly with \\(k\\), at both ends of the tableau, and a large space needs many stages.

## Results

| order \\(p\\) | lower bound | proof | FINDINGS |
|---|---|---|---|
| 5, 6 | 6, 7 | Butcher (1964/65); here also from the bound \\(\lceil 3p/2 \rceil - 2\\) for linear problems | 37 |
| 7 | 9 | Butcher (1965); here also from the bound \\(\lceil 3p/2 \rceil - 2\\) for linear problems | 37 |
| 8 | 11 | Butcher (1985); a short proof here | 39 |
| 9 | 13 | by hand; also a complete Lean proof (below) | 40 |
| 10, 11 | 15, 17 | by hand; \\(\lceil 3p/2 \rceil\\) for every \\(p \ge 11\\) | 37–43 |
| 12 | 19 | by hand: the last step is that an integral involving the Lobatto nodes has 5-adic valuation \\(-1\\), so it is not 0 | 46 |
| 13 | 22 | by hand, from the growth of \\(F_k\\) | 49, 60 |
| 14 | **25** | computer-assisted, from a case split by ChatGPT | 265, 266 |
| 16, 17, 18 | 30, 33, 36 | separate proofs that exclude 29, 32 and 35 stages | 151, 166, 164 |
| general | see below | counting arguments on \\(\dim F_k\\) | 49–51, 153, 160, 161, 163, 173, 205 |

The table on the page [Bounds]({{ '/bounds/' | relative_url }}) has the value at every order up to 100.

**Linear growth with slope 5/2, then 3.** If \\(F_k\\) grew by only one dimension from \\(k\\) to \\(k+1\\), some
rows of the tableau would act on polynomials as an integral, an evaluation and a derivative at the same node, which
contradicts the fact that \\(C\\) is diagonal. So \\(\dim F_{k+1} \ge \dim F_k + 2\\) in the middle range, which gives
\\(5q-11\\) stages for \\(p = 2q \ge 12\\) and \\(5q-8\\) for \\(p = 2q+1 \ge 11\\) (FINDINGS 49). Sharper versions
of the same argument give \\(6q-18\\) for \\(p = 2q \ge 18\\), and \\(6q-14\\) (\\(q\\) even) or \\(6q-15\\) (\\(q\\)
odd) for \\(p = 2q+1 \ge 19\\) (FINDINGS 153, 160, 163).

**Faster than linear.** On blocks of stages between new pivots, the relation \\(CA - AC = A^2\\) (modulo columns with
polynomial defect zero) forces \\(A^2 = 0\\), and such a block has room for few independent polynomials. This gives
at least \\(\tfrac23 (q-3)^{3/2} - q/2\\) stages with \\(q = \lfloor p/2 \rfloor\\), about \\(0.236\,p^{3/2}\\)
(FINDINGS 50); the counting arguments of FINDINGS 51, 173 and 205 give larger values from order 32 on. The constant
of this counting argument is exactly \\(1/(3\sqrt 2) \approx 0.236\\) (FINDINGS 222), so a larger constant needs a
different argument.
M. Moenius proved a lower bound with the same leading constant one day before this project
([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326); FINDINGS 54).

## Linear problems need as many stages as nonlinear ones, up to order 14

For linear problems \\(y' = M(t)y\\) the least number of stages is 19, 22 and 25 at orders 12, 13 and 14
(FINDINGS 63, 60, 265), the same as for general problems; at all lower orders this holds as well (for methods with
\\(c = A\mathbf 1\\)). For large \\(p\\) the best constructions have the same leading term: about
\\(\tfrac23 p^{3/2}\\) stages for the linear conditions (FINDINGS 52, 53), and at most
\\(\tfrac23 p^{3/2} + 3p\\) for all conditions (FINDINGS 55, 268).

## Order 14: 24 stages are impossible

No explicit method with 24 stages and coefficients in a field of characteristic 0 has order 14, even if order is
required only for linear problems. With the 25-stage method of order 14 (FINDINGS 74) this gives \\(S(14) = 25\\).
The proof follows a case split proposed by ChatGPT, with corrections and shortenings by the project's agents; the
cases are excluded by exact computations over the rational numbers and number fields. Every case and every quoted
input was checked twice by independent agents with their own code (FINDINGS 265, 266). The case-by-case record of
the checks is in [`realization/checks/`]({{ site.tree }}realization/checks/) (folders `o14_*`), and ChatGPT's notes
are in [`cgpt/order14-24/`]({{ site.tree }}cgpt/order14-24/).

## Lean formalization

The bound \\(S(p) \ge p+4\\) for every \\(p \ge 9\\), over every field of characteristic 0, and
\\(S(9) = 13\\) over the real numbers (with Moenius's 13-stage method as the witness) are proved in Lean 4 with
Mathlib, using only the standard axioms and no `sorry` (folder [`lean/`]({{ site.tree }}lean/); theorems
`stage_bound_unconditional` in `RKBound/Final.lean` and `smin_nine_unconditional` in `RKBound/Witness/Final.lean`). Butcher's bounds of 1975 and
1985 are formalized there as well. The stronger bounds above are not formalized.

## Diagonally implicit (DIRK) methods

The same argument applies when \\(A\\) is lower triangular with any diagonal: at least \\(5q-15\\) stages for
\\(p = 2q \ge 12\\) and \\(5q-12\\) for \\(p = 2q+1 \ge 13\\) (FINDINGS 58), with better values from order 26 on
(FINDINGS 157, 165). With the methods of FINDINGS 70 and 75 this gives the minimum over the real numbers at orders
14 and 15: 20 and 23 stages. If no diagonal entry is zero, as in SDIRK methods, at least \\(p(p+2)/8\\) stages are
needed (D. K. Zhang).

## Where the proofs are

Each FINDINGS item names the folder with the proof and its independent checks; for example
[`realization/growth/PROOF.md`]({{ site.blob }}realization/growth/PROOF.md) (FINDINGS 49) and
[`realization/superlinear/PROOF.md`]({{ site.blob }}realization/superlinear/PROOF.md) (FINDINGS 50). The list of
all items is [`FINDINGS.md`]({{ site.blob }}FINDINGS.md).
