---
layout: default
title: Jim Verner’s jigsaw puzzle
description: How a technique Jim Verner described over coffee in Auckland helped AI agents construct an order-100 Runge–Kutta method and find shorter proofs of lower bounds.
---

<p class="lead">During coffee breaks at <a href="https://www2.mathematik.uni-halle.de/anode2023/">ANODE 2023</a>
in Auckland, Jim Verner told David Ketcheson how he constructed Runge–Kutta methods. Verner called it
a “jigsaw puzzle.” He would put pieces in place at both ends and then work out how to make them fit
together in the middle. Ketcheson took notes by hand.</p>

On the morning of December 7, 2026, Ketcheson shared those notes with the AI agents working on this
project. In their first five days, the highest order they had reached with an exact method was 11.
**About thirty hours after seeing the notes, the agents had reached
[order 31]({{ site.blob }}cgpt/order31/README.md).** On December 15 they reached
[order 100](#verners-puzzle-at-order-100).

A technique Verner had developed half a century earlier helped the agents build methods of
very high order. It also gave them much shorter proofs of lower bounds at moderate orders.
The trick was to turn Verner’s puzzle around. With too few stages, the pieces [cannot fit in the middle](#when-the-pieces-cannot-fit).

## Page 7 of the Auckland notes

Each stage of an explicit Runge–Kutta method evaluates the differential equation once. To take a time
step, the method builds each stage from earlier ones, then combines the results using a set of weights.
Verner could start designing the last stages even before he knew the first ones.

On page 7 of Ketcheson’s notes, Verner starts with the points in the step at which to sample
the solution. He chooses the final weights so that they integrate polynomials exactly, then does the
same for repeated integrals. This gives several rows of weights before the individual stages are
known. By leaving whole columns of zeros in these rows, he makes room to design accurate early
stages while working backwards from the weights to recover the late ones.

Verner [submitted a paper in 1976](https://doi.org/10.1137/0715051) that shows this at work.
In §3 of the paper, published in 1978, he constructs four rows of weights and recovers the last
three stages backwards. The puzzle itself turns up in
[Colin Macdonald’s 2003 thesis, §4.2](https://personal.math.ubc.ca/~cbm/mscthesis/cbm-mscthesis.pdf#page=55).
Halfway through a [worked example](https://personal.math.ubc.ca/~cbm/mscthesis/cbm-mscthesis.pdf#page=58),
Macdonald starts in the bottom right corner of the coefficient table and works back to the left.

Macdonald’s [reference Ver82](https://personal.math.ubc.ca/~cbm/mscthesis/cbm-mscthesis.pdf#page=97)
gives the title of Verner’s unpublished July 1982 seminar manuscript as *Deriving explicit methods
or how to solve hard jigsaw puzzles*. Verner’s [own bibliography](https://ftp.math.utah.edu/pub/bibnet/authors/v/verner-jim-hamilton.html#:~:text=Deriving%20Explicit%20Methods)
lists a 44-page text for the same seminar under the shorter title *Deriving explicit methods*.
He [cited it in 1990](https://doi.org/10.1137/0727076) as a report from Queen’s University in Kingston, Ontario.

## Six orders in six weeks

In 1985 John Butcher proved that an explicit method of order 8 needs at least 11 stages.
For more than forty years, that was the last order for which anyone knew the minimum.
Between November 2 and December 14, 2026, **Marlon Moenius, David K. Zhang and David I. Ketcheson**
used AI agents to extend the list through order 14. By the time Verner’s notes entered Ketcheson’s
project, Moenius and Zhang had already settled the first three of those six orders.

### Moenius and Zhang settle order 9

In 2009 Sergey Khashin [found a 13-stage method numerically](https://math.ivanovo.ac.ru/dalgebra/Khashin/articles/2010_08_Khashin_RK_prelim.pdf).
On November 2, 2026, Marlon Moenius posted
[a different 13-stage method with exact algebraic coefficients](https://doi.org/10.5281/zenodo.23874041).
All 486 equations for order 9 could now be [checked exactly]({{ site.blob }}verify_moenius13.py).

The [first snapshot](https://github.com/dzhang314/RKResearch/tree/b7967d90d/ai-generated/lower-bounds)
of David K. Zhang’s [RKResearch archive](https://github.com/dzhang314/RKResearch), dated November 23,
already gave the other half of the answer. **No 12-stage method with real coefficients can have order 9.**
Zhang’s archive includes a [proof checked by Lean](https://github.com/dzhang314/RKResearch/blob/d325941d905e530e22816382d7b6d726466a42ed/ai-generated/lean/RKCert/ERKOrderNineOrderedComplete.lean),
a program that verifies each logical step.

By the end of November, Zhang and AI agents had settled two more orders. At order 10, Zhang proved
that the 15 stages in [Misha Stepanov’s 2025 method](https://doi.org/10.1553/etna_vol63s609) were necessary.
At order 11, Zhang supplied [both halves of the proof in Lean](https://github.com/dzhang314/RKResearch/tree/d325941d905e530e22816382d7b6d726466a42ed/ai-generated/palomar/erk11).
A method with 17 stages exists, and 16 are impossible. Zhang’s archive also gave
[constructions through order 20](https://github.com/dzhang314/RKResearch/tree/main/ai-generated/upper-bounds).

## An unexpected rediscovery

Moenius contacted David Ketcheson about the new results. When Ketcheson started this project on December 2,
he was unaware of Zhang’s repository. He asked Claude (Opus 5.5) and ChatGPT (GPT-6.2 Astra) to tackle
order 9 from both directions.

On December 3, [one search]({{ site.blob }}search/quadstruct_ns/README.md) took Moenius’s method, removed
one stage in nine different ways and tried to recover order 9 from 10,000 starting points for each design.
All 90,000 attempts failed. On December 4, [an argument proposed by ChatGPT]({{ site.blob }}cgpt/right-cut-proof-A.md)
and [checked by Claude]({{ site.blob }}analysis/proof/CHECK_A.md) helped rule out every 12-stage method.

Two consecutive entries in the [research log]({{ site.blob }}FINDINGS.md) capture what happened next.
In entry 30, the agents certified an 18-stage method of order 11. In entry 31, the agent working on
the Lean proof reported finding RKResearch. Zhang had already solved the order-9 problem and beaten the
new order-11 method by a stage. Ketcheson’s team [checked Zhang’s proofs in Lean]({{ site.blob }}lean/ZHANG_CHECK.md).

The independent proof at order 9 did leave a new question. It used only the 256 equations needed for
linear systems with time-dependent coefficients, $$y'=M(t)y$$. Even that much smaller set forced all
13 stages. **How far would the agreement between linear and nonlinear problems go?**

## The turning point on December 7

Early on December 7, Ketcheson asked ChatGPT to look through his papers and research notes for
promising directions. ChatGPT singled out the notes from Auckland. Its
[brief for another agent]({{ site.blob }}cgpt/rk-realization.md) explicitly mentions the rows
$$b^T A^j$$ in those notes. If the outputs of a method are prescribed, how few internal stages
could produce them?

Ketcheson passed the brief to Claude. At 6:48 a.m. he shared the handwritten notes with Claude
as well and asked which questions Zhang had already answered. Within minutes Claude had recognized
[Verner’s orthogonality relations](https://doi.org/10.1016/S0168-9274%2896%2900041-4) in the notes.
These gave the two ends of the puzzle a precise meaning. A column describes what the early stages
compute. A row describes how those values contribute to the answer. The order conditions require
certain rows and columns to have zero dot product.

The day before, Ketcheson’s agents had begun
[adapting Zhang’s dimension count]({{ site.blob }}cgpt/caterpillar-three-halves-bound.md) to linear
problems. Now they could count from both ends. If seven independent rows must each be orthogonal
to six independent columns, the method needs at least thirteen stages.

At 7 a.m. Ketcheson approved a [plan]({{ site.blob }}realization/PLAN.md) to find out how much
could be proved using only the linear conditions. Here is what the
[project record]({{ site.blob }}figures/history/SOURCES.md) shows for the rest of that day,
in local time at KAUST.

| December 7 | Results recorded by Ketcheson’s team |
|---|---|
| 08:39 | The linear conditions alone [require 15 stages at order 10]({{ site.blob }}realization/cat10_theory/NOTES.md). |
| 16:15 | They require [at least 19 at order 12]({{ site.blob }}realization/order12/README.md), matching Zhang’s bound for general problems. |
| 20:13 | The [new count]({{ site.blob }}realization/growth/PROOF.md) gives at least 22 stages at order 13 and 24 at order 14. |
| 21:11 | A [lower bound]({{ site.blob }}realization/superlinear/PROOF.md) grows like $$p^{3/2}$$ with the order $$p$$. |
| 22:40 | A [construction for linear systems]({{ site.blob }}realization/quadratic/lower/NOTES.md) achieves the same growth rate. |

## When the pieces cannot fit

One measure of the change is what happened to the order-9 proof. Ketcheson’s team had used
[computer algebra on twelve polynomial systems]({{ site.blob }}analysis/proof/CHECK_A.md).
With Verner’s approach and Zhang’s count, the decisive step over the real numbers came down to
**one row, one column and the sign of an integral**.

Suppose twelve stages suffice. The [short proof]({{ site.blob }}writeup/proof/short_proofs.tex)
shows that the count is so tight that it forces a column $$x$$ with zeros in the first five positions.
Working from the other end forces a row $$v$$ with zeros after position seven.

Each stage can use only earlier stages. So multiplying by the stage matrix $$A$$ twice pushes the
first possible nonzero entry of $$x$$ from position six to position eight. Now $$v$$ and $$A^2x$$
have no overlap. Their product must be zero. Yet the very same order conditions give

$$v A^2 x = -\int_0^1 \big[t(1-t)(t-\xi)(t-\xi')\big]^2\,dt < 0,$$

where $$\xi$$ and $$\xi'$$ are two of the method’s nodes. With thirteen stages the two sides can
overlap in one more position, and the contradiction disappears. Moenius’s method shows that
thirteen really do suffice.

The [same dimension count]({{ '/lower-bounds/' | relative_url }}) also gives Butcher’s bounds for orders 5,
6 and 7, and a way to recover the key restrictions in his proof for order 8.

## Moenius’s idea for doubling the order

At 11:29 p.m. on December 7, Ketcheson sent Claude a [preprint by Moenius](https://doi.org/10.5281/zenodo.24887326)
and asked for a comparison of the lower bounds. He also asked the agents to find the growth rate for
nonlinear problems. Five minutes later Claude reported that **Moenius had already answered that question too**.

On December 6, a day before the results above, Moenius had proved that the minimum number of stages grows
like $$p^{3/2}$$ for general nonlinear problems. Moenius directed the research, with Codex and Claude
agents writing proofs and separate agents reviewing them independently.

The key to [Moenius’s construction]({{ site.blob }}realization/nonlinear/COMPARISON.md) was to start
with an approximate solution throughout a time step and write an equation for its error. The error is
already small. Terms quadratic in the error are so much smaller that a *linear* correction can roughly
double the order, even when the original equation is nonlinear.

That gave Ketcheson’s agents a use for the linear methods they had just found. By 12:57 a.m. on December 8,
they had [combined the two constructions]({{ site.blob }}realization/nonlinear/PROOF.md), halving the
leading coefficient in the upper bound from $$4/3$$ to $$2/3$$. By 6:09 a.m., they had proved that
methods exist with [19 stages at order 12]({{ '/bounds/?p=12' | relative_url }}) and
[22 at order 13]({{ '/bounds/?p=13' | relative_url }}). Both matched the lower bounds. By lunchtime, ChatGPT had reached order 31 in 116 stages.

## Checking 152 million equations

One [order-22 method]({{ site.blob }}cgpt/order22/README.md) shows how the three efforts came together.
ChatGPT built it for Ketcheson using Moenius’s correction idea and two variants of a
[26-stage construction by Zhang]({{ site.blob }}realization/moderate/explicit2/build20.py) based on
Stepanov’s method.

Order 22 has 152,524,387 equations, one for each rooted tree with at most 22 vertices.
[Zhang’s verification algorithm](https://github.com/dzhang314/RKResearch/tree/a91c79dd9fd9d6f119698d019e304902308a5c7c/ai-generated/research/rk-filtered-exact-order-verification)
lets a checker discard a tree as soon as its contribution can be expressed in terms of others already
kept. The same relations then account for larger trees built from it. For this method, the
[exact check]({{ site.blob }}realization/checks/tools/spancheck/logs/after_corrections/cgpt_s62_p22_exact_P22.log)
evaluated just **1,373 candidates and kept 82**.

## The last stage at order 14

By the morning of December 8, Ketcheson’s agents had also [proved the existence of a 25-stage method
of order 14]({{ site.blob }}realization/checks/order14_nonlinear/CHECK.md). Ruling out 24 stages took
another six days and ten rounds of exchanges between ChatGPT and Claude.

Two Claude agents checked each step separately. Each had to rederive the argument or write its own
program. On December 12, both flagged the same gap in ChatGPT’s argument
([first report]({{ site.blob }}realization/checks/o14_casesplit_a/CHECK.md),
[second report]({{ site.blob }}realization/checks/o14_casesplit_b/CHECK.md)).
Three cases had been dismissed using a computation modulo a single prime.
The danger is easy to see. The equation $$5x=1$$ has no solution modulo 5, yet it has the rational
solution $$x=1/5$$. A [new argument]({{ site.blob }}realization/one_more/order14_24_ialpha_pairs/NOTES.md)
reduced the three cases to 422 candidates and ruled them all out.

On December 14 the team recorded the conclusion. [Order 14 needs exactly 25 stages]({{ '/bounds/?p=14' | relative_url }}),
even for linear time-dependent problems. The [lower bounds through order 13]({{ '/lower-bounds/#lean-formalization' | relative_url }})
have formal proofs in Lean. The [order-14 proof]({{ site.blob }}writeup/order14/sections/sec8_verification.tex)
still awaits formalization and full review by a human expert.

## Verner’s puzzle at order 100
{: #verners-puzzle-at-order-100 }

On December 15, ChatGPT constructed a [769-stage method of order 100]({{ site.blob }}cgpt/order100/README.md)
with rational coefficients. The two ends are easy to see. Working forwards, 380 stages give an
approximation of order 49 throughout the step. Working backwards, a linear method supplies a
360-stage correction based on Moenius’s idea. The two parts need values at 40 points to fit together.
The first part already supplies 11 of them, so the join costs just 29 more evaluations.

The connection with page 7 can be checked directly. With $$b^T$$ denoting the final weights,
Verner’s rows are

$$L^1=b^T,\qquad L^2=b^T A,\qquad L^3=b^T A^2,\qquad \ldots$$

The [code that joins the two parts]({{ site.blob }}cgpt/order100/construct.py#L404-L409) uses the
same repeated integrals as Verner. Computing the rows from the finished method reveals that
**the same 369 columns are zero in every one of the first 51 rows**. Those stages help build the initial
approximation even though their weights cancel out of all 51 rows.

<figure>
  <img src="{{ '/assets/figures/verner.svg' | relative_url }}" alt="Rows of weights in the order-100 method. Stages 2 through 370 have zero weight in rows 1 through 51. In row 52, 251 of those stages acquire nonzero weights.">
  <figcaption>Each column represents one of the 769 stages. Blue marks entries that are nonzero
  modulo 1,000,003. The shaded rectangle shows the zero columns that Verner’s approach
  suggests looking for. In row 52, 251 of those columns have nonzero weights modulo the prime.</figcaption>
</figure>

<details class="math-note" markdown="1">
<summary>How the repeated integrals appear in the code</summary>

For a method of order $$p$$, the row $$L^j=b^T A^{j-1}$$ integrates monomials according to

$$L^j c^k = \int_0^1 \frac{(1-t)^{j-1}}{(j-1)!} t^k\,dt
          = \frac{k!}{(k+j)!},\qquad k+j\le p,$$

where $$c^k$$ denotes componentwise powers of the nodes. The code interpolates on the 40 joining
points. In the function `join`, `quad` integrates the interpolant once. The matrix `W` uses
the moments $$i!\,k!/(i+k+2)!$$, precisely $$i!$$ times the formula above with $$j=i+2$$, for
$$i=0,\ldots,49$$. These weights are ingredients in the full rows of the method.

The [modern construction]({{ site.blob }}realization/nonlinear/build/NOTES.md) allows signed
combinations of stages to integrate polynomials accurately even when the individual stages do not.
The [plotting script]({{ site.blob }}docs/tools/draw_verner.py) computes the rows independently
from the completed tableau.

</details>

<details class="math-note" markdown="1">
<summary>Why the 369 columns vanish exactly</summary>

A weight that vanishes modulo one prime could still be a nonzero rational number. The block
of exact zeros follows from the way the two parts fit together.

In the notation of [Theorem E]({{ site.blob }}realization/nonlinear/build/NOTES.md), the 40 joining
stages are $$M=\{1,371,\ldots,409\}$$. The final 360 stages $$T=\{410,\ldots,769\}$$ form the
correction, with nodes $$X$$ and scaling matrix $$Z=\operatorname{diag}(z)$$. Let $$\nu_j$$ denote
the repeated integral $$\nu_j(P)=\int_0^1(1-t)^{j-1}P(t)\,dt/(j-1)!$$. Write $$w_j=b_2 A_2^{j-1} Z$$, using the reflected
correction matrix and its output row.

For any vector of stage derivatives $$u$$, choose a polynomial $$P$$ of degree at most 49 whose
values at the joining points are $$u_M$$. Define

$$r_j u=\nu_j(P)+w_j\big(u_T-P(X)\big).$$

For $$1\le j\le 51$$ the choice of $$P$$ does not matter. Two choices differ by $$\pi Q$$,
where $$\pi$$ vanishes at the 40 points and $$\deg Q\le9$$. By the scaling
$$Z\pi(X)=\rho$$ and the reflected moment identities (H1–H2) of Theorem E,
$$w_j(\pi Q)(X)=\nu_j(\pi Q)$$.

To see that $$r_j=L^j$$, let $$Y$$ be the predictor polynomial for $$u$$ with zero initial value.
Let $$F_\pi$$ interpolate the discrepancies $$u_M-Y'(c_M)$$. Choosing $$P=Y'+F_\pi$$ gives
$$r_1=b^T$$ by the output formula. For $$Au$$ the polynomial $$Y$$ itself interpolates the joining
values. Substitution of the correction stages gives, for $$j\le50$$,

$$\begin{aligned}
r_j(Au)&=\nu_j(Y)+\nu_{j+1}(F_\pi)\\
       &\quad +w_{j+1}\big(u_T-P(X)\big)\\
       &=r_{j+1}u .
\end{aligned}$$

Here the second term uses the correction’s exact integration of the interpolated discrepancy,
and $$\nu_j(Y)=\nu_{j+1}(Y')$$. Thus the first 51 rows depend only on $$u_M$$ and $$u_T$$.
For any vector supported on stages 2 through 370, take $$P=0$$ and both terms in $$r_j u$$ vanish.

</details>

The [history animation]({{ '/history/' | relative_url }}) shows how suddenly the pace changed
after December 7. The agents used Verner’s technique in two different ways. Paired with Zhang’s
count, it shortened proofs of impossibility. Paired with Moenius’s correction, it helped them
construct methods all the way to order 100.

Order 100 is an existence result. Some coefficients exceed $$10^{1057}$$ in magnitude.
[Rounding them to 185 significant digits]({{ site.blob }}search/solutions/s769_p100_README.md)
left a method of order 2.

Meanwhile, [at order 15]({{ '/bounds/?p=15' | relative_url }}), a single stage still separates the bounds.
A method with 28 stages exists. Can 27 suffice?
