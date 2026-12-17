---
layout: default
title: How human ingenuity and AI came together to understand high-order Runge–Kutta methods
description: For forty years the list of known minimum stage counts stopped at order 8. How three researchers and their AI agents extended it to order 14 in six weeks.
---

<p class="lead">In 1978, numerical analysts could already give a recipe for an explicit
Runge–Kutta method of order 100. Yet as recently as October 2026, no one knew whether
twelve stages would suffice for order 9.</p>

The hard part was pinning down the cost of accuracy. Higher order means the error falls
faster as the time step shrinks. Each stage costs one evaluation of the differential
equation, so saving a single stage saves work at every step. Once someone has found a
method of a given order, how can they tell whether one fewer stage would do?

At order 8, [Jim Verner]({{ site.blob }}figures/history/SOURCES.md) and
[A. R. Curtis](https://doi.org/10.1007/BF02219778) had independently found methods with
eleven stages by 1970. It took until 1985 for [John Butcher to prove that ten could never
suffice](https://doi.org/10.1007/BF01935372). For the next forty years, researchers
[kept finding better methods]({{ '/history/' | relative_url }}), but the list of orders
for which anyone knew the minimum stopped at eight.

At very high orders, even the scale of the cost was a mystery. The classical lower bounds
grew linearly with the order, while the general constructions grew quadratically. At order
100, for example, [Butcher’s 1975 bound](https://doi.org/10.1137/0712025) required
at least 105 stages and [Verner’s 1978 construction](https://doi.org/10.1137/0715051)
guaranteed that 4,655 would suffice.

## Six orders in six weeks

Between November 2 and December 14, 2026, **Marlon Moenius, David K. Zhang and
David I. Ketcheson** settled [every order from 9 through 14]({{ '/bounds/#explicit-methods' | relative_url }}).
Moenius also [proved](https://doi.org/10.5281/zenodo.24887326) that the minimum stage count
grows as $$\Theta(p^{3/2})$$ with the order $$p$$. The exponent lay exactly halfway
between linear and quadratic growth.

The three researchers worked on separate projects, sometimes unaware of what the others
had already achieved. All three used AI agents on both sides of the problem. While one
agent searched for a method, another could try to prove that no such method existed.
Other agents checked the arguments independently.

Where the agents went next depended in part on what the researchers asked them to read.
In Ketcheson’s project, a proof by Zhang suggested a way to rule out whole families
of methods. A preprint by Moenius showed how to turn a result for linear equations
into a construction for nonlinear ones. And a few pages of handwritten notes from a
conversation with Verner may have helped the agents see the connection between the two.

## The proof that already existed
{: #an-unexpected-rediscovery }

Ketcheson’s project began with the question about twelve stages. Back in 2009,
Sergey Khashin had [found a 13-stage method of order 9 numerically](https://math.ivanovo.ac.ru/dalgebra/Khashin/articles/2010_08_Khashin_RK_prelim.pdf).
On November 2, 2026, Moenius published [a different 13-stage method](https://doi.org/10.5281/zenodo.23874041)
whose algebraic coefficients made it possible to [verify all 486 equations exactly]({{ site.blob }}verify_moenius13.py).
When Moenius told Ketcheson about the method, Ketcheson knew that thirteen stages would
work. He didn’t know about Zhang’s repository, where the proof that twelve were impossible
was already public.
{: #moenius-and-zhang-settle-order-9 }

On December 2 Ketcheson asked Claude (Opus 5.5) and
ChatGPT (GPT-6.2 Astra) to try to construct a twelve-stage method while also looking for a
proof of impossibility. [One search]({{ site.blob }}search/quadstruct_ns/README.md) removed a stage from
Moenius’s method in nine different ways and tried to recover order 9 from 10,000 starting
points each time. All 90,000 attempts failed. On December 4 an
[argument from ChatGPT]({{ site.blob }}cgpt/right-cut-proof-A.md), [checked by Claude]({{ site.blob }}analysis/proof/CHECK_A.md),
helped rule out every twelve-stage method.

Two consecutive entries in the [research log]({{ site.blob }}FINDINGS.md) capture the surprise
that followed. Entry 30 announces an 18-stage method of order 11. In entry 31 the agent
formalizing the order-9 proof reports finding [Zhang’s repository](https://github.com/dzhang314/RKResearch).

The [first snapshot of Zhang’s archive](https://github.com/dzhang314/RKResearch/tree/b7967d90d/ai-generated/lower-bounds),
dated November 23, already ruled out twelve stages at order 9 over the reals. By the end of
November, Zhang and his agents had proved that [Misha Stepanov’s 15 stages at order 10](https://doi.org/10.1553/etna_vol63s609)
were necessary. At order 11 they had both a **17-stage method and a proof that 17 was the
minimum**. Ketcheson’s team [checked Zhang’s proofs]({{ site.blob }}lean/ZHANG_CHECK.md)
for [order 9](https://github.com/dzhang314/RKResearch/blob/d325941d905e530e22816382d7b6d726466a42ed/ai-generated/lean/RKCert/ERKOrderNineOrderedComplete.lean)
and [order 11](https://github.com/dzhang314/RKResearch/tree/d325941d905e530e22816382d7b6d726466a42ed/ai-generated/palomar/erk11)
in Lean, a program that verifies each logical step.

Zhang’s archive also contained [constructions through order 20](https://github.com/dzhang314/RKResearch/tree/main/ai-generated/upper-bounds).
Ketcheson’s agents had just learned how much work it could take to move up even one order.

## What the agents had learned from Stepanov
{: #stepanovs-construction }

Their starting point for order 11 was Stepanov’s fifteen-stage method of order 10.
To *run* the method, each stage has to wait for the earlier stages it uses. To *design*
it, Stepanov could start with the final weights and work backwards.

Both directions are visible in [Figure 4.1 of Stepanov’s paper](https://etna.ricam.oeaw.ac.at/vol.63.2025/pp609-626.dir/pp609-626.pdf#page=7).
In the upper left corner of the coefficient table, Stepanov builds up the accuracy of the early
stages. In the lower right, he works backwards from a six-point Lobatto quadrature rule, pairing
stages at the same time so their errors can cancel. By [page 621](https://etna.ricam.oeaw.ac.at/vol.63.2025/pp609-626.dir/pp609-626.pdf#page=13)
a single equation remains. A row from one end and a column from the other must have zero dot
product, $$d_4 q_3=0$$. Stepanov makes them fit by choosing the time of stage 6.

On December 3 the agents
[adapted the design to search for order 11]({{ site.repo }}/blob/311babb5f52009f353304af57c6bc7aca55fb8a1/search/hi/README.md?plain=1#L28-L43).
The next day, in one of several attempts, an agent [used Stepanov’s equations (5.6)–(5.8)]({{ site.repo }}/blob/4c6e1ba7b73eb931af78b3e63e0ad68c2b6386e0/FINDINGS.md?plain=1#L178-L185)
to work backwards through five columns of a proposed 19-stage method. That still
left two equations in two unknowns and a reduction to check. Even armed with a complete
example, the agents were working out how to fit the pieces together afresh for each design.

## Jim Verner’s jigsaw puzzle
{: #jim-verners-jigsaw-puzzle }

During coffee breaks at [ANODE 2023](https://www2.mathematik.uni-halle.de/anode2023/) in
Auckland, Verner told Ketcheson how he designed his methods. He called it a “jigsaw puzzle.”
He would start at both ends, put some pieces in place and then work out how to make them fit
together in the middle. Ketcheson took notes by hand.

Early on December 7, 2026, Ketcheson asked ChatGPT to look through his papers and research
notes for promising directions. ChatGPT singled out the notes from Auckland and wrote
a [brief for another agent]({{ site.blob }}cgpt/rk-realization.md). At 6:48 that morning,
Ketcheson sent Claude the notes and asked which questions Zhang had already answered.
{: #the-turning-point-on-december-7 }

In the first five days of Ketcheson’s project, the highest order the agents had certified
was 11. **About thirty hours after seeing the notes, they had reached
[order 31]({{ site.blob }}cgpt/order31/README.md).** By December 15 they had
[an order-100 method with 769 stages](#verners-puzzle-at-order-100).

<figure id="progress">
  <a href="{{ '/assets/figures/progress.svg' | relative_url }}">
    <img src="{{ '/assets/figures/progress.svg' | relative_url }}" width="880" height="616" alt="In the 72 hours before December 7 at 06:48, Ketcheson’s team reached order 11 for certified methods and order 9 for sharp lower bounds. The lower bounds reached order 13 on December 7 and the methods reached order 31 on December 8.">
  </a>
  <figcaption>In the 72 hours before Ketcheson sent the notes to Claude, his team certified
  a method at one order above 10. In the next 72 hours it added <strong>20 more orders</strong>,
  all on December 8. The lower bounds advanced first, with four new sharp bounds on December 7.</figcaption>
</figure>

<details class="math-note" markdown="1">
<summary>What counts as progress?</summary>

Each step marks a new highest order for **Ketcheson’s team**. Moenius and Zhang had already
obtained several of these results independently. The top plot counts a method for general nonlinear
problems once the team has exact coefficients or a proof of existence. It excludes numerical
candidates and formulas that give a stage count for arbitrary order. By the afternoon of December 8
the team had filled in every order from 12 through 31.

The lower plot counts proofs using only the conditions for linear systems. A bound counts as
sharp if it matches the [minimum now known]({{ '/bounds/' | relative_url }}). At orders 12 and 13
the matching methods came the next morning.

Each date marks 06:48 at KAUST. The dashed line marks the moment Ketcheson sent the notes to
Claude. ChatGPT had already singled them out earlier that morning. The [plotting script]({{ site.blob }}docs/tools/draw_progress.py)
uses the [project log]({{ site.blob }}figures/history/events.csv) and the earlier proof commits
for [order 10]({{ site.repo }}/commit/e1bb6b9d2ee2b3c2efa104c1210f96782f1a3c56) and
[order 11]({{ site.repo }}/commit/5b7a98301002c2d46c5b63c1619eddbecadb2416).
These times show when results were recorded. The ideas may have come earlier.

</details>

### Page 7 of the Auckland notes

The agents had already worked from both ends in [Stepanov’s construction](#stepanovs-construction).
**What could a few handwritten pages have added?** A clue lies in ChatGPT’s brief.
It suggested starting with the outputs a method had to produce and asking how few
stages could produce them. It pointed in particular to the rows of weights on page 7.

The first row gives the weights $$b^T$$ that combine the stage derivatives to advance the
solution by one step. The next row gives the weights for integrating twice,
the third for integrating three times, and so on. If $$A$$ is the matrix of stage coefficients,
the rows are

$$L^1=b^T,\qquad L^2=b^T A,\qquad L^3=b^T A^2,\qquad \ldots$$

Given a method, it takes just a few matrix multiplications to find those rows.
**Verner chose the rows first.** He picked the sampling points and worked out weights that
integrate polynomials exactly. By leaving whole columns of zeros in these rows, he gave himself
room to design the early stages while he worked backwards to recover the last ones.
In a [paper submitted in 1976](https://doi.org/10.1137/0715051), he used four such rows to
recover the last three stages. The idea was already fifty years old when ChatGPT came across it.

<details class="math-note" markdown="1">
<summary>Where the name “jigsaw puzzle” appears in print</summary>

[Colin Macdonald’s 2003 thesis, §4.2](https://personal.math.ubc.ca/~cbm/mscthesis/cbm-mscthesis.pdf#page=55)
preserves the name. Halfway through a [worked example](https://personal.math.ubc.ca/~cbm/mscthesis/cbm-mscthesis.pdf#page=58),
Macdonald moves to the bottom right corner of the coefficient table and works back to the left.

His [reference Ver82](https://personal.math.ubc.ca/~cbm/mscthesis/cbm-mscthesis.pdf#page=97)
gives the title of Verner’s unpublished July 1982 seminar manuscript as *Deriving explicit methods
or how to solve hard jigsaw puzzles*. Verner’s [bibliography](https://ftp.math.utah.edu/pub/bibnet/authors/v/verner-jim-hamilton.html#:~:text=Deriving%20Explicit%20Methods)
lists a 44-page text for the same seminar under the shorter title *Deriving explicit methods*.
He [cited it in 1990](https://doi.org/10.1137/0727076) as a report from Queen’s University in
Kingston, Ontario. The construction itself can be read in §3 of his 1978 paper.

</details>

The connection with [Stepanov’s fifteen stages](https://doi.org/10.5281/zenodo.15429897)
becomes visible as soon as one computes Verner’s rows. Stages 2 through 6 help build the
later stages, yet **all five have zero weight in each of the first five rows**. Grouping
the other stages by sampling point gives exactly the weights Verner would prescribe for
repeated integration.

<figure>
  <img src="{{ '/assets/figures/stepanov.svg' | relative_url }}" alt="Nonzero weights in Stepanov’s 15-stage method. Stages 2 through 6 have zero weight in rows 1 through 5. Stages 4, 5 and 6 acquire nonzero weights in row 6.">
  <figcaption>Stepanov’s order-10 method, equation (5.10). Blue cells are nonzero in exact
  arithmetic. The same pattern of empty columns reappears on a much larger scale at
  <a href="#verners-puzzle-at-order-100">order 100</a>.</figcaption>
</figure>

<details class="math-note" markdown="1">
<summary>How Stepanov’s node pairs recover Verner’s weights</summary>

Let $$\theta$$ be one of the six Lobatto nodes and $$w_\theta$$ its quadrature weight.
For each $$k=0,\ldots,4$$ the [exact calculation]({{ site.blob }}docs/tools/draw_stepanov.py) gives

$$\sum_{i:\,c_i=\theta}(b^T A^k)_i = w_\theta\frac{(1-\theta)^k}{k!}.$$

Grouping matters. In Stepanov’s example, stages 7 and 8 both have zero final weight,
yet both have nonzero weights in $$b^T A^2$$. Their partners are stages 13 and 14, respectively.

There is a short explanation. Once columns 2–6 vanish, only the six Lobatto nodes can contribute
to each row. The order-10 conditions determine its moments through degree $$9-k$$, since

$$b^T A^k c^m=\int_0^1 \frac{(1-t)^k}{k!}t^m\,dt,\qquad k+m\le9.$$

For $$k\le4$$ this includes degrees 0 through 5, enough to determine all six grouped weights
uniquely. The Lobatto rule integrates polynomials through degree 9, so the weights on the
right of the first formula give precisely those moments.

</details>

## When the pieces cannot fit

Within minutes of receiving the notes, Claude had recognized
[Verner’s orthogonality relations](https://doi.org/10.1016/S0168-9274%2896%2900041-4).
Stepanov’s last equation is one such relation. The column records an
error in the stages and the row determines how it affects the result. A zero dot product
means the error cancels.

Stepanov had asked how to make that product vanish. To rule out a method, the agents
could ask how many such products could vanish at once. They had already begun
[adapting a counting argument from Zhang]({{ site.blob }}cgpt/caterpillar-three-halves-bound.md)
the previous day. The principle is simple. Each stage gives the vectors one coordinate,
so six independent columns and seven independent rows orthogonal to all six would
require at least thirteen stages.

At order 9 the count alone gave twelve. But **with exactly twelve stages, neither end
had any room to spare**. That observation led to a much shorter proof. On December 4,
the agents had used [computer algebra on twelve polynomial systems]({{ site.blob }}analysis/proof/CHECK_A.md).
Now, over the reals, the decisive step came down to one row, one column and the sign
of an integral.

For a hypothetical twelve-stage method, the [short proof]({{ site.blob }}writeup/proof/short_proofs.tex)
uses the count at one end to force a column $$x$$ with zeros in the first five positions.
Working from the other end forces a row $$v$$ with zeros after position seven.

Since each stage can use only earlier stages, multiplying by $$A$$ twice pushes the first
possible nonzero entry of $$x$$ from position six to position eight. Now $$v$$ and $$A^2x$$
have no overlap, so their dot product must be zero. Yet the order conditions give

$$v A^2 x = -\int_0^1 \big[t(1-t)(t-\xi)(t-\xi')\big]^2\,dt < 0,$$

where $$\xi$$ and $$\xi'$$ are two of the method’s nodes. The contradiction rules out
twelve stages. With thirteen there is room for the two sides to overlap, and Moenius’s
method shows that thirteen suffice.

The same count [simplified proofs at lower orders too]({{ '/lower-bounds/' | relative_url }}).
At order 9, though, one feature of the original proof survived the simplification. Of the
486 equations, the agents used only the 256 needed for linear systems $$y'=M(t)y$$.
Even a method designed solely for those simpler problems would need all thirteen stages.
How far would the agreement last?

The first test in [Ketcheson’s plan for December 7]({{ site.blob }}realization/PLAN.md)
was order 10. By midmorning the linear conditions alone had recovered Zhang’s bounds
at orders 10 and 11.
By evening they required at least 19 stages at order 12 and 22 at order 13. To settle those
two orders, the agents still needed methods that achieved those counts on nonlinear problems.

## Moenius’s idea for doubling the order

By 11:13 that night the agents had proved a
[joining theorem]({{ site.repo }}/blob/a73889f08f197a26f18c9d82c2200488b912e517/realization/quadratic/construct/NOTES.md?plain=1#L67-L84).
Three days earlier they had been solving for five columns of a particular order-11 method.
Now they could design two blocks of stages independently and join them at any order,
provided each block could reproduce the required polynomials. There was one catch.
The theorem applied only to linear systems.

<details class="math-note" markdown="1">
<summary>How the proofs and constructions unfolded on December 7</summary>

Times in the [project record]({{ site.blob }}figures/history/SOURCES.md) are local to KAUST.

| December 7 | Results recorded by Ketcheson’s team |
|---|---|
| 08:39 | The linear conditions alone [require 15 stages at order 10]({{ site.blob }}realization/cat10_theory/NOTES.md). |
| 09:56 | A [bound for orders 11 and above]({{ site.blob }}realization/order11/PROOF.md) gives 17 stages at order 11. |
| 16:15 | The linear conditions require [at least 19 stages at order 12]({{ site.blob }}realization/order12/README.md), matching Zhang’s bound for general problems. |
| 20:13 | The [new count]({{ site.blob }}realization/growth/PROOF.md) gives at least 22 stages at order 13 and 24 at order 14. |
| 21:11 | A [lower bound]({{ site.blob }}realization/superlinear/PROOF.md) grows like $$p^{3/2}$$ with the order $$p$$. |
| 22:40 | A [construction for linear systems]({{ site.blob }}realization/quadratic/lower/NOTES.md) achieves the same growth rate. |
| 23:13 | A [general joining theorem]({{ site.repo }}/blob/a73889f08f197a26f18c9d82c2200488b912e517/realization/quadratic/construct/NOTES.md?plain=1#L67-L84) shows how to build two blocks of stages separately and fit them together for linear problems. |

</details>

In that setting, the agents had proved that the minimum stage count grows like
$$p^{3/2}$$ with the order $$p$$. Could the extra conditions for nonlinear problems force
it to grow faster? At 11:29 p.m. Ketcheson put that question to the agents and sent Claude a
[preprint by Moenius](https://doi.org/10.5281/zenodo.24887326)
to compare the lower bounds.

Five minutes later Claude reported that, for the second time in a week, the answer was
already public. **Moenius had proved the same growth rate for general nonlinear problems
the day before.** He had directed Codex and Claude agents to develop the arguments
and other agents to review them independently. Working with different inputs and outputs, Moenius had even proved
[essentially the same joining rule]({{ site.blob }}realization/nonlinear/COMPARISON.md)
as Ketcheson’s agents.

Moenius saw how to put a linear method to work on a nonlinear equation. Suppose the first
stages have traced an approximate solution through the step. At any point on that curve,
compare its slope with the slope the differential equation prescribes. The discrepancy
drives an equation for the error. The error is already small, so its square is smaller still.
Up to roughly twice the original order, the terms involving that square can be dropped.
**What remains is a linear equation for the correction.**

That was precisely the problem Ketcheson’s team had spent the day learning to solve.
By 12:57 a.m. on December 8 the agents had [combined their construction with Moenius’s]({{ site.blob }}realization/nonlinear/PROOF.md),
cutting the leading term in his upper bound from $$\tfrac43 p^{3/2}$$ to $$\tfrac23 p^{3/2}$$.
Early that morning they certified methods for general nonlinear problems with [19 stages at order 12]({{ '/bounds/?p=12' | relative_url }})
and [22 at order 13]({{ '/bounds/?p=13' | relative_url }}). Both matched the previous evening’s
lower bounds. By lunchtime ChatGPT had [reached order 31]({{ '/history/' | relative_url }}).

## Why order 14 took longer
{: #the-last-stage-at-order-14 }

How could the agents certify a method of order 31 while the minimum at order 14 was
still unknown? Checking one construction, even one with millions of equations, can be
much easier than ruling out every possible alternative.

<details class="math-note" id="checking-152-million-equations" markdown="1">
<summary>How Zhang’s algorithm checked a method with 152 million equations</summary>

One [order-22 method]({{ site.blob }}cgpt/order22/README.md) brings all three projects together.
ChatGPT built it for Ketcheson using Moenius’s correction and two variants of
[Zhang’s 26-stage construction]({{ site.blob }}realization/moderate/explicit2/build20.py)
based on Stepanov’s method. Zhang also supplied the way to check it.

Order 22 has 152,524,387 equations, one for each rooted tree with at most 22 vertices.
[Zhang’s verification algorithm](https://github.com/dzhang314/RKResearch/tree/a91c79dd9fd9d6f119698d019e304902308a5c7c/ai-generated/research/rk-filtered-exact-order-verification)
lets a checker discard a tree as soon as its contribution can be expressed in terms of others already
kept. The same relations then account for larger trees built from it. For this method, the
[exact check]({{ site.blob }}realization/checks/tools/spancheck/logs/after_corrections/cgpt_s62_p22_exact_P22.log)
evaluated just **1,373 candidates and kept 82**.

</details>

On December 8 the agents already had [a method with 25 stages]({{ site.blob }}realization/checks/order14_nonlinear/CHECK.md)
and a lower bound of 24. At 24 stages the rows and columns would have to fit so tightly that
only a few patterns were possible. Ruling them all out took six days and ten rounds of
exchanges between ChatGPT and Claude.

Two Claude agents checked each step separately, each under instructions to rederive
the argument or write its own program. On December 12 their reports
([first check]({{ site.blob }}realization/checks/o14_casesplit_a/CHECK.md),
[second check]({{ site.blob }}realization/checks/o14_casesplit_b/CHECK.md)) identified the same gap.
ChatGPT had dismissed three cases on the strength of a computation modulo a single prime.
Even the equation $$5x=1$$ shows the danger. It has no solution modulo 5, yet
$$x=1/5$$ solves it over the rationals.
A [new argument]({{ site.blob }}realization/one_more/order14_24_ialpha_pairs/NOTES.md)
reduced the three cases to 422 candidates and ruled them all out.

On December 14 the team recorded the answer. [Order 14 needs 25 stages]({{ '/bounds/?p=14' | relative_url }}),
even for linear systems with time-dependent coefficients. **From order 9 through order 14,
the extra conditions for nonlinear problems had never cost a single additional stage.** The [lower bounds through order 13]({{ '/lower-bounds/#lean-formalization' | relative_url }})
have formal proofs in Lean. The [order-14 proof]({{ site.blob }}writeup/order14/sections/sec8_verification.tex)
still awaits formalization and full review by a human expert.

## Verner’s puzzle at order 100
{: #verners-puzzle-at-order-100 }

The next minimum is still out of reach. At [order 15]({{ '/bounds/?p=15' | relative_url }})
a method with 28 stages exists, and 27 might suffice. Yet by December 15, just one day
after settling order 14, ChatGPT had built [a method of order 100]({{ site.blob }}cgpt/order100/README.md)
with rational coefficients.

The two ends of Verner’s puzzle are easy to see. The first 380 stages trace an approximate
solution of order 49 throughout the step. Working backwards from the desired answer gives
a 360-stage linear method for Moenius’s correction. To join the two blocks, the correction
needs evaluations at 40 points on the approximate solution. The first block already
supplies 11 of them. That leaves 29 more evaluations, for a total of **380 + 29 + 360 = 769
stages**.

That brings the [bounds at order 100]({{ '/bounds/?p=100' | relative_url }}) much closer
together. At least 351 stages are necessary, and 769 suffice. The exact minimum remains
open. The new method’s cancellations are too delicate for everyday numerical work.
Some coefficients exceed $$10^{1057}$$ in magnitude, and
[rounding them to 185 significant digits]({{ site.blob }}search/solutions/s769_p100_README.md)
left a method of order 2.

To see the connection with Auckland, look at [the code that joins the two blocks]({{ site.blob }}cgpt/order100/construct.py#L404-L409).
It uses the repeated integrals from page 7. Compute Verner’s rows from the finished method,
just as for [Stepanov’s order-10 example](#stepanovs-construction), and the same blank
rectangle appears. This time it spans **369 columns and 51 rows**.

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

Would the agents have got here from Stepanov’s paper alone? The record can’t settle
that. But there is a clue in the question they asked on December 7. Verner’s notes seem
to have helped them see that they could **prescribe what the two ends had to do and
ask how much freedom that left in the middle**.

At order 9, with twelve stages, the two ends left no room for a solution. At order 100,
nearly half the stages help build the approximation without appearing in any of the
first 51 rows. That is the space Verner knew how to leave blank.
