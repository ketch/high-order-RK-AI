---
layout: default
title: How many stages does a Runge–Kutta method of order p need?
---

# How many stages does a Runge–Kutta method of order $$p$$ need?

<p class="lead">An explicit Runge–Kutta method of order \(p\) has to satisfy one polynomial equation for every rooted
tree with at most \(p\) vertices: 486 equations at order 9, 53,272 at order 14, about \(7.8\times10^{43}\) at order 100.
This project looks for the smallest number of stages \(s\) for which these equations can be solved, by proving
lower bounds and by constructing methods with as few stages as possible.</p>

<div class="headline">
  <div><span class="big">19, 22, 25</span><span class="what">stages: the minimum for explicit methods of orders 12, 13 and 14, now known exactly</span></div>
  <div><span class="big">orders 9–41</span><span class="what">explicit methods with the fewest stages known; at orders 12–41 found or constructed in this project</span></div>
  <div><span class="big">\(\sim p^{3/2}\)</span><span class="what">growth of the minimum number of stages (a theorem of M. Moenius; separate proofs and a construction here)</span></div>
  <div><span class="big">769</span><span class="what">stages: an explicit method of order 100 with rational coefficients</span></div>
</div>

<figure>
  <img src="{{ '/assets/figures/stage_bounds.svg' | relative_url }}" alt="Lower bounds and the best known numbers of stages of explicit Runge–Kutta methods of orders 1 to 41">
  <figcaption>Lower bounds (blue) and the methods with the fewest stages known (orange) for explicit Runge–Kutta
  methods of orders 1 to 41. The top axis gives the number of order conditions. An
  <a href="{{ '/bounds/' | relative_url }}">interactive version</a> gives the source of every point, and covers
  orders up to 100 and diagonally implicit methods.</figcaption>
</figure>

<div class="note">
<p><strong>Status.</strong> Nothing here is peer reviewed. Most of the programs, proofs and notes were written by
AI agents (mainly Claude, with some proofs and constructions by ChatGPT), directed by David I. Ketcheson. Most
results were checked by separate agents, and not all of them have been read by a person.
The page <a href="{{ '/about/' | relative_url }}">About</a> says how the work was done and checked.</p>
</div>

## Main results

- **The minimum is known up to order 14.** Explicit methods of orders 12, 13 and 14 need exactly 19, 22 and 25
  stages. The lower bounds hold over every field of characteristic 0 and use only the conditions for linear
  problems \\(y' = M(t)y\\); the methods have real algebraic coefficients, and their existence is proved by hand
  together with ball or interval arithmetic. Before this project the smallest published methods of orders 12 and 14
  had 25 and 35 stages (T. Feagin).
- **The fewest stages known at every order from 12 to 41.** For example 31, 47, 100 and 187 stages at orders 16, 20,
  30 and 41, all with exact coefficients or a proof that an exact method exists. At orders 39, 40 and 41 they are the
  first methods known to us.
- **Lower bounds at every order.** For example at least 30 stages at order 16, 42 at order 20 and 106 at order 40;
  in general about \\(0.236\,p^{3/2}\\) for large \\(p\\).
- **A construction for every order.** Explicit methods with rational coefficients and at most
  \\(\lfloor \tfrac23 p^{3/2} + 3p \rfloor\\) stages exist for every \\(p \ge 3\\); stored methods of orders 50, 60
  and 100 have 266, 348 and 769 stages.
- **Diagonally implicit (DIRK) methods.** The minimum over the real numbers is 20 stages at order 14 and 23 at order
  15; methods with existence proved at orders 16 and 17, numerical ones up to order 22.

The page [Bounds]({{ '/bounds/' | relative_url }}) has the full tables, and
[Key results]({{ '/results/' | relative_url }}) a selection of the other results with links to how each was checked.

## People and earlier work

David I. Ketcheson started this work after Marlon Moenius shared surprising new results with him. Moenius proved
that the minimum number of stages grows like \\(p^{3/2}\\)
([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)) and constructed a 13-stage method of
order 9 with exact coefficients ([doi:10.5281/zenodo.23874041](https://doi.org/10.5281/zenodo.23874041)).
D. K. Zhang had many strong results on this problem before this project started; his repository
[RKResearch](https://github.com/dzhang314/RKResearch) has, among others, the 17-stage method of order 11 and the
DIRK methods of orders 12 and 13 listed here, and some of its current results may supersede some given here. The
15-stage method of order 10 is due to M. Stepanov (ETNA 63, 2025), and the first 13-stage method of order 9 to
S. Khashin (2009). Ketcheson, Zhang and Moenius plan to publish their results together.

## On this site

- [Bounds]({{ '/bounds/' | relative_url }}): interactive chart and tables of all bounds, with sources.
- [Lower bounds]({{ '/lower-bounds/' | relative_url }}): what the proofs use, and the main steps.
- [Methods]({{ '/methods/' | relative_url }}): how the methods were found and proved to exist, and where to download them.
- [Structure]({{ '/structure/' | relative_url }}): patterns in the methods with the fewest stages, in five figures.
- [Other classes]({{ '/other-classes/' | relative_url }}): parallel methods, effective order, Runge–Kutta–Nyström
  methods, methods with nonnegative coefficients.
- [History]({{ '/history/' | relative_url }}): the bounds from Kutta (1901) to now, as an animation.
- [Key results]({{ '/results/' | relative_url }}) and [About]({{ '/about/' | relative_url }}).
