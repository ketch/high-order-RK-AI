---
layout: default
title: Construction of Runge–Kutta methods with the fewest possible stages
---

# Construction of Runge–Kutta methods with the fewest possible stages

<p class="lead">The construction of high-order explicit Runge–Kutta methods with as few stages as possible is a
notoriously difficult problem. An explicit Runge–Kutta method of order \(p\) has to satisfy one polynomial equation
for every rooted tree with at most \(p\) vertices: 486 equations at order 9, 53,272 at order 14, about
\(7.8\times10^{43}\) at order 100. John Butcher proved the best lower bounds for orders up to 8, and he with several
others (among them Verner, Hairer, Cooper, Curtis, Ono, Khashin, Feagin, Zhang, and Stepanov) provided methods of
orders up to 14, constructed by hand or by numerical search. Recently (in late 2026), dramatic advances have been made by David Zhang, Marlon Moenius, and myself using AI agents.
These pages show and describe the best known results at each order, along with some universal bounds.</p>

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

## On this site

- [Bounds]({{ '/bounds/' | relative_url }}): interactive chart and tables of all bounds, with sources.
- [Lower bounds]({{ '/lower-bounds/' | relative_url }}): what the proofs use, and the main steps.
- [Methods]({{ '/methods/' | relative_url }}): how the methods were found and proved to exist, and where to download them.
- [Structure]({{ '/structure/' | relative_url }}): patterns in the methods with the fewest stages, in five figures.
- [Other classes]({{ '/other-classes/' | relative_url }}): parallel methods, effective order, Runge–Kutta–Nyström
  methods, methods with nonnegative coefficients.
- [History]({{ '/history/' | relative_url }}): the bounds from Kutta (1901) to now, as an animation.
- [Key results]({{ '/results/' | relative_url }}) and [About]({{ '/about/' | relative_url }}).
