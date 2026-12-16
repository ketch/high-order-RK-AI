---
layout: default
title: Construction of Runge–Kutta methods with the fewest possible stages
---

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
<p>Results from 2026 are not yet peer reviewed. The page <a href="{{ '/about/' | relative_url }}">About</a> says
where they come from and how to cite them.</p>
</div>

Want to

- [Nerd out with an interactive chart and table of all the bounds?]({{ '/bounds/' | relative_url }})
- [Understand the structure of very high order methods?]({{ '/structure/' | relative_url }})
- [See an animation of the history of what was known on this topic?]({{ '/history/' | relative_url }})
- [Learn how the lower bounds are proved?]({{ '/lower-bounds/' | relative_url }})
- [See a detailed list of constructed methods?]({{ '/methods/' | relative_url }})
- [Know more about this site?]({{ '/about/' | relative_url }})

## How to cite

Cite results from their original sources. For a result of high-order-RK-AI, cite the repository with the commit you
used, and the number of the result in its record [`FINDINGS.md`]({{ site.blob }}FINDINGS.md), for example:

```bibtex
@software{ketcheson2026stages,
  author  = {Ketcheson, David I.},
  title   = {How many stages does a {Runge--Kutta} method of order $p$ need?
             {Lower} bounds, methods and proofs},
  year    = {2026},
  url     = {https://github.com/ketch/high-order-RK-AI},
  note    = {Commit <hash>, accessed <date>}
}
```

The metadata are in [`CITATION.cff`]({{ site.blob }}CITATION.cff).
