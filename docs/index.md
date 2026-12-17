---
layout: default
title: "Construction of Runge–Kutta methods with the fewest possible stages"
---

<h1>How many stages does a Runge–Kutta method need?</h1>

<p class="lead">For more than forty years, the minimum number of stages required by an explicit Runge–Kutta method
was known only through order eight. In November and December 2026, a series of AI-assisted discoveries extended this
knowledge through order fourteen. We now know that an explicit method of order 14 requires exactly 25 stages, that
the minimum number of stages grows as \(\Theta(p^{3/2})\), and that methods of order 100 can be constructed with
769 stages.</p>

<figure>
  <a href="{{ '/bounds/' | relative_url }}" title="Explore the bounds"><img src="{{ '/assets/figures/stage_bounds.svg' | relative_url }}" alt="Lower bounds and the best known numbers of stages of explicit Runge–Kutta methods of orders 1 to 41"></a>
  <figcaption>Lower bounds (blue) and the methods with the fewest stages known (orange) for explicit Runge–Kutta
  methods of orders 1 to 41. The top axis gives the number of order conditions.</figcaption>
</figure>

<p class="cta"><a class="button" href="{{ '/bounds/' | relative_url }}">Explore the bounds</a>
<span class="muted small">the source of every point, orders up to 100, and diagonally implicit methods</span></p>

## Six orders in six weeks

<figure>
  <img src="{{ '/assets/figures/before_after.svg' | relative_url }}" alt="Two charts of the number of stages of explicit Runge–Kutta methods of orders 1 to 40. Before November 2026 the minimum was known up to order 8, and at order 40 the bounds were 45 and 665 stages. Now the minimum is known up to order 14, and at order 40 the bounds are 106 and 180 stages.">
  <figcaption>What changed: the lower bounds and the best methods known at orders 1 to 40 just before November 2026
  (left) and now (right), on the same scale. The values at order 40 are written at the right end of each chart.
  The dates of all results are in the <a href="{{ '/history/' | relative_url }}">history animation</a>.</figcaption>
</figure>

Marlon Moenius found an exact 13-stage method of order 9. David K. Zhang proved that 12 stages were
impossible. David I. Ketcheson learned of Zhang’s proof only after his own AI agents had found another one.

The agents had already adapted Misha Stepanov’s order-10 construction when Ketcheson shared his
notes from coffee breaks with Jim Verner at ANODE 2023 in Auckland. In the next thirty hours,
the highest order they had reached with an exact method went from 11 to 31.

[How human ingenuity and AI came together to understand high-order Runge–Kutta methods]({{ '/ai/' | relative_url }}).

<p>The construction of high-order explicit Runge–Kutta methods with as few stages as possible is a notoriously
difficult problem. An explicit Runge–Kutta method of order \(p\) has to satisfy one polynomial equation for every
rooted tree with at most \(p\) vertices: 486 equations at order 9, 53,272 at order 14, about
\(7.8\times10^{43}\) at order 100. John Butcher proved the best lower bounds for orders up to 8, and he with
several others (among them Verner, Hairer, Cooper, Curtis, Ono, Khashin, Feagin, Zhang, and Stepanov) provided
methods of orders up to 14, constructed by hand or by numerical search. These pages show and describe the best
known results at each order, along with some universal bounds.</p>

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
