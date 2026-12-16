---
layout: default
title: About this site
description: What this site covers, where its results come from, their status, and how to cite them.
---

This site collects the best known results on the least number of stages of Runge–Kutta methods of a given order:
lower bounds, the methods with the fewest stages known, constructions for every order, and related classes of
methods. The data are as of {{ site.data.bounds.as_of }}. The site is maintained by David I. Ketcheson (King
Abdullah University of Science and Technology).

## Sources and status

Results published up to 2025 are cited with their authors; full references for every bound are in
[`stage_bounds.md`]({{ site.blob }}stage_bounds.md). The results from 2026 are not yet peer reviewed. They come from
three sources:

- M. Moenius: a 13-stage method of order 9 with exact coefficients
  ([doi:10.5281/zenodo.23874041](https://doi.org/10.5281/zenodo.23874041)), and the theorem that the number of
  stages grows like \\(p^{3/2}\\) ([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)).
- D. K. Zhang: [RKResearch](https://github.com/dzhang314/RKResearch), including a 17-stage method of order 11 with a
  Lean proof, and [RungeKuttaToolKit.jl](https://github.com/dzhang314/RungeKuttaToolKit.jl) for evaluating order
  conditions.
- high-order-RK-AI ([github.com/ketch/high-order-RK-AI]({{ site.repo }})): most of the other results from 2026 on
  this site. They were obtained with AI agents (mainly Claude, with some proofs and constructions by ChatGPT),
  directed by David I. Ketcheson. Most were checked by separate agents, and not all of them have been read by a
  person. Each "details" link on this site leads to the record of the result in that repository, which names the
  files with the proof and the coefficients and says how the result was checked.

Ketcheson, Zhang and Moenius plan to publish their results together.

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

## License

The programs and data of high-order-RK-AI are under the BSD 2-clause license
([`LICENSE`]({{ site.blob }}LICENSE)). Material by others keeps its own license; see
[`THIRD_PARTY.md`]({{ site.blob }}THIRD_PARTY.md).
