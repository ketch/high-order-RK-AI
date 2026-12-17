---
layout: default
title: History
description: How the bounds on the number of stages of explicit Runge–Kutta methods developed from 1901 to 2026, as an animation.
---

<figure>
  <video controls preload="metadata" poster="{{ '/assets/history/still_final.png' | relative_url }}">
    <source src="{{ '/assets/history/stage_bounds_history.mp4' | relative_url }}" type="video/mp4">
  </video>
  <figcaption>The bounds on the number of stages of explicit Runge–Kutta methods of orders 1 to 100, from 1901 to
  2026-12-15. Each frame shows only what was known at its date: lower bounds (blue), methods whose existence is
  proved (orange) and numerical methods (green). Dashed lines are bounds given by formulas for every order. The
  results of high-order-RK-AI (2026) are labeled by the AI model used: “Opus 5.5” for Claude Opus 5.5 and
  “Astra-6.2” for ChatGPT.</figcaption>
</figure>

## Milestones

| year | result |
|---|---|
| 1901 | Kutta: methods of order 4 with 4 stages. No method of order \\(p\\) has fewer than \\(p\\) stages. |
| 1964–1965 | Butcher: [order 5 needs 6 stages](https://doi.org/10.1017/S1446788700023387), [order 7 needs 9; at least \\(p+1\\) stages for \\(p \ge 5\\) and \\(p+2\\) for \\(p \ge 7\\)](https://doi.org/10.1090/S0025-5718-1965-0179943-X). |
| 1970 | Curtis: [a method of order 8 with 11 stages](https://doi.org/10.1007/BF02219778). |
| 1975 | Curtis: [a method of order 10 with 18 stages](https://doi.org/10.1093/imamat/16.1.35). |
| 1978 | Hairer: [a method of order 10 with 17 stages](https://doi.org/10.1093/imamat/21.1.47) (later also Ono, 2003, and Feagin, 2007). |
| 1985 | Butcher: [order 8 needs 11 stages](https://doi.org/10.1007/BF01935372). |
| 2006 | Ono: [a method of order 12 with 25 stages](https://doi.org/10.11540/jsiamt.16.3_177) (Feagin, 2012, gave another). |
| 2009 | Khashin: a 13-stage method of order 9 (numerical). |
| 2009 or 2012 | Feagin: a method of order 14 with 35 stages (cited both as Numer. Algorithms, 2009, and as Neural Parallel Sci. Comput. 20, 2012). |
| 2019 | Zhang: [a 16-stage method of order 10, found by numerical search](https://doi.org/10.1007/s11075-024-01783-2) (arXiv 2019; Numer. Algorithms, 2024). |
| 2025 | Stepanov: [a 15-stage method of order 10, derived analytically](https://doi.org/10.1553/etna_vol63s609). |
| 2026 | Moenius gives an [exact 13-stage method of order 9](https://doi.org/10.5281/zenodo.23874041) and proves [the number of stages grows like \\(p^{3/2}\\)](https://doi.org/10.5281/zenodo.24887326). [Zhang](https://github.com/dzhang314/RKResearch) proves the lower bounds at orders 9 and 10 and shows that 17 stages are necessary and sufficient at order 11. |
| December 2026 | high-order-RK-AI: exact minimum at orders 12, 13 and 14 (19, 22, 25 stages); methods with existence proved at every order up to 41, and rational methods of orders 50, 60 and 100; lower bounds at every order. |

Sources for each entry are in [`stage_bounds.md`]({{ site.blob }}stage_bounds.md) and, for the animation, in
[`figures/history/SOURCES.md`]({{ site.blob }}figures/history/SOURCES.md).
