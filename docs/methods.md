---
layout: default
title: Methods
description: How explicit and DIRK methods with few stages were found, how to compare their coefficients and errors, and where to download and check them.
---

## How methods with few stages are constructed

**Numerical search.** A method with $$s$$ stages has roughly $$s^2/2$$ unknown coefficients. They must satisfy
3,047 polynomial equations at order 11 and 53,272 at order 14. Near the smallest possible $$s$$, a least-squares
solver started at random often finds small residuals without converging to a solution. Building equal nodes,
simplifying assumptions or the two-part form below into the parametrization narrows the search.
David K. Zhang's [RungeKuttaToolKit.jl](https://github.com/dzhang314/RungeKuttaToolKit.jl) makes it possible
to evaluate the residuals and Jacobians quickly during a Levenberg–Marquardt search. Promising solutions
are then refined in high precision.

**Two-part methods.** Most of the explicit methods with the fewest stages known from order 20 on consist of two
parts. The first part computes an approximation of the solution on the whole step, as a polynomial in time (dense
output), of an order much lower than $$p$$. The second part corrects the result at the end of the step. The error
of the first part enters the correction only linearly, so the correction has to satisfy only the much simpler
conditions for linear problems up to order about twice that of the first part. This idea is due to Marlon Moenius
([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)). The page
[Structure]({{ '/structure/' | relative_url }}) shows what this looks like inside the methods.

**Existence of exact methods.** Small residuals alone do not prove existence. Some methods on the
[Bounds]({{ '/bounds/' | relative_url }}) page have exact rational or algebraic coefficients. For others,
a proof shows that an exact method lies near the stored decimals. Typically the order conditions reduce to a
square polynomial system, and a Krawczyk or Newton–Kantorovich test with interval or ball arithmetic proves
that a small box contains a solution. **The DIRK results at orders 18–22 are numerical only.** An asterisk
marks these stage counts in the tables.

**A construction for every order.** The two-part idea, combined with constructions for the linear conditions, gives
explicit methods with rational coefficients and at most $$\lfloor \tfrac23 p^{3/2} + 3p \rfloor$$ stages for every
$$p \ge 3$$ (FINDINGS 55, 268). The same lemmas give rational methods of orders 50, 60 and 100 with 266, 348 and
769 stages (FINDINGS 263, 264, 267).

## Choosing a method for computation

An existence proof shows that a given number of stages suffices. For a computation, stability, the size of
the coefficients, the stage times and the leading local error also matter. Large entries can amplify roundoff
through cancellation. A node $$c_i$$ outside $$[0,1]$$ requires evaluating the right-hand side outside the
current time step, which can be a problem at a boundary or a discontinuity.

These explicit methods use 19 stages at order 12, 22 at order 13 and 25 at order 14. Each name links to the
coefficients. The last column bounds the absolute error of each stored coefficient relative to a nearby exact
method. The working precision needed to integrate an ODE depends on the problem and the tolerance.

| Order | File | $$\max \lvert a_{ij}\rvert$$ | $$\max \lvert b_i\rvert$$ | Node range | $$C_{p+1}$$ | Coefficient error |
|---:|:---|---:|---:|---:|---:|---:|
| 12 | [balanced]({{ site.blob }}search/solutions/s19_p12_realization_balanced.txt) | 43.0 | 0.953 | [0, 1] | $$6.66\times10^{-8}$$ | $$10^{-109}$$ |
| 12 | [minerr]({{ site.blob }}search/solutions/s19_p12_realization_minerr.txt) | 51.1 | 1.33 | [0, 1] | $$5.63\times10^{-8}$$ | $$10^{-109}$$ |
| 12 | [smallcoef]({{ site.blob }}search/solutions/s19_p12_realization_smallcoef.txt) | 4.18 | 0.408 | [0, 1.0358] | $$1.38\times10^{-6}$$ | $$10^{-109}$$ |
| 13 | [first]({{ site.blob }}search/solutions/s22_p13_realization_first.txt) | $$1.19\times10^5$$ | 0.596 | [−0.1483, 2.0905] | $$9.86\times10^{-7}$$ | $$10^{-104}$$ |
| 14 | [first]({{ site.blob }}search/solutions/s25_p14_realization_first.txt) | $$8.17\times10^7$$ | $$3.47\times10^6$$ | [0, 1.0972] | $$1.89\times10^{-7}$$ | $$10^{-102}$$ |
| 14 | [small]({{ site.blob }}search/solutions/s25_p14_realization_small.txt) | 478 | 78.1 | [0, 1.0064] | $$4.97\times10^{-6}$$ | $$10^{-239}$$ |

The principal error norm $$C_{p+1}$$ is the Euclidean norm of the coefficients
$$(b^T\Phi(t)-1/\gamma(t))/\sigma(t)$$ over all rooted trees of order $$p+1$$. Here $$\Phi(t)$$ is the
vector of stage weights, $$\gamma(t)$$ is the tree density and $$\sigma(t)$$ is its symmetry factor.
Compare this norm within a single order. The error on a particular ODE depends on how its derivatives
weight the different trees.

**At order 12**, both `balanced` and `minerr` keep every stage inside the step. The latter has the smallest
principal error norm of the three. In [fixed-step tests]({{ site.blob }}realization/checks/order12_opt/supervisor_convergence.py)
on a Kepler orbit, a pendulum and a Lotka–Volterra system, both gave smaller errors than Feagin's 25-stage method
at equal numbers of function evaluations. The tests used 45-digit arithmetic (FINDINGS 67, 72).

**At order 13**, stages 11 and 17 fall before the start of the step, and stage 10 falls more than a full
step beyond its end. The [order-13 proof]({{ site.blob }}realization/checks/order13_nonlinear/CHECK.md)
gives the coefficient enclosures (FINDINGS 71).

**At order 14**, switching from `first` to `small` reduces the largest entry of $$A$$ by a factor of about
171,000, while the principal error norm grows by a factor of 26. Both methods have the same
[proof of order]({{ site.blob }}realization/checks/order14_nonlinear/CHECK.md) (FINDINGS 74).

**At order 100**, entries of $$A$$ reach $$3.3\times10^{1057}$$. Rounding every entry of the ordinary tableau
to 185 significant digits left a method of order 2. The repository supplies an
[exact recipe and a factored form with 4,000 digits]({{ site.blob }}search/solutions/s769_p100_README.md).

## Download

The coefficients are in the repository. Most files start with comment lines (`#`) that give the source and the
precision, followed by lines `a i j value` (entry $$a_{ij}$$ of $$A$$) and `b i value`. Omitted entries are
zero, and $$c = A\mathbf 1$$. The order-50 file is 13 MB.

### Explicit methods

{% assign ex = site.data.bounds.explicit %}
<div class="table-wrap">
<table>
<thead><tr><th class="num">order</th><th class="num">stages</th><th>source</th><th>files</th></tr></thead>
<tbody>
{%- for r in ex %}{% if r.files.size > 0 and r.via == nil %}
<tr><td class="num">{{ r.p }}</td><td class="num">{{ r.upper }}</td><td>{{ r.upper_text }}{% if r.upper_findings.size > 0 %} <span class="muted">FINDINGS {{ r.upper_findings | join: ", " }}</span>{% endif %}</td><td>{% for f in r.files %}{% assign last = f | slice: -1, 1 %}{% if last == "/" %}<a href="{{ site.tree }}{{ f }}">{{ f }}</a>{% else %}<a href="{{ site.blob }}{{ f }}">{{ f | split: "/" | last }}</a>{% endif %}{% unless forloop.last %}<br>{% endunless %}{% endfor %}</td></tr>
{%- endif %}{% endfor %}
</tbody>
</table>
</div>

Folders in the last column hold the existence proof or the exact construction. More methods of the same orders,
including additional choices at orders 12 and 14, are in
[`search/solutions/`]({{ site.tree }}search/solutions/).

### DIRK methods

<div class="table-wrap">
<table>
<thead><tr><th class="num">order</th><th class="num">stages</th><th>source</th><th>files</th></tr></thead>
<tbody>
{%- for r in site.data.bounds.dirk %}{% if r.files.size > 0 %}
<tr><td class="num">{{ r.p }}</td><td class="num">{{ r.upper }}{% if r.kind == "numerical" %}*{% endif %}</td><td>{{ r.upper_text }} <span class="muted">FINDINGS {{ r.upper_findings | join: ", " }}</span></td><td>{% for f in r.files %}<a href="{{ site.tree }}{{ f }}">{{ f }}</a>{% endfor %}</td></tr>
{%- endif %}{% endfor %}
</tbody>
</table>
</div>

\* Numerical only at orders 18–22. The DIRK methods of orders 12 and 13 are D. K. Zhang's, in
[RKResearch](https://github.com/dzhang314/RKResearch).

## Checking a method yourself

Run these commands from the root of the repository.

**Exact downloads at orders 9 and 10.** The files for Moenius's and Stepanov's methods use different encodings
of algebraic numbers. Each has its own checker. The second requires the Python package `mpmath`.

```sh
python3 verify_moenius13.py
python3 verify_stepanov15.py
```

The checkers read the original data files and test all 486 and 1,205 rooted-tree conditions, respectively.

**Decimals at orders 12–14.** The [comparison script]({{ site.blob }}docs/tools/method_metrics.py) uses
140-digit arithmetic and the Python standard library. It reads the six files above, checks the residuals through
order $$p$$ and computes the norm at order $$p+1$$. The coefficient error bounds come from the file headers or
existence proofs.

```sh
python3 docs/tools/method_metrics.py
```

**Other exact tableaux.** For files in the [supported formats]({{ site.blob }}realization/checks/tools/spancheck/README.md),
`spancheck.py` verifies all rooted-tree conditions through a given order in exact arithmetic. For example,
the repository includes Moenius's tableau converted to the checker's tower format.

```sh
python3 realization/checks/tools/spancheck/spancheck.py \
  realization/checks/tools/spancheck/inputs/moenius_s13_p9_tower.txt 9
```

Following an idea of D. K. Zhang, [`spancheck.py`]({{ site.blob }}realization/checks/tools/spancheck/spancheck.py)
retains only trees whose vectors enlarge a span. It evaluates at most $$1+(s+P)+(s+P)(s+P-1)/2$$ candidates
through order $$P$$. If a condition fails, it reports the first failing order and a tree that witnesses the
failure (FINDINGS 220, [proof and tests]({{ site.blob }}realization/checks/tools/spancheck/NOTES.md)).
It reads decimal entries as exact rational numbers, so the result for a rounded tableau applies only to
those rounded coefficients.
