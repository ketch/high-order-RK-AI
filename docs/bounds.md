---
layout: default
title: Bounds on the number of stages
description: Lower bounds and the methods with the fewest stages known, for explicit and diagonally implicit Runge–Kutta methods of orders 1 to 100.
---

A Runge–Kutta method with $$s$$ stages and order $$p$$ must satisfy one polynomial equation in its coefficients
for every rooted tree with at most $$p$$ vertices (the *order conditions*). The question is the smallest $$s$$
for which these equations have a solution. Below, *lower bound* means a proof that fewer stages are impossible, and
*best method* means a method with that many stages whose existence is established: exact coefficients, or a
proof that an exact method exists near a numerically computed one. For DIRK methods some of the best methods are
only numerical: their order conditions hold to many digits, but the existence of an exact method is not proved.

<div id="bounds-chart" class="viz-root" data-blob="{{ site.blob }}" data-csv="{{ '/assets/data/bounds.csv' | relative_url }}"></div>
<script type="application/json" id="bounds-data">{{ site.data.bounds | jsonify }}</script>
<script src="{{ '/assets/js/bounds-chart.js' | relative_url }}" defer></script>
<noscript><p class="note">The interactive chart needs JavaScript. The tables below list the same values, and the
static figures are on the <a href="{{ '/' | relative_url }}">home page</a>.</p></noscript>

The lower bounds from order 9 on are proved from the order conditions for linear problems $$y' = M(t)y$$ only
(the *caterpillar* conditions), and they hold over every field of characteristic 0. How they are proved is on the
page [Lower bounds]({{ '/lower-bounds/' | relative_url }}); how the methods were found is on the page
[Methods]({{ '/methods/' | relative_url }}).

## Explicit methods

{% assign ex = site.data.bounds.explicit %}
Rows in bold: the minimum is known.

<div class="table-wrap">
<table>
<thead><tr><th class="num">order p</th><th class="num">order conditions</th><th class="num">lower bound</th><th class="num">best method</th><th>best method: source</th></tr></thead>
<tbody>
{%- for r in ex %}{% if r.p <= 41 %}
<tr{% if r.lower == r.upper %} class="minimum"{% endif %}><td class="num">{{ r.p }}</td><td class="num">{{ r.conditions }}</td><td class="num">{{ r.lower }}</td><td class="num">{{ r.upper }}</td><td>{% include linked.html text=r.upper_text links=r.upper_links %}{% if r.upper_findings.size > 0 %} <span class="muted">FINDINGS {{ r.upper_findings | join: ", " }}</span>{% endif %}</td></tr>
{%- endif %}{% endfor %}
</tbody>
</table>
</div>

<details>
<summary>Orders 42 to 100</summary>
<p class="small">At these orders the upper bound is either the stage count of the general construction (rational
methods with that many stages exist, by a proof; none is stored) or a stored method with rational coefficients of
order 50, 60 or 100. A method of order \(q\) also has every order below \(q\).</p>
<div class="table-wrap">
<table>
<thead><tr><th class="num">order p</th><th class="num">order conditions</th><th class="num">lower bound</th><th class="num">upper bound</th><th>upper bound: source</th></tr></thead>
<tbody>
{%- for r in ex %}{% if r.p > 41 %}
<tr><td class="num">{{ r.p }}</td><td class="num">{{ r.conditions }}</td><td class="num">{{ r.lower }}</td><td class="num">{{ r.upper }}</td><td>{% if r.kind == "construction" %}General construction{% elsif r.via %}Method of order {{ r.via }}{% else %}{% include linked.html text=r.upper_text links=r.upper_links %}{% endif %}</td></tr>
{%- endif %}{% endfor %}
</tbody>
</table>
</div>
</details>

The number of stages grows like $$p^{3/2}$$. This is a theorem of M. Moenius
([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)). The best bounds for every order known now
are the following. For every $$p \ge 3$$ an explicit method with rational coefficients and at most
$$\lfloor \tfrac23 p^{3/2} + 3p \rfloor$$ stages exists (high-order-RK-AI, 2026, with ideas of Moenius;
FINDINGS 55). In the other direction, at least $$\tfrac23 (q-3)^{3/2} - q/2$$ stages are needed, with
$$q = \lfloor p/2 \rfloor$$ (high-order-RK-AI, 2026; FINDINGS 50); the bounds in the table are at least as large at
every order.

## Diagonally implicit (DIRK) methods

Here $$A$$ is lower triangular with any diagonal.

<div class="table-wrap">
<table>
<thead><tr><th class="num">order p</th><th class="num">lower bound</th><th class="num">best method</th><th>best method: source</th></tr></thead>
<tbody>
{%- for r in site.data.bounds.dirk %}
<tr{% if r.lower == r.upper %} class="minimum"{% endif %}><td class="num">{{ r.p }}</td><td class="num">{{ r.lower }}</td><td class="num">{{ r.upper }}{% if r.kind == "numerical" %}*{% endif %}</td><td>{% include linked.html text=r.upper_text links=r.upper_links %}{% if r.upper_findings.size > 0 %} <span class="muted">FINDINGS {{ r.upper_findings | join: ", " }}</span>{% endif %}</td></tr>
{%- endfor %}
</tbody>
</table>
</div>

\* Numerical: the existence of an exact method is not proved. The lower bounds are at least $$5q-15$$ stages for
$$p=2q \ge 12$$ and $$5q-12$$ for $$p=2q+1 \ge 13$$, with better values from order 26 on (high-order-RK-AI, 2026;
FINDINGS 58, 157, 165). At orders 14 and 15 the minimum over the real numbers is known: 20 and 23 stages. If no
diagonal entry is zero, as for SDIRK methods, at least $$p(p+2)/8$$ stages are needed (D. K. Zhang), and SDIRK
methods with at most $$p^2/8 + 15p/8$$ stages exist for $$p \ge 3$$ (high-order-RK-AI, 2026; FINDINGS 57).

## Sources

Each "details" link leads to the record of the result in the repository, which names the files with the proof and
the coefficients. The history of the bounds at each order is in [`stage_bounds.md`]({{ site.blob }}stage_bounds.md).
