---
layout: default
title: Methods
description: How the explicit and DIRK methods with the fewest stages known were found and proved to exist, and where to download their coefficients.
---

## How the methods were found

**Numerical search.** The order conditions of a method with \\(s\\) stages and order \\(p\\) form a large polynomial
system: 3,047 equations at order 11, 53,272 at order 14, in roughly \\(s^2/2\\) unknowns. Near the smallest possible
\\(s\\) the solutions form thin families surrounded by large regions where the residual is small but not zero, so
random starts of a least-squares solver rarely converge. The searches of this project solve the conditions with the
Levenberg–Marquardt method, with residuals and Jacobians evaluated by fast compiled code that follows
D. K. Zhang's evaluation scheme ([RungeKuttaToolKit.jl](https://github.com/dzhang314/RungeKuttaToolKit.jl)), and in
parametrizations that build in structure observed in the best methods (equal nodes, simplifying assumptions, the
two-part form below). Solutions are then refined in high precision, to 80 digits or more.

**Two-part methods from order 18 on.** The explicit methods of order 18 and higher consist of two parts. The first
part computes an approximation of the solution on the whole step, as a polynomial in time (dense output), of an order
much lower than \\(p\\). The second part corrects the result at the end of the step; the error of the first part
enters the correction only linearly, so the correction has to satisfy only the much simpler conditions for linear
problems up to order about twice that of the first part. This idea is due to M. Moenius. The page
[Structure]({{ '/structure/' | relative_url }}) shows what this looks like inside the methods.

**Existence of exact methods.** A numerical solution alone does not prove that a method exists. For each method in the
table on the page [Bounds]({{ '/bounds/' | relative_url }}) one of the following holds:

- the coefficients are exact: rational numbers, or algebraic numbers given exactly (for example at orders 9, 10,
  50, 60 and 100); or
- the existence of a method with real algebraic coefficients near the stored numbers is proved, by reducing the order
  conditions to a square system of polynomial equations and showing with interval or ball arithmetic that this system
  has a solution in a small box (a Krawczyk or Newton–Kantorovich type test). At orders 12 to 15 this was done by hand
  together with ball arithmetic; at orders 16 to 41 the reductions are ChatGPT's or the project's, and each was
  checked by separate agents.

Many of the stored numerical files agree with the exact method to 100 digits or more; their header gives the
precision.

**A construction for every order.** The two-part idea, combined with constructions for the linear conditions, gives
explicit methods with rational coefficients and at most \\(\lfloor \tfrac23 p^{3/2} + 3p \rfloor\\) stages for every
\\(p \ge 3\\) (FINDINGS 55, 268; [`realization/nonlinear/PROOF.md`]({{ site.blob }}realization/nonlinear/PROOF.md)).
With the lemmas of that construction, ChatGPT built rational methods of orders 50, 60 and 100 with 266, 348 and 769
stages (FINDINGS 263, 264, 267). The entries of the order-100 method reach \\(3\cdot 10^{1057}\\), and its order
conditions hold only through cancellations among them, so it is stored as an exact recipe and in factored form, not
in decimals ([`s769_p100_README.md`]({{ site.blob }}search/solutions/s769_p100_README.md)).

## Download

The coefficients are in the repository. Most files start with comment lines (`#`) that give the source and the
precision, followed by lines `a i j value` (entry \\(a_{ij}\\) of \\(A\\)) and `b i value`; entries not listed are
zero, and \\(c = A\mathbf 1\\). The methods of the highest orders are large: the order-50 file is 13 MB.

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
including some with smaller error constants or smaller coefficients at orders 12 and 14, are in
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

\* Numerical only. The DIRK methods of orders 12 and 13 are D. K. Zhang's, in
[RKResearch](https://github.com/dzhang314/RKResearch).

## Checking a method yourself

For a tableau with exact entries (rational numbers, or algebraic numbers given by a minimal polynomial and an
isolating interval), the program
[`spancheck.py`]({{ site.blob }}realization/checks/tools/spancheck/spancheck.py) checks every rooted-tree order
condition up to order \\(P\\) in exact arithmetic:

```
python3 realization/checks/tools/spancheck/spancheck.py FILE P
```

It does not list all trees: following an idea of D. K. Zhang, it keeps only the trees whose vectors enlarge a span,
at most \\(1 + (s+P) + (s+P)(s+P-1)/2\\) of them, so it checks a 92-stage tableau of order 20 over the rational
numbers in about a minute (FINDINGS 220; proof and tests in
[`NOTES.md`]({{ site.blob }}realization/checks/tools/spancheck/NOTES.md)). It reports "all hold" or the first
failing order with a failing tree. It is meant for exact input: a decimal file is read as the rational numbers
written, which says nothing about the exact method it approximates. For decimal files, evaluate the residuals of all
order conditions in high precision instead, for example with
[`search/rkfast.py`]({{ site.blob }}search/rkfast.py).
