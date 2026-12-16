---
layout: default
title: Key results
description: A selection of the results of the project, with how each was checked and where the record is.
---

The repository keeps a numbered record of all results, [`FINDINGS.md`]({{ site.blob }}FINDINGS.md), with
{{ site.data.bounds.last_findings }} items. Many of them are intermediate steps or have been superseded. This page
selects the main ones; the item numbers link to the record, which names the files and says how each was checked.
*Checked twice* means two separate agents, each with its own code or its own reading of the proof.

## Explicit methods: exact minimum at orders 12, 13 and 14

<ol class="results-list">
<li id="order14"><strong>Order 14 needs exactly 25 stages.</strong> No explicit method with 24 stages, over any
field of characteristic 0, has order 14, even for linear problems; a 25-stage method with real algebraic coefficients
exists. The lower bound is computer-assisted, from a case split by ChatGPT; every case and every quoted input was
checked twice. FINDINGS 74, 265, 266.</li>
<li id="order12"><strong>Order 12 needs exactly 19 stages.</strong> The lower bound is proved by hand from the
conditions for linear problems; a 19-stage method with real algebraic coefficients exists, proved by hand and with
ball arithmetic, the proof redone independently with other code. Before, the smallest published method had 25
stages (Feagin, 2012). FINDINGS 46, 49, 67.</li>
<li id="order13"><strong>Order 13 needs exactly 22 stages.</strong> Lower bound from FINDINGS 49; a 22-stage method
with real algebraic coefficients exists (key lemma proved by the author and again by the checker). FINDINGS 49,
71.</li>
</ol>

## Explicit methods: higher orders

<ol class="results-list" start="4">
<li><strong>Methods with existence proved at every order from 15 to 41.</strong> From 28 stages at order 15 to 187
at order 41; at orders 39 to 41 they are the first methods known to us. Most were found numerically by the
project's searches, with existence proved by interval arithmetic (often by ChatGPT, then checked); those of orders
35 to 41 were constructed by ChatGPT. FINDINGS 82, 137, 138, 141, 145–149, 154, 155, 158, 159, 190, 191, 219, 221, 224, 225, 227, 228.</li>
<li><strong>A construction for every order: at most \(\lfloor \tfrac23 p^{3/2} + 3p \rfloor\) stages.</strong>
Explicit methods with rational coefficients, combining Moenius's linearized correction with constructions for the
linear conditions; the linear term \(3p\) is ChatGPT's refinement. Implemented independently and tested on all rooted
trees up to order 13 modulo a prime; the refinement checked twice. FINDINGS 55, 268.</li>
<li><strong>Rational methods of orders 50, 60 and 100 with 266, 348 and 769 stages.</strong> Constructed by ChatGPT
with the lemmas of the general construction; each checked twice by agents that rebuilt the tableau from the recipe
with their own code. FINDINGS 263, 264, 267.</li>
</ol>

## Lower bounds

<ol class="results-list" start="7">
<li><strong>The number of stages grows at least like \(0.236\,p^{3/2}\).</strong> At least
\(\tfrac23(q-3)^{3/2} - q/2\) stages with \(q = \lfloor p/2 \rfloor\), from the conditions for linear problems, over
every field of characteristic 0; proved by hand, independent check. M. Moenius proved a bound with the same leading
constant. FINDINGS 50, 54.</li>
<li><strong>Linear bounds at every order: \(5q-11\), then \(6q-18\) for \(p = 2q\).</strong> From the growth of the
spaces of defects, with separate proofs at orders 16, 17 and 18. FINDINGS 49, 151, 153, 160, 163, 164, 166.</li>
<li><strong>The constant of the counting argument is exactly \(1/(3\sqrt 2)\).</strong> So the lower bounds cannot
reach a larger constant than about 0.236 by this argument alone; the bounds are tabulated up to order 5000.
Checked twice. FINDINGS 222.</li>
<li><strong>Lean proof that order \(p \ge 9\) needs at least \(p+4\) stages</strong>, over every field of
characteristic 0, and that 13 stages are the minimum at order 9. Standard axioms only, no <code>sorry</code>
(<a href="{{ site.tree }}lean/">lean/</a>).</li>
</ol>

## Linear problems

<ol class="results-list" start="11">
<li><strong>For linear problems \(y' = M(t)y\), about \(\tfrac23 p^{3/2}\) stages suffice.</strong> So the
rate \(p^{3/2}\) of the lower bounds is the right one already for linear problems. Independent checks with their
own implementations. FINDINGS 52, 53.</li>
</ol>

## Diagonally implicit methods

<ol class="results-list" start="12">
<li><strong>DIRK methods: 20 stages at order 14 and 23 at order 15 are the minimum over the real numbers.</strong>
Lower bounds \(5q-15\) for \(p = 2q\) and \(5q-12\) for \(p = 2q+1\) (exclusions confirmed by Gröbner bases over
\(\mathbb Q\)); methods with real algebraic coefficients, existence proved and checked.
FINDINGS 58, 70, 75.</li>
<li><strong>SDIRK methods need on the order of \(p^2\) stages</strong>, and \(p^2/8 + 15p/8\) suffice, against
\(p^{3/2}\) for general DIRK methods. FINDINGS 57.</li>
</ol>

## Other classes and tools

<ol class="results-list" start="14">
<li><strong>Parallel methods of high order.</strong> Classical order \(p\) at depth \(p + O(p^{1/2})\) on
\(O(p^{1/2})\) processors, and methods of orders 12 to 20 at the least possible depth \(p\) with fewer stages than
extrapolation methods. Checked twice. FINDINGS 214.</li>
<li><strong>Runge–Kutta–Nyström methods: lower bounds that grow like \(p^{3/2}\).</strong> No earlier proof of
such bounds was found in the literature read. Checked twice. FINDINGS 180, 196.</li>
<li><strong>Effective order: 6 stages for effective order 6</strong>, against 7 for classical order 6; existence
proved with ball arithmetic, checked twice. FINDINGS 171, 194.</li>
<li><strong>An exact verifier of order conditions by span closure</strong>, after an idea of D. K. Zhang, for
tableaux over the rational numbers and number fields; it checks a 92-stage tableau of order 20 in about a minute.
FINDINGS 220.</li>
</ol>

## Results of others checked here

- M. Moenius's 13-stage method of order 9: all 486 order conditions hold exactly
  ([`verify_moenius13.py`]({{ site.blob }}verify_moenius13.py)).
- M. Stepanov's 15-stage method of order 10: all 1205 order conditions hold exactly, and order 11 fails
  ([`verify_stepanov15.py`]({{ site.blob }}verify_stepanov15.py)).
- D. K. Zhang's 17-stage method of order 11 and the lower bound 17: the Lean proofs build with the standard axioms.
  FINDINGS 31.
- M. Moenius's theorem that the number of stages grows like \(p^{3/2}\): main theorems rederived and both
  constructions implemented independently. FINDINGS 54.
