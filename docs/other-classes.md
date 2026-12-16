---
layout: default
title: Other classes of methods
description: Results on parallel explicit methods, effective order, Runge–Kutta–Nyström methods and methods with nonnegative coefficients.
---

Results on the least number of stages for some related classes of methods. They are less complete than those for
explicit and DIRK methods. Results from 2026 without another name are from high-order-RK-AI (2026). In this section
*numerical* means that the order conditions hold to many digits but the existence of an exact method is not
proved.

## Parallel explicit methods

An explicit method can evaluate several stages at once if they do not depend on each other. Its *depth* is the
number of sequential steps, which is at least the order \\(p\\). Let \\(P(p)\\) be the least number of processors
with which an explicit method of classical order \\(p\\) can be evaluated in \\(p\\) steps. Whether \\(p\\) stages
per step suffice was asked by Nørsett and Simonsen (1989).

- \\(P(7) = 2\\) (FINDINGS 204), and \\(P(8) = 2\\) numerically (FINDINGS 169). A 7-stage method of order 6 with
  depth 6 on two processors was also found numerically (FINDINGS 168).
- \\(P(p) \le \lceil p/4 \rceil\\) for every odd \\(p\\), from extrapolation of Gragg's midpoint rule with odd step
  numbers; \\(P(9) \le 3\\) with exact rational coefficients (FINDINGS 201, 204). Whether
  \\(P(p) = \lceil p/4 \rceil\\) in general is open; \\(P(9) \ge 3\\) is not proved (FINDINGS 206, 207).
- **High order.** With depth \\(p + O(p^{1/2})\\), \\(O(p^{1/2})\\) processors suffice for classical order \\(p\\);
  precisely, at most \\(p^{1/2}+3\\) processors for depth at least \\(p + 5.5\,p^{1/2}\\) (FINDINGS 197, 214). At
  depth exactly \\(p\\), methods with rational coefficients and 32, 37, 41, 51, 57, 65, 71, 83 and 92 stages have
  orders 12 to 20, fewer stages than extrapolation methods of the same order and depth (FINDINGS 214); they need more
  processors per step than extrapolation does.

Folder: [`realization/parallel/`]({{ site.tree }}realization/parallel/).

## Effective order

A method has *effective order* \\(p\\) (in the sense of Butcher) if it is conjugate to a method of order \\(p\\), so
that with a suitable starting and finishing procedure it gives order \\(p\\) over many steps. Let
\\(S_{\mathrm{eff}}(p)\\) be the least number of stages of an explicit method of effective order \\(p\\); the only
lower bound known is \\(S_{\mathrm{eff}}(p) \ge p\\) (Butcher and Sanz-Serna, 1996).

| effective order \\(p\\) | 6 | 7 | 8 | 9 |
|---|---|---|---|---|
| stages for classical order, \\(S(p)\\) | 7 | 9 | 11 | 13 |
| fewest stages found, effective order \\(p\\) | **6** | 8 | 10 | 12 |
| the same, linear problems only | **6** | **7** | 9† | 11 |

Bold: the minimum, since it equals the lower bound \\(p\\); existence of these methods is proved with ball
arithmetic (FINDINGS 194). † Existence proved in the same way. The other methods are numerical (FINDINGS 171, 175).
Folder:
[`realization/effective_order/`]({{ site.tree }}realization/effective_order/).

## Runge–Kutta–Nyström methods

For second-order equations \\(y'' = f(t, y)\\), let \\(S_{\mathrm{RKN}}(p)\\) be the least number of stages of an
explicit Runge–Kutta–Nyström method of order \\(p\\). Earlier published lower bounds cover orders up to 5
(Hairer, 1977), apart from an outline for order 7 under extra assumptions (Battin, 1976). The following bounds hold already for linear problems \\(y'' = M(t)y\\):
\\(S_{\mathrm{RKN}}(p) \ge p-1\\) for \\(p \ge 3\\), \\(S_{\mathrm{RKN}}(p) \ge \lfloor (3p-11)/2 \rfloor\\) for
\\(11 \le p \le 100\\), and a bound that grows like \\(0.118\,p^{3/2}\\), so the minimum grows like \\(p^{3/2}\\) here
too (FINDINGS 180, 196). With the classical 5-stage method of order 6 (Albrecht, 1955) this gives
\\(S_{\mathrm{RKN}}(6) = 5\\). Numerical methods with 9 stages of order 9 and 10 stages of order 10 are known (FINDINGS 199);
the best methods of these orders found in the published literature have 11 stages. Folder:
[`realization/rkn/`]({{ site.tree }}realization/rkn/).

## Explicit methods with nonnegative coefficients

Nonnegative coefficients are needed, for example, by methods that preserve positivity under a step-size
restriction (Fekete, Ketcheson and Lóczi, 2018). Explicit methods with nonnegative coefficients need exactly 7 stages at order 5 and 10 stages at order 6 (FINDINGS 61, 73);
methods with 14, 20 and 32 stages exist at orders 7, 8 and 9 (FINDINGS 62). The positivity step-size coefficient of that paper
can be positive only up to order 5 (FINDINGS 61). Folder:
[`realization/nonneg/`]({{ site.tree }}realization/nonneg/).

## SDIRK methods

Diagonally implicit methods with all diagonal entries equal and nonzero need at least \\(p(p+2)/8\\) stages
(D. K. Zhang), and rational SDIRK methods with at most \\(p^2/8 + 15p/8\\) stages exist for every \\(p \ge 3\\)
(FINDINGS 57). So SDIRK methods need on the order of \\(p^2\\) stages, while explicit and general DIRK methods need
only on the order of \\(p^{3/2}\\).
