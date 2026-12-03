# Numerical search for a 12-stage explicit RK method of order 9

Run 2026-12-02/03 on a 14-core laptop. No method was found. The results do not show that
none exists, because the same search also failed to find 13-stage order-9 methods, which do exist.

## Setup

- Unknowns: the strictly lower part of $A$ and $b$, giving 78 for $s=12$. The nodes are $c = A\mathbf 1$.
- Residuals: $r_t = \gamma(t)\, b^T\Phi(t) - 1$ for all 486 trees with $|t| \le 9$.
  Here $\gamma(t)$ is the tree factorial. The Jacobian comes from JAX forward-mode differentiation.
  Code: `rkorder.py`, `search.py`.
- Method: scipy `least_squares(method="lm")`, capped at 4000 function evaluations per start.
- Random starts (`init=nodes`): sorted random nodes in $(0,1)$; each row of $A$ is a random split of
  $c_i$; $b$ is random with $\sum b_i = 1$.
- Success: max $|r_t| < 10^{-10}$.

## Results

| case (order, stages) | method exists? | starts | successes |
|---|---|---|---|
| (6, 7) | yes | 20 | 2 |
| (7, 9) | yes | 240 | 2 |
| (8, 11) | yes | 280 | 1 |
| (9, 13) | yes (Khashin; Moenius) | 664 | 0 |
| **(9, 12)** | **unknown** | **4000** | **0** |

- **(9,12) near-misses.** The best final max residuals were about $4\times10^{-6}$, and every one hit the
  evaluation cap. I continued the best 24 for up to 60000 more evaluations (`followup.py`). In all 24,
  the residual kept falling only while max $|a_{ij}|, |b_i|$ grew, to between $1.5\times10^2$ and
  $6\times10^3$, with no sign of levelling off. This looks like an approach to a limit at infinity
  (a degenerate limit), not to a finite solution.
- **Stage removal** (`remove_stage.py`). This starts from Khashin's refined 13-stage method and from
  Moenius's method at embeddings 3 and 10. It minimizes the order residuals plus
  $w^2(b_j^2 + \sum_{i>j} a_{ij}^2)$, raising $w$ from $10^{-3}$ to $10^4$, then deletes stage $j$ and
  polishes the 12-stage tableau. Every $j = 1,\dots,13$ failed for all three starts (39 attempts). The
  final 12-stage max residuals were between $1.5\times10^{-4}$ and $10^{-1}$. Again the coefficients grew
  as stage $j$'s entries went to zero.

## Interpretation

- Plain random-start LM did not succeed on (9,13) in 664 starts. So 0 successes in 4000 starts for
  (9,12) is not evidence against existence.
- The success rate also drops sharply with order: 10%, then 0.8%, then 0.4%, then 0 for the cases above.
- Near-misses drifting to infinity is the main failure mode, for both (9,12) and the controls.

## Possible next steps

1. Limit the drift. Either penalize or bound the size of the coefficients, or use a parametrization in
   which it cannot happen.
2. Search a structured subfamily that matches the known 13-stage methods. Both have $b_2 = 0$.
   Moenius's also has $D(1)$, $C(3)$ at the weighted stages, $b$ equal to the interpolatory quadrature
   rule on its distinct weighted nodes, and coincident nodes. Khashin used filtrated simplifying
   assumptions. Any of these shrinks the system a lot.
3. First calibrate any new search on (9,13), and only then spend compute on (9,12).
