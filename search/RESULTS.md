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

## Khashin types of the known high-order methods (2026-12-03)

`khashin_type.py` computes $r_k=\dim M'_k-\dim M'_{k-1}$. Here $M'_k$ is the span of
$\Phi'_t=\delta(t)\Phi_t(\tilde A)-(\tilde A e)^{*w(t)}$ over trees of weight $2\le w(t)\le k$
(Khashin 2009, 2013). The computation uses 80-digit arithmetic. In every case the singular values
have a gap of more than 25 orders of magnitude, so the ranks are unambiguous.

| method | $p$ | $s$ | $r_2,\dots,r_p$ |
|---|---|---|---|
| Khashin (refined S1) | 9 | 13 | 1,1,2,2,2,2,1,1 |
| Moenius (embedding 10) | 9 | 13 | 1,1,2,2,2,2,1,1 |
| Stepanov (Zenodo member) | 10 | 15 | 1,1,2,2,2,2,2,1,1 |

Khashin's slides give the types of the known minimal methods of lower order: (6,7) 1,1,2,1,1;
(7,9) 1,1,2,2,1,1; (8,11) 1,1,2,2,2,1,1. So every one of these record methods has type
$1,1,2^{p-5},1,1$, with $\sum r_k = s-1$ and $s = 2p-5$.

I have not shown that $\sum r_k = s-1$ must hold. Khashin reports it as an observation, and all I can
see is $\sum r_k \le s$. If it did hold for a 12-stage order-9 method, its type would sum to 11 over
$k = 2,\dots,9$. That is one less than $1,1,2,2,2,2,1,1$, so the type would have to break the pattern.

## Type-constrained search (`typed.py`, `typed_search.py`) — did not work (2026-12-03)

This search imposes $\dim M'_k\le m_k$ as smooth residuals: the generators of each level are projected
onto the complement of $[B_{k-1}, C_kR_k]$, where $R_k$ is a fixed random matrix. `check_typed.py`
checks the recursion for $M'_k$ against the tree-by-tree definition, and checks that the residual
vanishes on the known methods for their own type.

Calibration with the known types: (8,11) type 1,2,2,2,1 gave 0 successes in 515 starts, and (9,13)
type 1,2,2,2,2,1 gave 0 in 236. The best residuals were about $10^{-2}$, and the runs ended in local
minima. Adding the rank conditions as penalty terms makes the problem harder. Abandoned.

## Reduced parametrization with Khashin's level-3 assumptions (`reduced.py`, `reduced_search.py`)

These assumptions are built into the parametrization:
- $b_2=0$;
- $C(2)$ at every stage $k\ge3$;
- Khashin's level-3 formula for $a_{k3}$, $k\ge4$, which is equivalent to $r_3=1$;
- $c_2=1$. By Khashin's Prop. 3.11 the order does not depend on $c_2$. I checked this on both known
  13-stage methods, with $c_2 = 1$ and $c_2 = 0.3$.

The order conditions and $D(1)$ stay as residuals. Khashin's and Moenius's methods satisfy all of these
exactly. The free unknowns number 68 for $s=13$ and 57 for $s=12$.

Calibration (logs in the session scratchpad; recounted by another session in `ZHANG_IDEAS.md`):

| case | starts | successes | rate |
|---|---|---|---|
| (8,11) | 1848 | 233 | 12.6% |
| (9,13) | 670 | 2 | 0.3% |

The two new (9,13) methods (double precision, max weighted residual about $10^{-14}$) are in
`solutions/`:
- `s13_p9_reduced_seed6_93.txt`: type 1,1,2,2,2,2,1,1. It looks like Moenius's component: $b_3=b_4=b_7=0$,
  $a_{i2}=0$ for most $i$, and coincident nodes.
- `search/solutions/s13_p9_reduced_seed2_57_mp150.txt`: type 1,1,1,2,3,2,1,1. This breaks the
  $1,1,2^{p-5},1,1$ pattern; the sum is still $12=s-1$. It has coincident nodes $c_4=c_5=c_{12}$, and
  nearly all its weights are nonzero. It is apparently a third kind of 13-stage order-9 method.
  Its order is so far only numerical.

### (9,12) in the reduced parametrization — running

The search runs on the workstation, in `~/rk_reduced/out912`: 12 pinned workers, seeds
201–212, 600 starts each. Seeds 101–112 were stopped early, and their logs are kept as extra starts.
This parametrization covers every 12-stage order-9 method with $b_2=0$, $C(2)$ at stages $\ge3$, $D(1)$
and $r_3=1$, whatever its type at higher levels.

## The (9,13) method of type 1,1,1,2,3,2,1,1: high-precision evidence (2026-12-03)

Source: `search/solutions/s13_p9_reduced_seed2_57_mp150.txt`, found by `reduced_search.py`.

- **Refinement.** `refine_mp.py` runs Gauss–Newton with the exact mpmath Jacobian from `rkfast`,
  using minimum-norm steps on the rank-86 Jacobian. The max weighted residual goes
  $3\cdot10^{-14},\ 4\cdot10^{-21},\ 4\cdot10^{-39},\ 1\cdot10^{-74},\ 4\cdot10^{-145}$
  (`solutions/s13_p9_reduced_seed2_57_mp150.txt`).
- **Local dimension 5.** The Jacobian of the 486 conditions in the 91 unknowns has rank 86, with a gap
  of 17 orders of magnitude in double precision.
- **Structure**, holding to $10^{-120}$ at 150 digits:
  - $c_4=c_5=c_{12}=2c_3$, $c_{13}=1$, $b_2=0$, $a_{76}=0$;
  - $C(2)$ at every stage except 2, and $C(3)$ at none;
  - $D(1)$ in every column, and $D(2)$ in every column except 4 and 12;
  - $\sum_i b_i c_i^{k-1}=1/k$ for $k\le 9$.
- **Parameters of the family.** $c_2$ is free (Khashin's Prop. 3.11). The nodes vary in a
  3-dimensional subspace. The fifth direction keeps every node fixed and trades $b_4$ against $b_{12}$
  together with row 12, since $c_4 = c_{12}$.
- **Isolated point.** `fix_params.py` fixes $c_2=1$, $c_3=37/100$, $c_8=13/20$, $c_9=21/25$ and
  $b_{12}=1/32$, reached by continuation. The Jacobian then has full rank 91, and the point is refined
  to 1500 digits with max residual $\approx 10^{-1499}$ (`solutions/s13_p9_typeA_fixed_mp1500.txt`).
  The type there is still 1,1,1,2,3,2,1,1.
- **Not yet exact.** In this chart the free nodes are algebraic of high degree. LLL (python-flint) at
  1300 digits, with 180 further digits as a holdout, finds no polynomial for $c_6$ up to degree 48. The
  degree-9 relation that mpmath PSLQ found at 680 digits failed the 1480-digit check, so it was
  spurious. No low-degree symmetric function of $c_6,c_7,c_{10},c_{11}$ exists either. An exact
  certificate needs either a parameter choice with lower algebraic degree (as Moenius found) or far
  more digits.
