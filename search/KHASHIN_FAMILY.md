# Khashin's 13-stage order-9 method: high-precision refinement and family dimension

Script: `khashin_family.py` (run 2026-12-03 at 1100 bits, about 330 digits; 169 s).
Output tableau: `khashin_refined.txt`.

## Starting point

I do not have Khashin's original published coefficients. The input is
`data/khashin13_order9_refined_S1.txt` from Moenius's ancillary files: Khashin's tableau after
Moenius's Newton refinement at 250 digits. To refine it myself, I rounded every coefficient to
16 significant digits first. The largest order-9 residual at that rounded point is $1.9\times10^{-13}$.

In the file, $c_i$ agrees with $\sum_j a_{ij}$ to $2\times10^{-250}$.

## Refinement

Unknowns: the 78 entries $a_{ij}$ ($i>j$) and the 13 weights $b_i$, 91 in all. The nodes are $c = A\mathbf 1$.
Residuals: $r_t = \gamma(t)\,b^T\Phi(t) - 1$ for the 486 trees with $|t|\le 9$.

1. **Choice of fixed coordinates.** At the starting point, the double-precision singular values of
   the $486\times 91$ Jacobian $J$ split at a gap of $1.7\times10^{10}$: 86 of them are at least
   $1.15\times10^{-3}$, and 5 are at most $7\times10^{-14}$. QR with column pivoting on the
   5-dimensional numerical null space picks these coordinates to hold fixed:
   $a_{2,1}\,(=c_2)$, $a_{13,4}$, $a_{13,5}$, $a_{13,6}$, $a_{13,9}$.
2. **Gauss–Newton** on the other 86 unknowns, by the normal equations, in fixed-point integer
   arithmetic at 1100 bits. The largest residual after each iteration:

   | iteration | 0 | 1 | 2 | 3 | 4 | 5 |
   |---|---|---|---|---|---|---|
   | max $\lvert r_t\rvert$ | $1.9\times10^{-13}$ | $1.0\times10^{-28}$ | $5.3\times10^{-54}$ | $8.0\times10^{-109}$ | $6.5\times10^{-215}$ | $1.0\times10^{-326}$ |

   The number of correct digits doubles each step, which is quadratic convergence, down to the
   working precision of about $10^{-331}$.
   The refined point differs from Moenius's refined point by at most $7.9\times10^{-16}$. That is
   expected: the 5 held coordinates were rounded to 16 digits, so the result is a nearby point of
   the same family.

## Dimension of the family

- **Rank of $J$.** At the refined point, the singular values of the full $J$ come from the
  eigenvalues of $J^TJ$, computed with mpmath at about 310 digits. Its smallest singular values:
  $2.8\times10^{-155}$, $2.6\times10^{-154}$, $2.6\times10^{-154}$, $3.2\times10^{-154}$, $1.9\times10^{-153}$,
  then $1.15\times10^{-3}$, $3.0\times10^{-3}$, $4.7\times10^{-3}$, and so on. The largest is $7.3\times10^{3}$.
  The five tiny values sit at the eigensolver's accuracy limit: the eigenvalue error is about
  $10^{-310}$, and its square root is about $10^{-155}$. So, to working precision, rank $J = 86$,
  and the null space of $J$ has dimension $91-86 = 5$.
- **Perturbation test.** I shifted each of the 5 held coordinates by independent random amounts of
  up to $10^{-3}$, then solved again for the other 86. In 3 out of 3 trials, Gauss–Newton
  converged quadratically to residual about $10^{-326}$. The 86 free coordinates moved by up to
  $9\times10^{-4}$.

**Conclusion (numerical).** Near Khashin's tableau, the order-9 solution set appears to be a
smooth 5-dimensional manifold, parametrized locally by $(c_2, a_{13,4}, a_{13,5}, a_{13,6}, a_{13,9})$.
The argument has two parts:
- the null space of $J$ has dimension 5, so the family has dimension at most 5;
- a solution exists for each perturbed value of the 5 held coordinates, so it has dimension at least 5.

This agrees with Moenius's statement that the solutions near Khashin's tableau form a smooth
5-dimensional family $G$.

## Limits

- This is high-precision numerics, not an exact proof. The rank is read from a gap of about
  150 orders of magnitude, and the lower bound on the dimension rests on 3 random perturbations.
- The starting data passed through Moenius's refinement. The original Khashin (2009)
  coefficients were not available.
