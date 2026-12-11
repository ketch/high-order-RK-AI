# Check B of `realization/effective_order/seff6/NOTES.md` (S_eff(6) = 6 and the linear-problem results)

Checker B, 2026-12-11, for the realization supervisor. Focus: the certificate. Labels: [P] proved by hand,
[X] exact (rational) computation, [I] interval (ball) arithmetic, [N] numerical, [Q] quoted.

## Verdict: holds (two small corrections to the text, neither affecting a result)

1. S_eff(6) = 6 [P + I + Q]: confirmed. My own Krawczyk test (own code, own formulation) certifies a real zero of the
   square system near both stored (6,6) boxes, and my enclosures lie inside the author's boxes.
2. S_eff^lin(7) = 7 [P + I] and S_eff^lin(8) <= 9 [P + I]: confirmed in the same way.
3. In addition (not claimed by the author), the certified methods have effective order **exactly** 6, 6
   (all trees), 7 and 8 (caterpillars) [I + X + P], see Section 5.

Corrections:

- NOTES Section 1, bullet "d(•) = 0 is used throughout": the free normalization is e_theta·d (e_theta first,
  then d), not d·e_theta. With d·alpha = e·d, e_theta·d·alpha = e_theta·e·d = e·e_theta·d, while d·e_theta is
  not a processor in general. [N, 120 digits, `logs/normalization_b.log`: at the m66_2 zero with theta = 0.3,
  max |E| = 1e-121 for e_theta·d, 0.036 for d·e_theta.] The proof does not use this remark (imposing d(•) = 0 is
  allowed for existence). It matters only for uniqueness or nonexistence arguments.
- NOTES Section 2.3, table column "distance of the zero from the stored numerical method": the values (4.6e-5,
  1.5e-5, 6.4e-5, 2.6e-5) are the distances over the *free* a, b coordinates. I reproduce them exactly. Counting the
  fixed coordinates (rounded to 4 decimals) too, they are 4.6e-5, 1.8e-5, 6.4e-5, 4.1e-5. This is a wording issue only.

## 1. Own Krawczyk test on the author's square systems (task item 1)

Code: `trees_b.py` (trees as nested tuples, admissible cuts built recursively, composition, RK weights,
forward-mode differentiation), `eff_b.py` (square systems), `cert_b.py` (Newton, Krawczyk),
`run_cert.py` (driver). It shares no code with `seff6/bseries.py`, `cert.py` or `ballc.py`. I rebuilt the system
from the NOTES description (2.2). Ball arithmetic: python-flint 0.9 `arb`/`arb_mat`, 1200 bits.
Krawczyk: X = x0 + [-r, r]^n with r = 1e-50 (the author uses 1e-60), x0 an exact dyadic point, Y = inverse of the
midpoint Jacobian at x0, F'(X) enclosed by forward differentiation in balls over X, fixed values entered as balls of
the exact rationals, 1/gamma(t) as exact rational balls. PASS iff |(K - x0)_i| < r for every i. Then F has exactly
one zero in X, and that zero lies in K.

Two formulations, both with the author's fixed coordinates and exact values:
- form d: d·alpha = e·d (Butcher and Sanz-Serna 1996, eq. (14); the author's form);
- form beta: alpha·beta = beta·e with beta in H (beta = d^(-1), the project's convention); Lemma 3 and
  Proposition 4 hold for this form with the same proof (Section 4 below), so its zeros also have effective order p.

[I] Results (`logs/cert_*.log`):

| box | n | form d: PASS, max abs(K - x0), norm of (I - Y F'(X)) | form beta: PASS, max abs(K - x0), norm of (I - Y F'(X)) | my enclosure inside the author's box |
|---|---|---|---|---|
| m66_2 | 26 | yes, 9.7e-94, 9.7e-44 | yes, 4.2e-93, 4.2e-43 | yes (both forms, all 26 coordinates) |
| m66_8 | 26 | yes, 2.5e-92, 2.5e-42 | yes, 3.9e-92, 3.9e-42 | yes |
| l77_11 | 39 | yes, 9.8e-93, 9.8e-43 | yes, 4.5e-92, 4.5e-42 | yes (39) |
| l89_3 | 73 | yes, 2.5e-89, 2.5e-39 | yes, 7.1e-89, 7.1e-39 | yes (73) |

"Inside the author's box": every coordinate of my enclosure K lies within 1e-60 of the author's 400-digit midpoint
(`seff6/data/*.json`; the largest deviation is the size of my enclosure, at most 7.1e-89). For form beta, the a and b
coordinates are compared directly, and d = beta^(-1) is computed in ball arithmetic from K and compared on the
author's d coordinates. So my certified zero is in the author's box. Both certify uniqueness in their boxes, so it is
the same zero. The author's figures scale as expected with the radius (contraction norm ~ r, max |K - x0| ~ r^2:
9.7e-54 and 9.7e-114 at r = 1e-60 against my 9.7e-44 and 9.7e-94 at r = 1e-50 for m66_2).

Start points: the stored numerical methods (`effective_order/methods/s6_p6_eff_p6test_2.txt`, `_8`,
`s7_p7_eff_cat_p7s7C_11.txt`, `s9_p8_eff_cat_p8s9D_3.txt`). The processor is found independently, order by order,
by linear least squares over *all* trees, not restricted to H. Its H-defect is 1e-127 to 1e-130 [N], which
confirms numerically that the processor lies in H, as FINDINGS 171 states.

## 2. Different fixed coordinates (task item 2)

For every case (not only (6,6)), with both forms, I chose the fixed coordinates myself: the best-conditioned of 600
random sets that contain a weight b_i and none of the author's coordinates. The values are the start values rounded
to 3 decimals. [I] All pass (`logs/cert_*.log`, part (2)):

| case | own fixed coordinates (exact) | n | PASS (form beta / form d) | distance of a, b from the stored method |
|---|---|---|---|---|
| (6,6) near _2 | a31 = -77/200, a53 = -27/100, b4 = -81/500 | 26 | yes / yes | 4.6e-3 |
| (6,6) near _8 | a62 = 12159/500, b1 = 301/1000, b5 = 217/1000 | 26 | yes / yes | 2.9e-2 |
| (7,7) cat | a61 = 93/100, a65 = 487/1000, a74 = -207/250, b3 = -737/1000 | 39 | yes / yes | 1.0e-3 |
| (9,8) cat | a63 = -4/25, a74 = -1387/250, b3 = -123/500 | 73 | yes / yes | 3.9e-2 |

These are new certified methods (other points on the same solution families), stored in `methods/` with their beta
values. The project's independent checker `effective_order/check_indep.py` (110 digits) gives residuals
8.3e-112, 1.7e-111, 2.5e-111, 1.5e-111 and classical order 3 for all four [N] (`logs/indep_own.log`).
At (9,8) this choice is badly conditioned (smallest singular value 3.7e-9). For form beta, direct Newton from the
start diverged, and a 20-step homotopy in the fixed values converged. The Krawczyk test then passed with a
contraction norm of 8.1e-39.

## 3. Negative controls (task item 3)

[I] In each case, at the certified x0 of part 1 (form d), the following must fail, and they all fail
(`logs/cert_*.log`, part (3)):
- one fixed value + 1e-40;
- one equation perturbed (1/gamma(t) + 1e-40 for one order-p tree);
- box center shifted by 1e-45 in a21 (r = 1e-50; the box misses the zero);
- r = 1e-2 (no contraction);
- the other product order (alpha·d - d·e) evaluated at the form-d zero.

A positive control with r = 1e-80 passes. Exact tests of the code (`tests_b.py`, `logs/tests_b.log`, 0 failures)
[X]:
- tree counts and caterpillar counts;
- the composition equals the concatenated tableau ("first, then") on all 85 trees of order <= 7, and the reversed
  product does not;
- Butcher and Sanz-Serna (1996) eqs. (9)-(12) reproduced literally (with their cd = "d first, then c"), and
  associativity.

## 4. The reduction (Lemmas 1-3, Proposition 4) and the lower bounds (task item 4)

- Lemma 2 [P]: I re-derived it by hand. Expanding (chi·psi)([v]), (chi·psi)(v∘•) and (chi·psi)(•)(chi·psi)(v) over
  the trunks R of v gives delta_chi(v) + sum_R chi(P_R) delta_psi(R). [X] Also on all v <= 7 with random rational
  characters.
- Lemma 1 [P]: Phi([v]) = A Phi(v), Phi(v∘•) = C Phi(v). [X] Random rational D(1) tableaux, s = 5, 6, 7, all
  v <= 7. Negative control: a non-D(1) tableau is not in H.
- Lemma 3 [P, X]: the identity E([v]) + E(v∘•) = E(v) holds exactly for a random D(1) alpha and random g in H, in
  both forms, for p = 6, 7 (all trees) and p = 8, 9 (caterpillars). E on order-p trees does not depend on g on
  order p. Negative control: g not in H breaks the identity.
- Proposition 4 [P]: I checked the induction. The case n = 2 uses [•] = •∘•. For n >= 3, every [v] has v∘• of
  root degree >= 2 in the system [X: orders <= 6 for all trees, <= 8 for caterpillars]. In the caterpillar case, trunks and hanging pieces of
  caterpillars are caterpillars [X, all caterpillars <= 9]. The counts 29/26, 43/39, 76/73 agree.
- Lower bound S_eff(p) >= p (`connections/NOTES.md` Prop. 2, quoted in FINDINGS 171) [P]: I re-read the proof; it is
  correct. On chains the composition is the product of power series [X, n <= 9]. So R_alpha is conjugation-invariant
  and must equal exp(z) mod z^(p+1). For an explicit s-stage method, b A^(n-1) 1 = 0 for n > s [X, sample]. So
  s >= p.
- Linear-problem version (NOTES 2.5) [P]: chains are caterpillars, the caterpillar product restricted to chains is
  the same power-series product, and constant M is a special case of y' = M(t) y. The argument applies verbatim.
  Consistency [I]: at all four certified zeros, b A^(n-1) 1 contains 1/n! for n <= p. For (9,8), b A^8 1 = -3.68e-6.

## 5. Stored method files and effective order exactly p (task item 5)

`order_b.py`, `logs/order_*.log`, on my enclosure (form d, the author's fixed values):
- [I] Every a, b value in `seff6/methods/*_cert_*.txt` (110 digits) lies within 1e-60 of the certified zero
  (deviation <= 5e-89). The beta lines (orders < p) agree with beta = d^(-1) computed from my enclosure to 5e-93
  or better.
- [I] E(t) contains 0 on all 37 trees (resp. 64, 128 caterpillars) of order <= p. Classical order is exactly 3:
  the order-3 conditions contain 0, and two order-4 conditions exclude 0. All b_i are nonzero (smallest |b_i|:
  0.021, 0.083, 0.11, 0.0029). c_s = 1.
- **Effective order p+1 fails** [I + X + P]:
  1. With d(•) = 0, the processor is unique through order p-1. If d and d' both work, then c = d'·d^(-1) commutes
     with e through order p and has c(•) = 0. At the lowest order k >= 2 where c is nonzero, (c·e - e·c) on
     order-(k+1) trees is L_k(c_k), with L_k(g)(t) = [t = [C]] g(C) - (sum over leaves of g(t minus the leaf)).
  2. L_k is injective for k = 2..6 (all trees) and k = 2..8 (caterpillars) [X, exact ranks in `tests_b.py`; L
     cross-checked against the composition].
  3. Normalizing d(•) = 0 is free (via e_theta·d, see the correction above).
  4. Then E on order-(p+1) trees is affine in d on order p. A (T_p + 1)-square minor of the augmented matrix
     [J | rhs], evaluated in balls over the enclosure, has determinant excluding 0:
     9.51e7 +/- 4.7e2 (m66_2), 5.13e6 +/- 44 (m66_8), 9.83e11 +/- 4.8e6 (l77_11, caterpillars of order 8),
     -4.80e28 +/- 7.5e22 (l89_3, caterpillars of order 9).

  So the effective orders are exactly 6, 6, 7 (linear problems) and 8 (linear problems). The least-squares
  residuals at order p+1 are 3.3e-2, 1.4e-3, 4.4e-5 and 1.3e-5 [N].

## 6. Not checked here, and remarks

- I did not rerun the author's `run.sh` or read `cert.py`/`ballc.py` (by design: no shared code). That
  `h_extend` in the author's code builds d as stated is implied: my independently built system has the same zero.
- Remark (the author's [H] remark, unchanged): the effective order here uses B-series processors (Butcher and
  Sanz-Serna 1996). I did not check whether the processors can be realized by RK tableaux (Butcher 1969).
- The author's Section 6 (11-stage, order 9, linear problems; rank-deficient Jacobian) was not examined.

## 7. Files and reproduction

`trees_b.py`, `eff_b.py`, `cert_b.py`, `run_cert.py`, `order_b.py`, `tests_b.py`, `normalization_b.py`, `run.sh`;
`logs/` (cert, order, tests, normalization, indep_own); `data/box_*.json` (my enclosures: form d with the author's
fixed values, 150-digit K midpoints and radii; own-fixed form-beta x0); `methods/*_chkB_own_*.txt` (four new
certified methods with beta values). Runtime: under 1 s per (6,6) case, 1-2 s for l77_11, about 40 s for l89_3 (the
homotopy). The runs used workstation cores 9 and 58, one process each, under a 16 GB cap (`ulimit -v`); I did not measure peak memory. The exact tests take 1 s on the
laptop.
