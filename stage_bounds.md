# Known bounds on the minimum number of stages of explicit Runge–Kutta methods

Notation: $s_{\min}(p)$ is the smallest number of stages $s$ for which an explicit
Runge–Kutta method of order $p$ exists. (This is OEIS A187102.)

Compiled 2026-12-02. Item (†) is supported only by a secondary source; the primary
source could not be accessed.

| order $p$ | lower bound | best known upper bound | status | source of upper bound |
|---|---|---|---|---|
| 1–4 | $p$ | $p$ | exact | classical |
| 5 | 6 | 6 | exact | lower bound: Butcher 1964/1965 (†) |
| 6 | 7 | 7 | exact | lower bound: Butcher 1964/1965 (†) |
| 7 | 9 | 9 | exact | lower bound: Butcher 1965 (†) |
| 8 | 11 | 11 | exact | Curtis 1970; lower bound Butcher 1985 |
| 9 | 13‡ | 13 | exact‡ | Khashin 2009 (numerical, with filtrated simplifying assumptions); Moenius 2026 (exact algebraic coefficients, preprint, not peer reviewed; order 9 verified exactly here) |
| 10 | 14‡ | 15 | open | Stepanov 2025 (ETNA 63, analytic derivation). Earlier: 16 (Zhang 2024, numerical), 17 (Hairer 1978; Ono 2003; Feagin 2007), 18 (Curtis 1975) |
| 11 | 15‡ | 18§ | open | §2026-12-04, this project: an EXACT order-11 method with 18 stages (coefficients in the degree-8 field of the Lobatto-7 nodes), all 3047 order conditions verified exactly by two independent scripts (`analysis/certify18/`, `search/solutions/s18_p11_exact_lob18_k156A.txt`); not peer reviewed. Previously 25 (Feagin's order-12 method). Numerical 19- and 18-stage methods: FINDINGS 20, 25 |
| 12 | 16‡ | 25 | open | Feagin 2012 (NPSC 20), with embedded order 10 |
| 13 | 17‡ | 35 | open | Feagin's order-14 method (monotonicity, see notes); no method built for order 13 found |
| 14 | 18‡ | 35 | open | Feagin (NPSC 20, 2012; SciML also cites Numer. Algorithms 2009), with embedded order 12 |
| general $p$ | $p+4$ for $p\ge 9$‡ | $p(p-1)/2+1$ | | lower: Butcher 1985; upper: extrapolation of explicit Euler |

## Notes

- **External claims, 2026-12-04 (FINDINGS 31; AI-generated, not peer reviewed, not checked here).** D. K. Zhang's
  repository `dzhang314/RKResearch` claims s_min(11) = 17 (lower bound and a 17-stage witness, Lean, checked on Palomar),
  s_min(9) >= 13 in Lean, and over ordered fields order 10 >= 15 (so s_min(10) = 15), 12 >= 19, 13 >= 20, 14 >= 21.
  The table above does not yet include these.

- **‡ Lower bounds p+4 (this project, 2026-12-04; computer-assisted, not peer reviewed).** No explicit RK method
  of order 9 has 12 stages, so $s_{\min}(9)=13$ (13-stage order-9 methods exist: Khashin 2009, Moenius 2026,
  and this project's). More generally $\mathrm{Sp}_n(9,12)=\emptyset$ for $0\le n\le 11$, hence $s\ge p+4$ for
  $9\le p\le 20$ (peeling, Lemma 1), and for every $p\ge9$ via a symbolic-$n$ elimination (FINDINGS 29). Proof:
  (B) = F(n,9,12) for all integer $n\ge0$ (FINDINGS 28) and (A) = F(m,8,11) for all integer $m\ge0$ (FINDINGS 29;
  last step an exact Gröbner elimination, per $m$ for $m\le12$ and with $m$ symbolic in general, the symbolic step
  implemented twice independently),
  with Butcher 1985 ($\mathrm{Sp}_n(8,10)=\emptyset$) and Butcher 1965. Only spine order conditions are used.
  Each piece was checked independently by a separate agent (`analysis/proof/CHECK_*.md`).

- **Orders up to 8.** The values $1,2,3,4,6,7,9,11$ are the terms of OEIS A187102.
  Stepanov (ETNA, 2025) and Zhang (2019 thesis, Thm. 1.27) state them too.
- **Lower bounds (†).** Zhang, Thm. 1.27, citing Butcher 1964 [J. Austral. Math. Soc.
  4, 179–194], 1965 [Math. Comp. 19, 408–417] and 1985 [BIT 25, 521–540] jointly, gives:
  $s\ge p+1$ for $p\ge5$; $s\ge p+2$ for $p\ge7$; $s\ge p+3$ for $p\ge8$.
  The 1985 bound is confirmed by the BIT abstract and by Stepanov. The split between the
  1964 and 1965 papers was not checked, because the AMS site refused access (HTTP 403).
  No stronger lower bound for any $p\ge9$ was found. Zhang says "nothing is currently
  known" beyond these for $p\ge9$.
- **General upper bound.** Zhang, Prop. 1.28: Richardson extrapolation of $p$ runs of
  explicit Euler with step sizes $h, h/2, \dots, h/p$ is an explicit RK method of order $p$
  with $s = 1 + \sum_{j=1}^{p}(j-1) = p(p-1)/2+1$ stages, since the first stage is shared.
  This gives 46 stages for $p=10$. It is far weaker than the specific constructions for every
  $p\le 14$.
- **Monotonicity.** $s_{\min}(p)\le s_{\min}(p+1)$, because a method of order $p+1$ also has
  order $p$. So the upper bound for $p$ is the smallest stage count known for any order
  $\ge p$. This gives the order-11 and order-13 entries. An earlier version of this table
  wrongly listed the extrapolation bounds 56 and 79 for them.
- **Order 9, 13 stages.** Khashin (Canad. Appl. Math. Quart. 17(3), 2009) found the
  method numerically. Moenius (Zenodo preprint, Nov 2026) claims exact algebraic
  coefficients, with all 486 order conditions verified in exact arithmetic. This is a
  different method from Khashin's.
  **Checked here (2026-12-02):** `verify_moenius13.py` was written without reading or running
  the preprint's scripts. It works in $R = \mathbb{Q}[t,y]/(F(t),\,y^2-P_1(t)y-P_0(t))$, with
  $t=c_3$, $y=c_{12}$, $\deg F = 8$, using the deposited data (copy in
  `data/moenius13_order9_tower.json`, SHA-256 matches the paper). Results:
  - All 486 conditions $b^T\Phi(t)=1/\gamma(t)$, $|t|\le 9$, reduce to 0 in $R$, with $c = A\mathbf 1$.
  - The bushy order-10 condition fails.
  - A perturbed tableau fails, which shows the checker can detect a violated condition.
  - $F$ has 8 sign changes in $[0,1]$, isolated with rational endpoints, so all its roots are
    real. $D=P_1^2+4P_0>0$ on every isolating interval, by exact interval arithmetic. That gives
    16 real points $(t_0,y_0)$, and evaluation at any of them is a ring homomorphism to
    $\mathbb{R}$, so each is a real 13-stage method of order 9.
  The claims that $K$ is a field of degree 16 and totally real were not checked; the bound
  does not depend on them. So $s_{\min}(9)\le 13$ holds rigorously, provided this checker
  is correct.
- **Order 10, 15 stages.** Stepanov, published in ETNA 63 (2025) 609–626 (received Sept 2025,
  accepted Nov 2025). The paper derives a 7-parameter family analytically, with
  coefficients in a quadratic extension of $\mathbb{Q}(\alpha,\beta)$, where $\alpha,\beta$
  are the interior 6-point Lobatto nodes. Order 10 follows from the construction, through
  simplifying assumptions and reductions of the order conditions. The paper does not report
  an independent check of all 1205 conditions. Exact values for the recommended member are at
  doi:10.5281/zenodo.15429897.
  **Checked here (2026-12-02):** `verify_stepanov15.py` evaluates all 1205 conditions
  $b^T\Phi(t) = 1/\gamma(t)$, $|t|\le 10$, in exact arithmetic in $\mathbb{Q}(\alpha,\sqrt3)$
  for the Zenodo coefficients (copy in `data/stepanov15_order10.txt`). All 1205 hold exactly,
  and $c_i=\sum_j a_{ij}$ holds. All 1842 conditions of order 11 fail, so the order is exactly 10. The abstract contrasts this "analytically derived" result with
  Zhang's 16-stage method, which was "found by numerical search".
- **Order 10, 16 stages.** Zhang (Numer. Algorithms 96, 2024) found this method by
  numerical search, without simplifying assumptions. There is no formal proof of order.

## References

- J. C. Butcher, On Runge–Kutta processes of high order, J. Austral. Math. Soc. 4 (1964) 179–194.
- J. C. Butcher, On the attainable order of Runge–Kutta methods, Math. Comp. 19 (1965) 408–417.
- J. C. Butcher, The non-existence of ten stage eighth order explicit Runge–Kutta methods, BIT 25 (1985) 521–540. doi:10.1007/BF01935372
- A. R. Curtis, An eighth order Runge–Kutta process with eleven function evaluations per step, Numer. Math. 16 (1970) 268–277.
- A. R. Curtis, High-order explicit Runge–Kutta formulae, their uses, and limitations, J. Inst. Math. Appl. 16 (1975) 35–52.
- E. Hairer, J. Inst. Math. Appl. 21 (1978) 47–59 (title not checked).
- T. Feagin, A tenth-order Runge–Kutta method with error estimate, Proc. IAENG Conf. Sci. Comput. (2007).
- T. Feagin, High-order explicit Runge–Kutta methods using m-symmetry, Neural Parallel Sci. Comput. 20 (2012) 437–458.
- S. I. Khashin, A symbolic-numeric approach to the solution of the Butcher equations, Canad. Appl. Math. Quart. 17(3) (2009).
- D. K. Zhang, Discovering new Runge–Kutta methods using unstructured numerical search, undergraduate thesis, Vanderbilt (2019), arXiv:1911.00318; published as: An explicit 16-stage Runge–Kutta method of order 10 discovered by numerical search, Numer. Algorithms 96 (2024) 1243–1267. doi:10.1007/s11075-024-01783-2
- M. Stepanov, On Runge–Kutta methods of order 10, ETNA 63 (2025) 609–626. doi:10.1553/etna_vol63s609, arXiv:2504.17329
- M. Moenius, An explicit 13-stage Runge–Kutta method of order 9 with exact algebraic coefficients, Zenodo preprint (2026). doi:10.5281/zenodo.23874041
- OEIS A187102, https://oeis.org/A187102
