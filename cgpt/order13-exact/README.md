# An exact optimal 22-stage method of classical order 13

**[P,X,Q]** The minimum is 22. The project's growth theorem gives at least $5q-8$ stages for odd order $2q+1\ge11$ over any characteristic-zero field. Taking $q=6$ rules out 21 stages even for linear nonautonomous problems. The tableau in [rk13_22_exact.txt](rk13_22_exact.txt) attains the bound for general nonlinear ODEs. [Lower-bound proof](../../realization/growth/PROOF.md) · [Independent check](../../realization/checks/growth/CHECK.md)

This is an exact coefficient representation of the project's existing 22-stage solution. It fixes the two family parameters at $c_2/c_5=1/3$ and $r_2=185957/500000$. It reduces the original 17 unknowns to seven. Every coefficient is a rational function of the unique simultaneous real root of seven explicitly stored rational equations on the specified box. The degree of the coefficient field has not been determined. The largest coefficient is $a_{10,6}\approx119291.293678$ [N]. [Original order certificate](../../realization/checks/order13_nonlinear/CHECK.md)

[P] denotes an algebraic argument, [X] an exact computation, including certified dyadic enclosures, [Q] a result from the indicated project source, and [N] a decimal approximation.

## Using the tableau

The seven coordinates are physical nodes or reflected nodes, with $h_j=1-c_{23-j}$.

| Coordinate | Meaning | Approximate value [N] |
|---|---|---:|
| $a$ | $c_4=c_5$ | 0.484417890623212 |
| $x_6$ | $c_6=c_7$ | 0.107929073567646 |
| $x_8$ | $c_8$ | 0.814394003092059 |
| $x_{10}$ | $c_{10}$ | 2.090504119310948 |
| $x_{11}$ | $c_{11}$ | −0.124191724148873 |
| $h_6$ | $1-c_{17}$ | 1.148320548204264 |
| $h_9$ | $1-c_{14}$ | 0.865931347408263 |

The seven `root` lines specify rational open intervals of width $2^{-277}$. Each `const`, `input`, or arithmetic instruction allocates a register, starting at zero. Each arithmetic instruction uses two earlier registers. Select the common zero of the outputs `eq1` through `eq7` in the product of the seven intervals. The outputs `aI_J` give the 231 entries $a_{ij}$ for $j<i$, the remaining entries of $A$ are zero, `bI` gives the 22 weights, and `cI` gives the nodes $A\mathbf1$. All constants and arithmetic in the file are rational. The archived decimal tableau is used only to generate the initial box and select a convenient sequence of pivots when rebuilding the file. The evaluator requires neither the archived tableau nor an initial guess.

For example, the first five rows give $(c_1,\ldots,c_5)=a(0,1/3,1/2,1,1)$ and

$$
a_{21}=a/3,\qquad
(a_{31},a_{32})=a(1/8,3/8),\qquad
(a_{41},a_{42},a_{43})=a(1/2,-3/2,2),\qquad
(a_{51},a_{52},a_{53},a_{54})=a(1,0,4,1)/6.
$$

From the repository root, the first command verifies uniqueness and writes all coefficients to 110 decimal places (absolute error $<10^{-110}$). The second also reruns the original classical-order certificate and checks the projection of its exact root. The first uses the Python standard library. The second also uses mpmath for the original initial guess.

```sh
python3 -B cgpt/order13-exact/verify.py --digits 110 --output /tmp/rk13_22.txt
python3 -B cgpt/order13-exact/check.py
```

The portable file can be regenerated with `python3 -B cgpt/order13-exact/compile_tableau.py`. The original expressions for the two halves and the joining block come from [halves.py](../../realization/checks/order13_nonlinear/halves.py). The reconstruction of the ten eliminated parameters is in [reduction.py](reduction.py).

## Why the seven equations specify the certified method

**[P,Q]** Start with the root of the 17 equations in the original order certificate. Write $Jf(t)=\int_0^t f(x)\,dx$ and $\langle g,f\rangle=\int_0^1g(1-t)f(t)\,dt$. The left polynomials use the variable $t$ and the reflected ones use $s$. Write $n_i,\hat n_i$ for the polynomial functionals of the two halves. At degree six the spaces to be paired are the kernels of rows 9, 10, 11 on $tP_5$ and $sP_5$, where $P_k$ has degree at most $k$. Each kernel has dimension three. The beta-moment matrix on monomials of degrees 1 through 6 is $G_{ij}=i!j!/(i+j+1)!$ and is nonsingular. Thus the join of the two kernels is equivalent to $\hat n_j^T G^{-1} n_i=0$ for $9\le i,j\le11$, treating the moments as columns. Write $D(n)$ for the polynomial with coefficient vector $G^{-1}n$ and zero constant.

1. **Left stage 9.** Set $p=x_6/a$, $q=x_8/a$. Its six constraints on a nonzero functional give a vanishing determinant. Removing factors that are nonzero on this box leaves a linear equation for $x_9/a$. It gives
   $$
   x_9=a\frac{p(6p^2q-6p^2-15pq+14p+11q-10)}
                 {6p^3(q-1)-15p^2(q-1)+10pq-11p+q}.
   $$
   The scaled left opening through stage 9 agrees with the one used in the [symbolic determinant check](../../realization/one_more/order12_exact/identities.py). This determines $n_9,n_{10}$ and the polynomial $f$ spanning the degree-five kernel after stage 10.

2. **Reflected scale $C$ and moments $\kappa,v$.** Let $g$ span the analogous reflected degree-five kernel after stage 10. The completed left kernel contains $Jf,(t-x_{11})f$ and the reflected kernel contains $Jg,(s-h_{11})g$. Pair the two sets. Transferring $J$ across the pairing and using $tJf=J(tf)+J^2f$ gives
   $$
   (1-h_{11}-x_{11})\langle g,Jf\rangle=0.
   $$
   The two middle nodes are distinct, so $U(w)=\langle w,Jf\rangle$ vanishes on $g$. Since $U$ annihilates the completed right kernel, it is in the span of $\hat n_9,\hat n_{10},\hat n_{11}$. Only the last of these is nonzero on $g$, so $U$ is in the span of the first two. On $sP_4$, $U J$ therefore annihilates the common kernel after stage 9. It belongs to the span of the three functionals
   $$
   w'(C)+\kappa w'(0),\qquad w''(C),\qquad \kappa w''(0)+v w'(0).
   $$
   Indeed $\hat n_{10}$ kills $J$ of that kernel by construction and $\hat n_9 J=\hat n_7$ on polynomials vanishing at zero.

   Put $u_j=\langle s^j,J^2f\rangle$ and $m_j=u_j/j$. For $j=3,4,5$ the terms supported at zero disappear, leaving $m_j=A C^{j-1}+B(j-1)C^{j-2}$. Consequently
   $$
   m_3 C^2-2m_4 C+m_5=0,\quad
   A_*=A C^3=3m_3 C-2m_4,\quad
   B_*=B C^3=m_4 C-m_3 C^2.
   $$
   At $j=1,2$ elimination of the third functional's multiplier gives
   $$
   2\kappa[u_1 C^3-(1+\kappa)A_*]
      -v[u_2 C^3-2C A_*-2B_*]=0.
   $$
   Now treat $C$ as indeterminate $X$. The two join constraints $\hat n_9(D(n_i))=0$, $i=9,10$, solve linearly for $\kappa(X),v(X)$ because $\hat n_9(w)=w''(X)+\kappa w''(0)+v w'(0)$. Reduce the last displayed equation modulo $m_3X^2-2m_4X+m_5$. Its remainder $r_0+r_1X$ has $r_1\ne0$ on the certified branch. Hence **$C=-r_0/r_1$** is rational in the left data and so are $\kappa,v$. This eliminates the choice between the two quadratic roots.

3. **Remaining join coordinates.** Give $n_{11}$ the prescribed moments $(n(t),n(t^3),n(t^6))=(0,1,0)$. Its three free moments solve the three constraints from $Jf,(t-x_{11})f,D(\hat n_9)$. This recovers $s_L=n_{11}(t^2)$. Take a basis $g_1,g_2$ of the degree-five kernel after reflected stage 9. Construct $\hat n_{10}$ with the standard normalization $(\hat n(s),\hat n(s^6))=(1,0)$ by killing $Jg_1,D(n_9),D(n_{10}),D(n_{11})$. Recover $h_{10}=\hat n_{10}(s g_1)/\hat n_{10}(g_1)$. The residuals on $Jg_2,(s-h_{10})g_2$ give `eq1` and `eq2`. Now $g=\hat n_{10}(g_2)g_1-\hat n_{10}(g_1)g_2$. Construct $\hat n_{11}$ with moments $(0,1,0)$ at degrees $(1,3,6)$ by killing $D(n_9),D(n_{10}),D(n_{11})$. Recover $h_{11}=\hat n_{11}(sg)/\hat n_{11}(g)$ and $s_R=\hat n_{11}(s^2)$. The nonsingular linear solves are checked on the original root enclosure.

4. **Endpoint and repeated-node mixing.** Write $z_i$ for the reflected components of the unscaled defect column called $t$ in the original certificate, $e_i$ for the column called $\eta$, and $T_i=z_i/e_i$. Count reflected stages starting at 1. The endpoint equation is $z_1=0$ by Lemma C. For fixed remaining data, $z_1$ is affine in $1/r_3$ and independent of the mixing parameter. To see this, the endpoint weight of the normalized four-stage opening is
   $$
   \frac12-\frac1{6r_2}+\frac{1-2r_2}{12r_2r_3}.
   $$
   Writing $w$ for this weight, the three initial rows used to extend the half have endpoint components $1,0,Cw$. Every later row's endpoint component is a linear combination of earlier endpoint components divided by its fixed node. The coefficients in this combination are determined by the polynomial functionals alone. The join is linear in this column for the fixed reflected endpoint. Thus two evaluations $t_a,t_b$ of $z_1$ at $r_a=1/5,r_b=1/4$ give $r_3=(t_a-t_b)/(t_a/r_b-t_b/r_a)$.

   Set $u=\theta/(1-\theta)$. In the unmixed chart the pair of entries in positions 4 and 5 of each reflected row, $z$, and $e$ changes by $(v_4,v_5)\mapsto(v_4-u v_5,(1+u)v_5)$ since these stages share a node. For a row $R$ this gives
   $$
   E(u)=E(0)+\frac{u(T_4-T_5)(e_5 R_4-e_4 R_5)}{e_4-u e_5},\qquad
   E(0)=\sum_i R_i T_i.
   $$
   The reflected stage-7 row gives $u$ by a linear solve, then $\theta=u/(1+u)$. Three more rows of $E$ (reflected stages 8, 9, 10), followed by $H,M$ of the original certificate, are `eq3` through `eq7`.

**[P,X] Identification and exact order.** Every step above applies to the original certified root. Its projection therefore zeros all seven equations and its ten other parameters are exactly the stated rational functions. [check.py](check.py) checks all divisions on the original enclosure and strict containment of its seven projected coordinates in the box written in the tableau file. [verify.py](verify.py) certifies that the seven-equation Krawczyk image is strictly inside that box and that $\lVert I-YF'(X)\rVert_\infty<0.02$. Hence the projected zero is the unique zero there. Its nonsingular Jacobian also implies algebraicity after clearing denominators. This one-direction argument suffices to transfer the original classical-order proof even though some original equations were dropped in the reduction. Lemmas A–E of that proof imply all 20,299 rooted-tree conditions through order 13 as exact equalities.

**[X]** As an additional check, both coefficient reconstructions agree with the archived values to absolute error $<10^{-104}$. One order-14 condition fails with a certified sign,
$$
\sum_{i=1}^{22} b_i c_i^{13}-\frac1{14}=-0.0000004763058113
\quad\text{to absolute error less than }10^{-16}.
$$
Thus the exact classical order is 13. The [verification log](check.log) includes both Krawczyk computations, all 271 nonvanishing checks from the original construction, and the consistency check on all rooted trees through order 13.
