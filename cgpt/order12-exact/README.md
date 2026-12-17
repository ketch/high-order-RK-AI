# An exact optimal 19-stage method of classical order 12

The tableau is in **`rk12_19_exact.txt`**. It represents the project's small-coefficient solution by three successive univariate real algebraic roots and rational operations. All 171 strictly lower-triangular entries of $A$, all 19 weights, and all 19 nodes are named outputs. The largest absolute coefficient $\max_{i,j}|a_{ij}|$ is about 4.18. The usual explicit RK convention is $c=A\mathbf1$.

**[Q,P,X] Optimality.** The theorem in `../../realization/growth/PROOF.md` gives $s\ge5q-11$ at $p=2q\ge12$, over every field of characteristic zero. Taking $q=6$ gives 19. The existence and classical-order argument for this family is in `../../realization/checks/one_more_order12_nonlinear/CHECK.md`, Sections 1–5, with the repeated-node case in `../../realization/one_more/order12_opt/NOTES.md`, Section 6. The construction below identifies an individual tableau exactly. [P] denotes a derivation, [X] an exact calculation including certified rational enclosures, [Q] a result from the project, and [N] a decimal approximation.

## Reading the tableau

The file uses three inputs $d=1-c_{16}$, $z=c_9$, $h=1-c_{14}$. A `const`, `input`, or arithmetic instruction allocates the next register, numbered from zero. An arithmetic instruction applies its indicated operation to two preceding registers. An `out` line names a register. All constants and interval endpoints are rational. Select the roots in order.

| Input | Exact equation in the file | Approximate value [N] |
|---|---|---:|
| $d$ | Polynomial `P` with coefficients in descending order | 0.655030066005553467 |
| $z$ | `quadratic` = 0 over $\mathbb{Q}(d)$ | 0.859428282195670906 |
| $h$ | `tail` = 0 over $\mathbb{Q}(d,z)$ | 0.877691108810219173 |

The three open intervals in the `root` lines each contain exactly one zero of the indicated equation [X]. For the last equation the file gives a rational expression. Its numerator defines the selected root since every retained divisor used by that expression is certified nonzero throughout the final isolating interval with the preceding roots fixed. After setting the roots, read `ai_j` for $i>j$, `bi` for the weights and `ci` for the nodes. The other entries of $A$ are zero.

For example, with $a=c_4$, the opening gives $a_{21}=191a/500$, $c_3=c_8=a/2$, $c_4=c_5=a$, $c_6=c_7$, and $(a_{51},a_{52},a_{53},a_{54})=a(1,0,4,1)/6$. The rational choices of free parameters are $c_{11}=93/250$, $r_2=427/1000$, and $c_2/a=191/500$.

## The degree-12 field and the quadratic

**[P,X]** On this branch set $m=a/2$, $x=c_6$, and choose

$$
  F(0)=0,\qquad F'(t)=t(t-a)(t-m)(t-x)=t(t^3+B t^2+C t+E).
$$

This choice exploits the repeated midpoint $c_8=c_3$. In the left-half construction the two rows at stages 7 and 8 impose $F(x)=T F(a)$, $F(m)=U F(a)$. Put $q(t)=t(t-a)$, $I=\int_0^t q(v)^2\,dv$, $T=I(x)/I(a)$, and $U=[I(m)-(m-x)q(m)^2]/I(a)$. The two evaluation identities follow by integration of the displayed $F'$. The four named nodes are the zeros of $F'$.

Write $p_j=[j(j+1)]^{-1}\int_0^1(1-t)^{j+1}F(t)\,dt$. The three reflected moment equations $p_{j+1}=d p_j$, $j=2,3,4$, are linear in $B,C,E$. With $D=165d^3-180d^2+54d-4$, their solution is

$$
 B=\frac{-4(3d-1)(15d^2-11d+1)}D,\quad
 C=\frac{2(297d^3-308d^2+87d-6)}{11D},\quad
 E=\frac{-4(55d^3-55d^2+15d-1)}{55D}.
$$

For $g(t)=t^3+Bt^2+Ct+E$, both $g(a)$ and $g(a/2)$ vanish. The resultant in $t$ of the denominator-cleared $g(t),8g(t/2)$ has two cubic factors and this irreducible degree-12 factor [X].

$$
\begin{aligned}
 P(d)={}&2415265875d^{12}-9861711750d^{11}+17807355225d^{10}
 -18756500400d^9+12805145925d^8\\
 &-5957353050d^7+1933553655d^6-440652480d^5
 +69937520d^4-7535520d^3+522908d^2-20976d+368 .
\end{aligned}
$$

Euclidean division gives $a=E(6B^2-21C)/(9C^2-7EB-2CB^2)$, then $x=-B-3a/2$.

Here is the quadratic that selects the next two nodes. Set $N(t)=t(t-a)(t-x)(t-m)$, and let $L_6$ be the shifted Legendre polynomial of degree 6. For a polynomial $v$, write

$$
 V(v)=\big(v'(0),\ v'(x)-T v'(a),\ v'(m)-U v'(a)\big).
$$

Form the determinant with rows $V((t-z)N),V((t-z)tN),V(tL_6')$. It has degree two in $z$. Normalize to $z^2+l z+k$, take the indicated root for $c_9$, and set $c_{10}=-l-z$. The checker substitutes these values into all nine original middle equations in $\mathbb{Q}(d)[z]/(z^2+lz+k)$, where all nine reduce exactly to zero. This also verifies the branch choice independently of the determinant derivation.

The quadratic is irreducible over $\mathbb{Q}(d)$ [P,X]. Modulo 101, $d=12$ is a simple root of $P$ and the monic quadratic specializes to $z^2+13z+45$. The discriminant 90 is a nonsquare there. The simple root lifts to $\mathbb{Q}_{101}$. A unit square in that field has square residue. Thus $d,z$ already generate a degree-24 subfield of the tableau coefficients.

## A univariate equation for the last root

**[P]** Write $r=h_3/d$ for the third node of the reflected opening, with $h=h_6$ fixed. The unscaled endpoint defect, called `tr[0]` by the project join and denoted $T_{19}(r,h)$ here, is affine in $1/r$. To see this, the endpoint quadrature weight of the normalized four-stage opening with nodes $0,r_2,r,1$ is

$$
  \tfrac12-\tfrac1{6r_2}+\frac{1-2r_2}{12r_2r}.
$$

The order-3 row from the opening scales this weight by $d$. In subsequent annihilating rows the old endpoint entry is a linear combination of earlier endpoint entries divided by the new node. The combination coefficients depend only on the moment functionals, which are fixed for fixed $h,d,h_8,\rho,\sigma$. The endpoint components of the three order-5 rows therefore remain affine in $1/r$. In the join, the polynomial for the endpoint is obtained from these three components by a fixed linear solve. Its reflected node is exactly 1, so the final evaluation giving $T_{19}$ also preserves this affine dependence.

At $r_a=3/5$, $r_b=2/3$, let $T_a,T_b$ be the two endpoint defects. Then

$$
 r(h)=\frac{T_a-T_b}{T_a/r_b-T_b/r_a}
$$

makes $T_{19}=0$. At the common node $y_0=1-d$ of stages 15 and 16, the two terms cancel out of $S_1-y_0S_0$, where $S_j=\sum_i b_i c_i^j t_i^2$ uses the scaled defect $t$. All other contributions to this difference are independent of the stage mixing parameter. Evaluate this difference at $r(h)$ to obtain the scalar `tail`. Finally $S_0=0$ determines the mixing parameter rationally. With $u=\theta/(1-\theta)$, multiplying by the one remaining affine denominator makes that equation linear in $u$. The formulas are in `method.py`. The file of arithmetic instructions includes their fully specified evaluation and that of the join.

## Proof of classical order and reproduction

**[P,X,Q]** The two reflected moments and the endpoint defect vanish by the last construction. Together with the nine field identities they give the twelve equations in the all-tree proof. To check its nondegeneracy hypotheses for this particular root, `check.py` reruns the project's original two Krawczyk tests and checks that all twelve parameters from our root lie within $10^{-65}$ of their certified centers in boxes of radius $10^{-60}$. The project certificate verifies 131 nonzero quantities and the defect-space argument in Section 5 of its proof implies all 7,813 rooted-tree conditions. The separate residual-enclosure test is recorded in the log. For the order-13 star tree, direct certified evaluation gives

$$
 -8.843\,10^{-8}<\sum_i b_i c_i^{12}-1/13<-8.841\,10^{-8}.
$$


Run the following commands from this directory.

```sh
python3 -B evaluate.py --digits 110 --output /tmp/rk12_19_decimals.txt
python3 -B check.py
python3 -B derive_middle.py
```

The first command uses Python's standard library and the project's existing integer-ball routines. It certifies each root by opposite endpoint signs and a derivative separated from zero, then refines the interval and rounds every entry with an absolute error bound. All 190 entries reproduce `../../search/solutions/s19_p12_realization_smallcoef.txt` at 110 decimal places. The second command uses python-flint version 0.9.0 in this run, and the third uses SymPy. The exact tableau and its verification use the saved arithmetic instructions directly. Regenerating those instructions with `build_circuit.py` uses `../../realization/one_more/order12_exact/exact_halves.py`, the project's generic-field implementation of the join.

## A possible smaller defining polynomial for the final root [H]

The exact tableau above needs only the univariate numerator represented by the arithmetic instructions. There is evidence for a shorter expanded equation. Put $w=h h_7=h(d-h)/(1+\rho h)$. At the 13 rational test values $h=2,\ldots,14$, the values of both $r(h)$ and the final scalar lie in $\mathbb Q(d)$ [X]. A linear-over-linear function of $w$ interpolates $r$, and a quartic-over-quartic function interpolates the scalar. The latter fit used nine samples and agreed exactly at the other four [X]. Its numerator has an irreducible degree-48 norm over $\mathbb Q$ [X]. The identity of this interpolant with the scalar function for general $h$ remains unproved [H]. Accordingly the certified table uses the original scalar equation. The optional calculation is reproducible with `python3 -B quartic_candidate.py`.
