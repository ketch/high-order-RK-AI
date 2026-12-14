# Ordinary IIβ / IIβ, round 9

**[P, X, Q] Still open.** On the normalization of the ordinary moving curve the bounds are now
$$
 14\,757\ \le\ \deg \tau\ \le\ 76\,200 .
$$
The lower bound counts excluded zeros with multiplicity in [round seven](../round7/README.md) and [round eight](../round8/README.md). The new upper bound uses their quoted inputs, the [round-six incidence argument](../round6/degrees.md) and the 226 scale-zero branches specified below. It is independent of the fitted characteristics. [P] The [pencil](../round8/pencil.md) now needs **343** good rational fibres per proposed row of degree at most 54. Keeping 446 is safe.

[X] The [implementation and cost note](verification.md) covers the exact fibre and determinant tests. One full-size rational fibre was certified at $k=3$, including the trace. No lifted pencil was supplied or verified. [M] The degree-13 determinant group and a quadratic inside the degree-51 group now have explicit targets at both primes. [H] I would **not launch the full reconstruction** on the strength of the determinant test here. Its rigorous height bound is too expensive. The immediate inexpensive test is the asymmetric and within-row height comparison on the existing probe files. [Log](checks.log).

## [P] A pairing determinant with only one power of the simple node

Use the physical coordinates $w=cT$ and $d=cD$ in this note only. Write $U_j=c^{j-1}n_j$ for $1\le j\le6$, $U_0=A\cdot U$, and take the second vector modulo the first, so
$$
 M_j=jwU_{j-1}-jU_j,\qquad M_0=wG\cdot U+B\cdot U.
$$
Here $A=(54,-675,3300,-7425,7722,-3003)$, $B_j=-jA_j$ and $G_j=54A_j+(j+1)A_{j+1}$ with $A_7=0$. In particular $M_0=A\cdot M$. These are the [round-eight](../round8/README.md) formulas divided by $c$, after subtracting $(s-2)U$. Denote multiplication by the index by $J$ **only in this note**, and let
$$
 (\ell V)_j=jV_{j-1},\qquad
 (H V)_j=\begin{cases}G\cdot V & j=1,\\ j(j-1)V_{j-2}&j>1,\end{cases}
 \qquad P V=J\ell V .
$$
Use the six-row determinant
$$
 h=\det[U,M,\ell U,\ell M, HU,HM].
$$
The brackets stack row vectors. The first four rows are the constraints $K$. The last two, restricted to their kernel, are the derivative pairing, up to transposition. $P$ gives the companion pairing. The generic rank assertions imply $h\ne0$. Replacing $M$ by $V=M+(s-2)U$ preserves $h$. The six scalar rows in ordinary moments are exactly
$$
 d\ell V=(J+1)V+\beta U .
$$
Consequently $JU=w\ell U-M$ and $JV=d\ell V-V-\beta U$ belong to the row space of $K$, as does $JM$.

[P] At a place, normalize $U$ to be integral with a unit entry and use the same scaling for $M$. Call the resulting determinant $h_{\rm loc}$. For regular constraints and regular representatives of both pairings on the kernel, the pole order $p_\tau$ is at most three times the determinant order. Indeed use a primitive kernel basis over the discrete valuation ring and extend it to a unimodular basis. In the stacked determinant the extra order from the constraint minor is nonnegative. The [round-six adjugate argument](../round6/README.md) bounds $p_\tau$ by three times the order of the restricted derivative determinant. It applies to simultaneous column transformations of both restricted pairings, since $L$ is unchanged. Different representatives modulo the constraint rows give identical restrictions.

[P] When $w$ is regular, all representatives above are regular. When $w$ has a pole, replace $M$ in the constraints by $M-w\ell U=-JU$ and divide the constraint $\ell M$ by $w$. Multiply the first pairing column by $w$ and divide the second by $w$. The second is regular. For the first, modulo the constraints,
$$
 wHU\equiv P U-(B\cdot U)e_1,\qquad wP U\equiv J^2 U .
$$
The first follows from $\ell M=wHU-(J-1)\ell U+(B\cdot U)e_1$, including the special first slot. The second follows from $JM=wP U-J^2U$. This gives regular representatives even if $d$ and $s$ have poles. The transformed determinant is $h_{\rm loc}/w$. Thus
$$
 p_\tau\le 3\big(v(h_{\rm loc})+\max(0,-v(w))\big),\qquad
 \deg\tau\le3(6\deg[U]+\deg w).
$$
The last step uses $\sum v(h)=0$ and $\sum\min_j v(U_j)=-\deg[U]$ in the original rational representatives, with residue degrees included throughout.

[P] A further local saving, useful for the proposed count but **not used** in the bound below, applies if $w,s$ are regular and $d$ has a pole. Use $V$ instead of $M$. Replace $\ell V$ among the constraints by $JV$, costing a determinant factor $d$, and multiply the $V$ pairing column by $d$. Modulo the constraints,
$$
 d HV\equiv PV+(A\cdot JV)e_1,\qquad d PV\equiv J^2 V.
$$
For the first slot use $G\cdot V=A\cdot\ell V$. For the other slots apply the scalar rows at index $j-1$. This saves $2(-v(d))$ inside the parentheses at such a place. Also, if $w$ is regular and $M$ is proportional to $U$ modulo the $r$th power of the local parameter, subtract the proportional multiple and divide the second vector by that power throughout. This saves $3r$ inside the parentheses. Savings from different transformations on the same branch must be justified jointly before adding them.

## [P, X] Degrees and boundary savings

Use $a,b$ for the two line classes of $f,u$ in [round six](../round6/degrees.md), with $[U]$ linearly equivalent to $[f]$. Put $A_*=h_3(a,a,a,b)$ and $B_*=h_4(a,b,b)$, where $h_i$ is complete homogeneous. The opening degree is at most 87. As before $\deg[U]\le45\cdot87=3915$.

[P] For a generic fixed $w$, put $z=1-w$. The first rank condition becomes rank at most two for the three columns $f,u,D_z f$. These have classes $a,b,a$. For generic fixed $d$, the second rank condition becomes rank at most one for $(t-(1-d))u,J_{\rm int} f$ modulo the distinguished polynomial of the reduction, where $J_{\rm int}$ is integration. Their classes are $b,a$. The two cuts are taken separately. On the dense chart of unique coefficients the new incidence is exactly the original one with that parameter prescribed. The kernel lines are still unique, since $f,u$ are independent and $J_{\rm int}f$ is nonzero modulo the distinguished polynomial. Thus the original isolated-intersection argument on the two kernel bundles applies. A constant map contributes degree zero. The coefficients of $a^3 b^5$ in $h_4(a,a,b)B_*$ and $A_*h_5(a,b)$ are 40 and 20, so
$$
 \deg w\le3480,\qquad \deg d\le1740.
$$

[P] For a general fixed $c$ use the same proof on the opening surface with a general $\mathbb P^3\subset\mathbb P^5$ in place of the plane. It misses the rational normal curve of pure sequences since $3+1<5$. On the parameter curve of the five differences the two map degrees satisfy $H\le3$, $G\le1$ from the formulas of round six at fixed $c$. In the product of the diagonal class with $M+3G$ the coefficient of $M^3 Z$ is $3H+12G\le21$. This bounds the opening surface degree with parameters retained. The coefficient of $a^2 b^5$ in $A_*B_*$ is 45, hence $\deg c\le945$.

[P, X] Subtract known unused orders on the scale-zero branches of round seven. In each row of the table $c$ is a parameter, $T$ is regular and $\tau$ is regular. The vector $o$ gives lower bounds for $v(U_j)$, and $m=\min o$ is attained since the first relevant $n_j$ is a unit. The same component bounds hold for $M$ by its formula. Both zeroth components and both $G$ evaluations have order at least $m$.

| Group from round seven | Count | $o$ | Lower bound on $v(h_{\rm loc})$ |
|---|---:|---|---:|
| First and third groups with $n_1\ne0$ | 122 | $(0,1,2,3,4,5)$ | 9 |
| $n_1=0,\ n_2\ne0$ | 80 | $(2,1,2,3,4,5)$ | 5 |
| $n_1=n_2=0,\ n_3\ne0$ | 24 | $(3,4,2,3,4,5)$ | 3 |

[P] The second and third groups use the order-two and order-three variations established there. To reproduce the last column, take the minimum permutation sum on the six rows given by two copies each of $o$, $(m,o_1,\dots,o_5)$ and $(m,m,o_1,\dots,o_4)$, and subtract $6m$. [bounds.py](bounds.py) checks this and the class arithmetic. We need no equality at the boundary. Consequently
$$
 \deg\tau\le3\big(6\cdot3915+3480-122\cdot9-80\cdot5-24\cdot3\big)=76\,200 .
$$

[P] For the trial columns $X^iD^jc^\ell=X^id^j c^{\ell-j}$ the exponent of $c$ is between $-2$ and 5. A common pole divisor has degree at most
$$
 17\cdot420+2\cdot1740+7\cdot945=17\,235.
$$
Thus each row of degree at most 54 has residual pole degree at most $76200+17235+54\cdot324=110931$. Taking 343 good fibres gives $343\cdot324=111132$ distinct zeros, which suffices. No assumption on the heights or content of the pencil is needed for this reduction.

## [M, H] What a complete pole count would require

[M] At 1,000,003 the leading coefficient of the fitted degree-14,757 form splits by squarefree multiplicity as follows. The last column describes overlaps of the modular norm fits. Infinity is read from homogenization.

| Multiplicity | Base degree | Contribution | Observation |
|---:|---:|---:|---|
| 3 | 4883 | 14649 | Main group |
| 2 | 27 | 54 | Scale poles over groups of degrees 18 and 9 |
| 4 | 4 | 16 | Scale poles, $X=0$ in the projection |
| 28 | 1 | 28 | $k=0$ |
| 10 | 1 | 10 | Infinity |

[M] [inject.hpp](inject.hpp) evaluates norms on the moving fibres, including $h$ in the precise affine normalization above. [ht.py](ht.py) fits a rescaled norm to keep interpolation degrees small. The multiplier is specified in the script. The exponent-two group of the rescaled fit has degree 1520 and splits across the 488 simple denominator roots of the fitted norm of $D$ and the 1032 of $T$. The rescaling includes the *cube* of the latter denominator. Thus its observed correction of two on the simple-node group agrees with the first local transformation, and the double-node group with the second one after accounting for $X$ poles. At the degree-264 simple group of the pure opening divisor the rescaled determinant has multiplicity three. These are comparisons of projections.

[P] Norms add valuations on distinct branches of a fibre, including opposite signs. For example, even in the modular measurements the norm of $X$ has numerator degree 414 while the map degree in characteristic zero is 420. Thus dividing out projected factors without accounting for the separate branches cannot certify the pole count. [H] To close by this route one still needs a sharp bound for the total adjusted determinant divisor and proof of the savings at all exceptional branches, especially those over zero and infinity. The modular table supplies neither an upper bound nor a counterexample. No further finite, nonzero-scale solution passing all tests was found.

## [P, X] Write-up checks

[Round seven](../round7/README.md) now includes the moving-component argument and the exact quadratic-field representatives for the two centres with $T=X$. [centres.py](centres.py) identifies both residues. The order of $T-X$ is three at each. In the [main note](../../README.md) Section 8 now gives the actual IIα rows and the Iβ minor on $F,J^2q$. The determinant condition in Section 7 and the pure-direction argument using rows 4–6 in [the B–B note](../README.md) were already corrected in the checkout.

