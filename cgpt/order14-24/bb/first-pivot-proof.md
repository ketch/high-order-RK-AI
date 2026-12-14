# Finiteness of the ordinary II-beta / II-beta pair

**[P, X] On the first-pivot chart, no curve of bridge candidates passes the opposite trace.** Together with the exceptional, zero-node and later-pivot results in the [B–B supplement](README.md), this proves finiteness for the seventh B–B pair. It concerns node, moment and plane candidates. Exclusion of every isolated candidate is still open.

Write $E(D)$ for the primitive cubic and $(t,s,b_0,u)$ for the primitive cofactors of rows 4,5,6. Write $n_1,\ldots,n_6$ for the primitive opening moments. Use the contents in [the generic-line degree calculation](round3_components.py) and keep the following rows without further content division. The physical simple node is $T=t/u$. Set
$$
 V=2Dt,\quad N_0=2[3(Du+t)-Ds]n_1+[b_0-3(4u-s)]n_2,
 \qquad N_j=Vn_j\quad(1\le j\le6).
$$
Let $P(c),Q(c)$ be the degree-6 and degree-7 scale rows of [the backward equations](backward.py) with these moments and cofactors. Use homogeneous resultants at the prescribed degrees, padding by zero if a specialization loses degree. Put
$$R(D)=\operatorname{Res}_c(P,Q),\qquad H(k,X)=\operatorname{Res}_D(E,R).$$
The total opening degree of $H$ is at most $3\cdot300+13\cdot57=1641$. At all divisors below the leading coefficient of $E$ is generically a unit. The local product formula thus counts all three integral node roots with multiplicity. Valuations are normalized to give the base divisor order one.

## Seven forced factors over the opening plane

The listed polynomials are rational irreducibles. In the table, $L_d$ is the indicated irreducible factor of total degree $d$. There is exactly one such factor in each defining polynomial. The last column gives a lower bound in characteristic zero.

| Opening divisor | Definition | Degree | Order in $H$ |
|---|---|---:|---:|
| $k$ | Coordinate | 1 | 82 |
| $X$ | Coordinate | 1 | 82 |
| $\delta$ | $6kX^2-15kX+10k-4X^3+9X^2-5X$ | 3 | 50 |
| $L_{11}$ | Factor of $E(0)$ | 11 | 7 |
| $L_{22}$ | Factor of $\operatorname{Res}_D(E,t)$ | 22 | 7 |
| $L_{25}$ | Factor of $\operatorname{Res}_D(E,t)$ where all four cofactors vanish | 25 | 19 |
| $L_3$ | Factor of $n_6$ distinct from $k,X$ | 3 | 3 |

**Coordinate divisors.** On either $k=0$ or $X=0$ let $v$ denote the valuation. The coefficient checks give $v(n_j)\ge(0,1,2,2,2,2)_j$. All coefficients of $t$ vanish to order at least one. The constant terms in $D$ of all four cofactors do also. The reduced cubic has one simple zero node and two nonzero nodes counted with multiplicities. At a nonzero node $v(N_0)\ge0$ and $v(N_j)\ge(1,2,3,3,3,3)_j$ for $j=1,\ldots,6$. At the small node $v(D)\ge1$, all four cofactors have valuation at least one, and these seven lower bounds each increase by one.

In the first scale row $P_j$ for $j\ge1$ is a rational multiple of $N_j$. In the second, $Q_j$ for $1\le j\le6$ is a rational linear combination of $DtN_{j-1}$ and $DuN_j$, with the $j=1$ incoming term absent. Its top coefficient is a multiple of $DtN_6$ and its constant coefficient is the displayed row-1 expression in [the scale code](backward.py). It follows that at each nonzero node $v(P_j),v(Q_j)\ge j/2$. At the small node $v(P_j)\ge1+j/2$ and $v(Q_j)\ge2+j/2$. Substitute $c=\pi^{-1/2}z$ over a ramified extension, where $\pi$ defines the base divisor. This multiplies the resultant by $\pi^{-21}$. At the small node the two polynomial contents contribute at least $7+12$ more. The total order is at least $21+21+(21+7+12)=82$.

**The pure opening divisor.** Modulo $\delta$, the moments satisfy $n_j=n_1 X^{j-1}$, with $n_1 X\ne0$ at the generic point. The cofactor vector becomes $u(X,2,0,1)$ and all its entries are divisible by $(D-X)^2$ in that fibre. The cubic has exactly two roots reducing to $X$ and a separate simple root. The verifier checks these facts by exact polynomial remainders and the first two Taylor coefficients at $D=X$.

At the separate root $Q$ specializes to $54DXu\,cP$. This follows by substituting the geometric moments into the two scale rows. Subtract a lift of this linear multiple of $P$ from $Q$. All coefficients then have order at least one, since this simple root is unramified. This gives six units of resultant order.

For each of the two roots reducing to $X$, $v(D-X)\ge1/2$ by the specialized multiplicity two and the unit third factor. Hence the common minimum $m$ of the four cofactor valuations is at least one. Divide them all by the same element of valuation $m$. This extracts $m$ from the first scale row and $2m$ from the second, since they are homogeneous of degrees one and two in the cofactors. The four normalized cofactors still satisfy rows 3 through 6. At $D=X$ with geometric moments, row $j$ reduces, up to a unit, to
$$2jX(Xu-t)+(2u-s-b_0)X^2=0.$$
Thus $t=Xu$ and $b_0=2u-s$ in this normalized residue. The same identity $Q=54DXu\,cP$ holds with arbitrary $s$ here, even at $u=0$. This identity is checked in a rational polynomial ring. Subtracting the lift leaves at least $1/2$ additional valuation in the second row, since a root of this quadratic cluster has ramification index at most two. Each root contributes at least $7m+12m+6/2\ge22$, making $6+22+22=50$.

**The zero-node and cofactor factors.** If $D t$ has positive valuation $v_0$, every positive scale coefficient of each row is divisible by $Dt$, and $Q_7$ by $(Dt)^2$. The substitution $c=(Dt)^{-1/6}z$ makes both rows integral. It follows that $R$ has order at least $7v_0$. Over $L_{11}$ there is a zero node, and over $L_{22}$ there is a zero of $t$ at a node of $E$. Their node norms give at least seven in each case. Over $L_{25}$ a linear pseudoremainder of $E$ against $u$ supplies the common node in the function field. Substitution shows that **all four** cofactors vanish there. Their common local order contributes at least 19 by the row degrees one and two. When a node ramifies, summing its conjugate branches counts its positive uniformizer order at least once. All these forced contributions occur at forbidden nodes of the first pivot.

**Loss of the leading moment.** On $L_3$, $P_6$ and $Q_7$ are both divisible by $n_6$. The last column of the ascending-power Sylvester matrix is divisible by $n_6$, giving one factor per node, hence three in $H$. If a finite scale were also common at a generic node on this divisor, the matrix after division of that column would still kill the nonzero vector $(1,c,\ldots,c^{11},n_6c^{12})$ there. Such a scale therefore requires an additional order beyond the three forced by infinity.

## The remaining component and the reflected trace

The seven lower bounds have total degree $1029$. To identify the residual factor it suffices to use **one exact rational line**, $k=2X+3$. All seven factors retain full degree and are distinct on that line. After specialization compute the scale resultant, then interpolate the cubic norm at 1,642 integer nodes. The prime 65,537 predicts seven multiplicities to remove. Integer division at every interpolation node and exact interpolation of the quotient verify that prediction over $\mathbb Q$. The quotient is irreducible of degree **612** and has multiplicity one. The seven specialized multiplicities agree exactly with the table.

The global quotient by the seven proved factors has total degree at most 612 and restricts to an irreducible of degree 612. It is consequently irreducible over $\mathbb Q$, and none of the boundary orders can increase. The first three divisors violate opening guards. Along the next three, a solution with an admissible node in addition to the forbidden nodes counted above would add an order. On the seventh, the divided-column test excludes any generic finite common scale. No valid curve can project dominantly to one of those seven divisors.

At the place $(p,X,D)=(1009,7,463)$ of the degree-612 factor, the cubic retains degree three and has just the one common residue root with the full scale resultant. The opening, node and first-pivot guards are units there. The first scale row has degree six with unit extreme coefficients. Both rows have a unique common residue scale, and the reflected plane has unit pivots and **nonzero trace determinant**. Thus no curve over the remaining opening component can satisfy the reflected test identically. In detail, lift the simple place on the rational line. A dominating candidate curve must specialize above this point by properness of the projective node and scale lines. The full cubic and the unique full-degree scale fibre force every specialization into the computed affine chart; the reflected trace is a unit there. The rational equations also exclude every geometric conjugate of a dominating branch. Finiteness of the fibres over individual opening shapes uses the earlier cubic and scale results, including the treatment of all other pivots. [Exact component and trace checker](round3_first_pivot.py) · [Reproduction log](../round3.log)
