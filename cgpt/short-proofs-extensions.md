# Lobatto nodes, modular certificates, and the four middle stages at order 14

These notes concern the caterpillar order conditions in [short_proofs.tex](../writeup/proof/short_proofs.tex). The first three sections give proved simplifications or extensions. The last gives necessary conditions on a hypothetical 22-stage tableau of order 14. The stage bound at order 14 remains 22.

## 1. A common Lobatto lemma for orders 8 and 12

Let $d=\ell^a$ with $\ell$ an odd prime and $a\ge1$. Write $P_m$ for the Legendre polynomial on $[-1,1]$ with $P_m(1)=1$, and $R=P'_{d+1}$. Then
$$
P_{d+1}(y)\equiv y^{d+1}\pmod\ell,\qquad R(y)\equiv y^d\pmod\ell.
$$
Indeed, in the identity
$$
P_m(y)=2^{-m}\sum_{j=0}^m\binom mj^2(y-1)^{m-j}(y+1)^j,
$$
only $j=0,1,d,d+1$ survive modulo $\ell$ for $m=d+1$, each with binomial coefficient 1. The numerator factors as
$((y-1)^d+(y+1)^d)((y-1)+(y+1))=4y^{d+1}$ in the residue field. Frobenius also gives $2^{d+1}=4$ there. Differentiation gives the second congruence. The leading coefficient of $R$ is a unit, so all its roots are integral at every prime above $\ell$ and all reduce to zero.

**Order 8.** The manuscript requires both $c'$ and $(1+c')/2$ to be interior nodes of the five-point Lobatto formula on $[0,1]$. Their centered coordinates are $\alpha$ and $(1+\alpha)/2$. Taking $d=3$, both must reduce to zero modulo 3, but the second reduces to $1/2$.

**Integral lemma.** Extend the valuation $v_\ell(\ell)=1$ to the splitting field of $R$. For any roots $\alpha,\beta$ of $R$, including $\alpha=\beta$, and any $G\in\mathbb Z_{(\ell)}[y]$ of degree at most $d-1$ with $G(0)$ a unit,
$$
v_\ell\!\left(\int_{-1}^{\alpha}G(y)\frac{R(y)}{y-\beta}\,dy\right)=-a.
$$
The quotient has integral coefficients and reduces to $y^{d-1}$ modulo the maximal ideal. Thus the coefficient of $y^{d-1}$ in the integrand reduces to $G(0)$. Its integral is a unit times $(\alpha^d+1)/d$, of valuation $-a$. Every other monomial integrates with a denominator between 1 and $2d-1$ distinct from $d$, so its contribution has strictly larger valuation. The unique term of least valuation survives.

**Order 12 and collocation.** Taking $d=5$, $G=1+y$ proves the required nonvanishing simultaneously for all 25 pairs. Taking $G=1-y^2$ proves that every interior-row, interior-column entry of the $(d+2)$-node Lobatto collocation integration matrix is nonzero. Indeed the cardinal polynomial at the interior node $\beta$ is a nonzero scalar multiple of $(1-y^2)R(y)/(y-\beta)$, and the entry integrates it from $-1$ to the row node $\alpha$. Affine rescaling to $[0,1]$ preserves nonvanishing. The algebraic nonvanishing carries to every characteristic-zero field containing the nodes.

## 2. Order 10, exceptional case

Use the manuscript's notation $c'=m$, $c=1+m$, $q=m^2$. For $m=0$ its discriminant equation requires $4/3=49/25$. For $m\ne0$, let
$$
D=168q^2-49q+3,\quad B=9q-1,\quad P=-2(42q^2+14q-3).
$$
The first and third linear equations give $Dr=B$ and $Ds=mP$. Here $D\ne0$, since $D(1/9)\ne0$. The second equation yields $f(q)=126q^3-138q^2+51q-5=0$. Clearing the discriminant equation gives $H(q)=0$, where
$$
H=25(21q^2-6q+1)^2(qP^2-4BD)-49(10q^2-5q+1)^2D^2.
$$
In $\mathbb F_{17}[q]$, the remainder of $H$ upon division by $f$ is $q+7$, while $f(-7)=-5\pmod{17}$. Since the leading coefficient of $f$ is a unit modulo 17, this proves coprimality over $\mathbb Q$. This rules out the exceptional case over characteristic zero once the stated equations hold. The earlier deduction of paired middle nodes uses $E\ne0$ and needs its own argument over unordered fields.

## 3. Order 13 over characteristic zero

Use the three integral polynomials $E_1,E_2,E_3$ in the symmetric variables $S,q$ given in [the order-13 proof](../realization/order13/PROOF.md). Write $E_1=A(q)+B(q)S$, with $B=13(11q+3)$. At $q=-3/11$ the first equation has left side $-448/121$, so $B$ is nonzero at any common solution. For $i=2,3$, take the primitive part of
$$
B^{\deg_S E_i}E_i(-A/B,q)
$$
in $\mathbb Z[q]$, dividing by the positive content. In the signs used in the companion proof the two polynomials have degrees 7 and 9, and leading coefficients 10 and 3 modulo 17. The Sylvester determinant in that order is nonzero modulo 17 (its sign depends on the resultant convention). Both degrees survive reduction, so the characteristic-zero resultant is nonzero. This replaces the four valuation cases in the last step. The real square argument still gives the shorter proof over the reals.

The [verification script](check-short-proofs-certificates.py) checks the modular arithmetic in Sections 2 and 3.

## 4. A four-stage necessary condition at order 14

Suppose $p=14$, $n=22$. The equality case of the manuscript's count forces $h=0$ and $\dim F_6=\dim\widehat F_6=6$, so the eight-stage lemma applies to the tableau and its reflection. Let $\xi,\xi'$ be the early and reflected evaluation nodes. Set
$$
\theta=t(t-\xi),\qquad \sigma=(1-t)(t-\xi'),\qquad W=\theta^2\sigma^2.
$$

**Use the whole polynomial family.** Since $\dim E_5=11$, the columns in $E_5$ vanishing through stage 8 form a space of dimension at least three. For such a column with polynomial $g$, the first stage gives $g(0)=0$. The early evaluation row annihilates both the column and its image under $A$, so $g(\xi)=(Jg)(\xi)=0$. Thus $Jg=\theta^2T$ for some $T\in\mathbb P_2$. The map to $T$ is injective by the eight-stage lemma: a zero-polynomial column in $F_5$ vanishing on stages 2 through 6 is zero. Hence it is an isomorphism. For each $T$ write $x_T$ for the resulting column with polynomial $(\theta^2T)'$. Reflection gives a row $v_U$ for every $U\in\mathbb P_2$, supported through stage 14 and normalized to have weight $-(\sigma^2 U)'$.

**Restrict to the four middle indices.** The row $v_UA$ ends at or before stage 13, and $Ax_T$ begins at or after stage 10. In the basis $1,t,t^2$, form $L$ from the rows $v_UA$ restricted to indices 10 through 13 and $R$ from the columns $Ax_T$ on those indices. Let $D$ and $A_0$ be the corresponding principal blocks of $C$ and $A$. Pairing words of total length at most $5+3+5=13$ gives, for $0\le i,j\le2$,
$$
(LR)_{ij}=\int_0^1 W t^{i+j},\quad
(LDR)_{ij}=\int_0^1 W t^{i+j+1},\quad
(LA_0R)_{ij}=\int_0^1 \sigma^2t^i J(\theta^2t^j).
$$
For the third identity, triangularity confines every contributing entry of the middle $A$ to the same four indices.

Over the reals $LR$ is positive definite, so $L$ and $R$ both have rank three. If $R_j$ are the columns of $R$, both $DR_0-R_1$ and $DR_1-R_2$ lie in the one-dimensional kernel of $L$. Their span therefore has dimension at most one. The reflected row differences likewise lie in the one-dimensional left kernel of $R$.

The open question is whether these multiplication constraints are compatible with the prescribed third moment matrix and a strictly lower triangular $A_0$. The three matrix identities are necessary over characteristic zero. The rank conclusion here uses real positivity.
