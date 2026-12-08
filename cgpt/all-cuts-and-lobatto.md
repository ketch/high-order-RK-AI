# Two refinements for the order-14 explicit and order-16 DIRK problems

## Linear order 14 with 24 explicit stages: equality at every interior cut

Assume a 24-stage explicit tableau of Cat order 14 with the forced global dimensions quoted in realization/one_more/order14/NOTES.md. In particular
$$
 \dim E_7=17,\quad \dim F_7=9,\quad
 \dim\widehat E_6=14,\quad \dim\widehat F_6=7.
$$
Use the project's polynomial maps on those spaces. The left origin and the reflected right origin are present. On the ordinary tableau the latter follows from $bA=b(I-C)$ and the nonzero final weight, which forces the last node to be 1.

At the cut after stage $s$, write $U_j(s)$ for polynomials represented by columns zero through $s$, and $W_l(s)$ for *reflected* weights represented by rows zero after $s$. Thus the left spaces shrink with $s$ and the right spaces grow. Let $V_j=t\mathcal P_{j-1}$ and $B(v,u)=\int_0^1 v(1-t)u(t)\,dt$.

**Claim.** At every interior cut, independently of all pivot locations,
$$
 \dim U_7(s)+\dim W_6(s)=7,\qquad
 U_7(s)=\{u\in V_7:B(W_6(s),u)=0\}.
$$
In particular the degree-seven Jacobi kernel polynomial $K=tP_6^{(1,1)}(2t-1)$ belongs to every $U_7(s)$. More information than the common line is retained: the whole space $U_7(s)$ is prescribed by the opposite degree-six space. The reverse statement follows when the same global dimensions and polynomial uniqueness are used for the reflected tableau.

**Proof.** Use forward pivots of columns (first nonzero entry) and backward pivots of rows (last nonzero entry). Orthogonal spaces have disjoint pivot sets in these conventions: matching pivots would pair in exactly one nonzero position. Since $E_7$ and $\widehat F_6$ are orthogonal and their dimensions sum to 24, their pivot sets partition all stages. Since $F_7$ and $\widehat E_6$ are orthogonal and their dimensions sum to 23, their pivot sets miss exactly one stage, say $r$.

Let $D$ be the pivots of $E_7$ outside those of $F_7$, and $H$ the backward pivots of $\widehat E_6$ outside those of $\widehat F_6$. The two partitions give the disjoint union $D=H\cup\{r\}$. Taking dimensions of the polynomial images with support restricted on the two sides gives
$$
 \dim U_7(s)+\dim W_6(s)
   =|D\cap(s,24]|+|H\cap[1,s]|
   =8-\mathbf1_{r\le s}.
$$
For every interior cut the spaces lie in $V_7,V_6$ because the origin stage of each end is included. They are orthogonal by Cat order, and the pairing $V_6\times V_7$ has full rank six: after removing the endpoint factors it is the polynomial moment pairing with weight $t(1-t)$. Their dimensions therefore sum to at most seven. Taking $s=1$ forces $r=1$. Equality at every cut proves the claim; full row rank gives the asserted annihilator identity. This proof also works in characteristic zero via the rational moment determinant.

**Application to the open classification.** Every internal stage useful to the left degree-seven polynomial space must be useful to the right degree-six space at exactly the same index, and conversely. This handles cuts such as 11+13 as easily as 12+12. It does not assert that the degree-six space at the central cut is a plane. Enumerate the two degree-six flags first, matching jumps by this rule, and recover degree seven by annihilators. For stage $s$ the following additional constraints use strict lower triangularity and diagonality:
$$
 JU_6(s-1)\subset U_7(s),\qquad
 (t-c_s)U_6(s-1)\subset U_7(s).
$$
Thus $B(W_6(s),JU_6(s-1))=0$ and the restrictions of $B(v,tu)$ and $B(v,u)$ to $W_6(s)\times U_6(s-1)$ must be proportional with the *same* scalar $c_s$ at every entry. These are necessary tests on the flags even for repeated or zero nodes. When the second matrix is nonzero they recover $c_s$; when it is zero, the first must vanish too.

Even in the existing 12+12 case, if the residual plane is $U$, test $\dim\langle K,U,tU,JU\rangle$. Whenever it equals five it recovers the entire degree-seven residual space, including cases where $U+tU+JU$ has dimension only four. This may remove cases that were set aside solely for failure of the latter five-dimensional condition.

## An exact obstruction to the two-order-eight-seed DIRK construction

The numerical check in realization/moderate/dirk2/rigid16.py concerns seven inner Lobatto nodes, the roots of the derivative of the shifted Legendre polynomial of degree eight. The integral tested there is nonzero for all 42 ordered distinct pairs. There is a uniform proof.

**Prime-power lemma.** Let $N=\ell^h$, where $\ell$ is an odd prime and $h\ge1$. Let $P$ be the monic derivative of the Legendre polynomial of degree $N+1$ (the derivative rescaled to be monic), and let $a,b$ be any roots of $P$. Then
$$
 I(a,b)=\int_{-1}^{a}(1+y)\frac{P(y)}{y-b}\,dy
 \quad\text{has}\quad v_\ell(I)=-h
$$
in any extension of the normalized valuation, including when $a=b$. Here the integral means polynomial antidifferentiation. The affine change from the physical unit interval contributes only powers of two after monic normalization.

**Proof.** Legendre polynomials have $\ell$-integral coefficients. Modulo $\ell$ the generating series $G(y,z)=(1-2yz+z^2)^{-1/2}$ obeys
$$G(y,z)=(1-2yz+z^2)^{(\ell-1)/2}G(y^\ell,z^\ell).$$
The prefactor has degree at most $\ell-1$ in $z$, constant coefficient one, and linear coefficient $y$ modulo $\ell$. Successively extracting the base-$\ell$ digits of $N+1$ therefore gives $P_{N+1}(y)\equiv y^{N+1}$. The derivative has unit leading coefficient and its monic version is $y^N$ modulo $\ell$. Every root has positive valuation (allowing infinity for zero). The polynomial $P$ has zero subleading coefficient by parity. In $(1+y)P(y)/(y-b)$ the coefficient of $y^{N-1}$ is consequently $1+b$. Its contribution to $I$ is $(1+b)(a^N+1)/N$, of valuation $-h$. All other coefficients are integral and all other denominators from 1 to $N+1$ have valuation less than $h$. This proves the formula.

For $N=7$ this proves the obstruction required by the order-16 note, without rounding. The separate script check-lobatto-obstruction.py verifies nonvanishing by exact resultants for all 49 pairs. The result rules out the indicated 26-stage two-seed architecture **once its stated necessary integral condition has been established**. It is not a lower bound of 27 for unrestricted DIRK methods. The same arithmetic obstruction is available whenever a future cut gives this integral with 9, 11, 13, 17, 19, 25, ... inner nodes.

**A real-variable extension for every degree.** Regardless of $N$, if the two physical Lobatto roots satisfy $0<a<b<1$, the integral $\int_0^a t\Pi(t)/(t-b)\,dt$ is nonzero, where $\Pi=y'$ and $y(t)=P_{N+1}(2t-1)$. To see this let $F(x)=\int_0^x t y'(t)\,dt$ and $\lambda=(N+1)(N+2)$. At a zero of $y'$, the shifted Legendre equation $[t(1-t)y']'=-\lambda y$ gives $F(x)=x y(x)$. Put $E=y^2+t(1-t)y'^2/\lambda$. Direct differentiation gives
$$ (t^2 E)'=2t y^2+t^2 y'^2/\lambda>0\qquad(0<t<1).$$
Thus the successive absolute extrema of $F$ strictly increase, since the extrema occur at roots of $y'$. In particular $|F(t)|\le |F(a)|$ on $[0,a]$, with $F(a)\ne0$. For the increasing weight $w(t)=1/(b-t)$, integration by parts shows that $\int_0^a w F'$ has the sign of $F(a)$ and magnitude at least $w(0)|F(a)|$. This proves the assertion. For non-prime-power $N$, the opposite ordering $b<a$ is the natural remaining target for an all-degree real theorem.

## Negative-axis poles in the moderate-order numerical DIRKs

For the stored decimal coefficients, check-dirk-poles.py evaluates the residue of the scalar stability function $1+zb^T(I-zA)^{-1}\mathbf1$ at the reciprocal of the most negative diagonal coefficient, by exact rational forward substitution. Each is a genuine pole for the stored tableau.

| Tableau | Stage | Closest negative-axis pole | Residue |
|---|---:|---:|---:|
| Original 37-stage order-19 candidate | 18 | -8.95402422 | 201.425008 |
| New 37-stage order-19 candidate | 18 | -3.09078610 | 4.399692e-8 |
| 41-stage order-20 candidate | 25 | -7.16504991 | -0.11335744 |

These tests concern scalar stability of the given decimal tableaux. The small residue at order 19 can hide a pole during ordinary grid sampling. If seeking usable stiff integrators in addition to stage-count records, enforce nonnegative diagonals on the free seed and joining parameters if possible, and track the signs of the fixed blocks separately. This excludes negative-axis stage singularities; A-stability requires separate conditions on the numerator and the imaginary axis.
