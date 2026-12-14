# [P, X] The three special moment recurrences

This note proves the entries Aq, Cq, Aj, Bj, Cj, Bpure and Cpure of [the count](count.py). The labels A, B and C below name local coordinates within the ordinary IIβ / IIβ calculation. All counts include conjugates. All tests use the full indicated algebras at $p=1000003$. The scripts [identities.py](identities.py), [geom.py](geom.py) and [profiles.py](profiles.py) check identities over the rationals, the two one-variable eliminations, and the remaining simple-root tests respectively.

## [P] One expansion

Write $r$ for a reference node and $S$ for a reference value of $s-2$. At the centre set
$$
 N_j=\frac{n_j}{n_1r^{j-1}}=L_j,\qquad L_1=1,\qquad
 jL_{j-1}=(j-S)L_j\quad(1\le j\le6).
$$
Here $L_0=1-S$. Slot zero is supplied separately by the scale equation. The following choices give the recurrence exactly.

| Label | Base | $X$ | $r$ | $S$ |
|---|---|---|---|---|
| q | $6k^2-15k+10=0$ | $k$ | $k$ | $1$ |
| j | $18k^3-39k^2+25k-3=0$ | $1/2$ | $(36k^2-63k+45)/17$ | $(-252k^2+492k-230)/17$ |
| pure | $k=K(X)=(4X^3-9X^2+5X)/(6X^2-15X+10)$ | variable | $X$ | $0$ |

Use $y=cr$, $D/r=1+z$, $T/r=1+w$, $s=2+S+a$, $\beta=-(1+S)a+b$. Write $N_j=L_j+t m_j$ for $j\ge1$. Here $t$ describes the size of the perturbation of the normalized moments. For the pure case vary $k=K(X)+t\lambda$, allowing $X$ to move. For j, vary $(k,X)$ by $t(\lambda,\mu)$. For q, put
$$
 k=k_*+t\lambda,\quad X=k_*+\xi,\quad \xi^2=t\mu,\qquad
 r=k_*(1+\rho\xi),\quad
 \rho=\partial_X\log(n_2/n_1)\big|_* .
$$
The derivative of $\log(n_i/n_1)$ there is $(i-1)\rho$, so the expansion is regular, using the local parameters below. The limiting $m$ is a linear combination of one or two vectors, stored as M in the code. The second vector for q is the coefficient of $\xi^2$ after changing $r$. All higher-order terms are retained implicitly by solving the original equations in these coordinates.

Let
$$
 P(y)=\sum A_j y^j L_j-L_0,\quad
 G_*=\sum A_j y^j(j-S)L_j,\qquad U_j=j m_{j-1}-(j-S)m_j
$$
with $m_0=m_1=0$. Here $A_j$ are the six constants of round nine. Take a nonzero root of $P$. They are simple, five choices for q and six otherwise. In particular $G_*+S(1-S)=yP'(y)$ there. Introduce $N_0=\sum A_j y^j N_j=L_0+\Delta$. This equation solves for $y$ at the centre even when a new variable replaces $\Delta$.

Define $R_i=i(1+w)N_{i-1}+(S+a-i)N_i$, $R_0=\sum A_i y^i R_i$ (the sum uses indices 1 through 6). The remaining six equations are
$$
 j(1+z)R_{j-1}-(j+1)R_j-\beta N_j=0.
$$
For $j=2,\ldots,6$ divide by $L_j$, and write $J_j=(j-S)(j-1-S)$. The part from $L$ alone is
$$
 J_j zw+(j-S)(az-(S+2)w)-b .
$$
The correction from $\Delta$ is $2(1+z)(1+w)\Delta/L_2$ in row 2 alone. For $w,b\to0$ and $a$ bounded the coefficient from $tm$ at first order is
$$
 V_j(a,z)=\frac{j(1+z)U_{j-1}+(a-j-1)U_j}{L_j}.
$$
Row 1 from $L$ alone is
$(1-S)(az-2w)-b+(1+z)wG_*$. The $\Delta$ correction is $((1+z)a-2(1+w))\Delta$. Its $tm$ correction to first order in the preceding regime is $(1+z)t\sum A_i y^i(U_i+a m_i)$. These formulas follow by direct substitution. They give all the initial equations used below.

## [P, X] A. The double node stays separate

Take $z$ a unit and $(w,a,b,\Delta)=t(W,F,B,H)$. Divide all rows by $t$. The limiting rows 2 through 6 are
$$
 [J_jz-(S+2)(j-S)]W+z(j-S)F-B+
 [j=2]\,2(1+z)H/L_2 + V_j(0,z)=0 .
$$
Row 1 is
$$
 ((1+z)G_*-2(1-S))W+z(1-S)F-B-2H+
 (1+z)\sum A_i y^i U_i=0.
$$
Use homogeneous columns $W,F,B,H,\mu,\lambda$. The determinant has degree at most six in $z$. The code evaluates it at seven integers. It has degree five, and upon discarding $z=0$ it has four simple roots, none equal to $-1$. The five-row minor omitting $\lambda$ is a unit on all of them. In q the minor omitting $\mu$ is also a unit. Thus take $\lambda=1$ in j, and **$\mu=1$ in q**, rescaling the homogeneous solution. The parameter is $k-k_*$ in j and $\xi$ in q, with $t=\xi^2$ in q. These tests prove the full initial Jacobian is invertible by elimination. They give $3\cdot6\cdot4=72$ branches in j, $2\cdot5\cdot4=40$ in q. In q the two signs of a square root do not give a second copy.

[P] The vector $M$ of round nine satisfies $M+S U=O(t)$, using the physical $U$ of that note here and below. Subtracting a multiple and dividing the second vector by $t$ saves three times the order of $t$ in determinant units. The order of $E_3$ is at least one in j and at least two in q. In q all four coefficients of $E$ and their $X$ derivatives vanish at the centre.

## [P, X] B. The two nodes meet with bounded parameters

Take $(z,w,b,\Delta)=t(Z,W,B,H)$, with $a$ a unit, and set $l=aZ-(S+2)W$. Divide the six equations by $t$ and fix $\lambda=1$. Rows 3 through 6 read
$$
 (j-S)l-B+V_j(a,0)=0.
$$
In j the determinant in $l,B,\lambda,\mu$ is a squarefree quadratic in $a$ with nonzero constant term. Rows 3 through 5 solve for $l,B,\mu$. In the pure case the two second differences of $V_j$ vanish. After multiplication by $1/a$, these are the two linear expressions in $1/a$ in geom.py. That script uses the direction $\delta$ in place of $k-K(X)$, an invertible rescaling. Their resultant has 15 specified simple roots in $X$ (degrees 2, 4 and 9). All denominators are units, and the first difference equation determines a nonzero $a$ by a unit coefficient. This proves transversality in $(X,a)$.

Row 2 now determines $H$. On substituting $aZ=l+(S+2)W$, the coefficient of $W$ in row 1 is $yP'(y)$, a unit. This proves the simple initial systems and gives $3\cdot2\cdot6=36$ branches in j and $15\cdot6=90$ in the pure case. The parameter $t$ is intrinsic. The determinant saving is three as above. The cofactor $u$ vanishes at the centre, and so does $E_3$ in j. In the pure case $\delta$ has order one.

## [P, X] C. A pole of the affine parameter

Use $\epsilon=1/a$, $t=\epsilon^2$, and
$$
 z=\epsilon((S+2)w+\epsilon l),\qquad
 b=\epsilon B,\qquad \Delta=\epsilon H.
$$
In q write $\xi=\epsilon v$, so $\mu=v^2$. Now $w$ stays a unit. Divide rows 2 through 6 by $\epsilon$ and leave row 1 unchanged. The only order-$\epsilon$ term from $tm$ in the high rows comes from $a t U_j$. Thus the initial equations are
$$
 J_j(S+2)w^2+(j-S)l-B+U_j/L_j+
 [j=2]\,2(1+w)H/L_2=0,\qquad
 H+w yP'(y)=0 .
$$
Solve rows 3 through 6 after dividing the unknowns $l,B,\lambda,\mu$ by $w^2$. In q and j this matrix is invertible. In the pure case there are three unknowns. The first three rows solve them and the augmented determinant has the eight specified simple roots in $X$ checked in geom.py. The direction coefficients used here are units. Row 2 now says $(1+w)H=J_* w^2$ with $J_*$ a unit. Row 1 gives $w=-yP'(y)/(J_*+yP'(y))$, with denominator and $1+w$ units. This also proves the Jacobian assertion. Both signs of $v$ in q give branches because $\epsilon$ is fixed by the affine parameter. Counts are $2\cdot5\cdot2=20$ in q, $3\cdot6=18$ in j and $8\cdot6=48$ in the pure case.

[P] The cofactor for $s$ has order at least two. At q and j it has a double root at $D=r$ in the central fibre, and at q its first $X$ derivative there also vanishes. In the pure case it is congruent to $2u$ modulo $\delta$ and $u$ has the double factor $(D-X)^2$ there. Hence $s$ having order $-1$ implies $v(u)\ge3$. The orders of $E_3$ are at least two in q and j. The pure branches have $v(\delta)=2$.

[P] Here the determinant saving is **two**, even though the two vectors need not be proportional. Over the residue field
$$
 M+S U=\alpha\ell U,\qquad \alpha=crw\ne0.
$$
Use the physical vectors and operators of round nine. In the constraints replace $M$ by $M+SU-\alpha\ell U$ and divide this row by $\epsilon$. Also $\ell^2 U=HU$ including the first slot, so $HU$ vanishes on the limiting kernel. The same holds for $P U=J\ell U$ since $JM,JU$ vanish on the generic kernel. More precisely, the congruence for $M$ and its image under $J$ hold modulo $\epsilon$ on a primitive integral kernel basis, and $\ell M$ vanishes on that basis. Divide the first column of both restricted pairings by $\epsilon$. These two operations together remove two orders of the stacked determinant and preserve the operator on the kernel.

## [X] Computational details

The finite algebras can have multiple factors. Every indicated division is a unit test in the whole algebra. The routine tensor represents an extension by a monic-up-to-a-unit separable equation in $y$ by using $k+\ell y$ for a small positive integer $\ell$. It checks the basis matrix has full rank, checks separability, and verifies the old defining equation and the new one after substitution. A system over one of these algebras represents one system for each geometric point. All simple initial systems lift first in characteristic zero over an unramified local extension and then in the stated curve parameter. No irreducibility assumption about the auxiliary determinants is used.

