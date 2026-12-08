# Strict dimension loss at a stage cut

For an explicit tableau of Cat order at least $2k+2$, let $U=U_k(s)$ and $W=W_k(s)$ be the polynomial images of columns vanishing through stage $s$ and reflected rows vanishing after $s$. Assume the two origins, as in the equality cases below, so both spaces belong to $V=t\mathcal P_{k-1}$. Work over any field of characteristic zero. Then at every interior cut
$$
 U,W\ne0\quad\Longrightarrow\quad \dim U+\dim W\le k-1.
$$

**Proof.** Write $B(v,u)=\int_0^1v(1-t)u(t)\,dt$ and $Ju(t)=\int_0^tu(x)\,dx$. The three pairings with $u,tu,Ju$ vanish on $W\times U$. Indeed a column with zero prefix keeps its zero prefix under the identity, $C$, and $A$, and all three pairings are covered by order $2k+2$. The restriction of $B$ to $V\times V$ is nonsingular by the moment form for the weight $t(1-t)$. Let $P:t\mathcal P_k\to V$ be projection preserving the pairings with $V$. If the dimensions sum to $k$, then $U=W^\perp$, so $U$ is invariant under both $P(t\cdot)$ and $PJ$.

Let $q$ be the monic degree-$k$ orthogonal polynomial for $t(1-t)$ on $[0,1]$. Its roots $0<\xi_1<\cdots<\xi_k<1$ are simple. The kernel of $P$ is spanned by $tq(t)$, so $P$ preserves values at all $\xi_i$. Evaluations there identify $V$ with $k$-space and diagonalize $P(t\cdot)$ with distinct eigenvalues. Every invariant subspace for this operator consists of vectors supported on some subset $S$ of the nodes. If $S$ is nonempty and proper, take its smallest omitted node $a$ and set
$$
 u(t)=t\prod_{\xi_i\notin S}(t-\xi_i).
$$
This polynomial belongs to $V$ and vanishes at every omitted node. But $u$ has constant strict sign on $(0,a)$, so $(PJu)(a)=\int_0^a u(t)\,dt\ne0$. Thus $PJ$ does not preserve the subspace. Over an arbitrary characteristic-zero field extend scalars to its algebraic closure and embed the splitting field of the rational $q$ there. Every nonvanishing integral used above is an algebraic nonvanishing in that splitting field. This proves the claim.

## Enumeration in the two equality cases

Use the established dimension and origin results for $(p,n)=(12,19),(14,24)$, with $k=p/2-1$. In each orientation the forward pivots of $F_5$ are stages 2 through 6. Those of $F_6$ add 7 and $t>7$. For $F_7$ the two further pivots are the first missing stage $g\ge2$ of $F_6$ and a stage $z>\max(t,g)$. Here we use the first-missing-stage lemma and minimality: for a vector $y$ with last available forward pivot $t$, the vectors $Ay$ and $(C-c_t)y$ start strictly later. If both vanished, its line would be invariant under both letters and annihilated by the output, allowing elimination of stage $t$ by quotient (in the pivot-adapted basis $C$ stays diagonal and $A$ strictly lower triangular). Thus a later pivot exists. When $t=8$, the prefix is already full through 8, so the two further pivots are 9 and a later one. No listed defect space can pivot on the final stage since the final weight is nonzero. The same argument in the reflected representation uses endpoint observability there.

In each orientation let $D$ be the forward pivots of $E_k$ outside $F_k$ and $H$ the corresponding backward pivots. By the all-cuts partition, the pivots of $E_k$ comprise precisely the complement of the backward pivots of the opposite $F_{k+1}$ and stage $n$. Nesting gives the first count in the table. For the second count retain an ordered pair of patterns only if at every cut the counts $u=|D\cap(s,n]|$, $v=|H\cap[1,s]|$ satisfy $u+v\le k$, strictly when both are positive.

| Order and stages | After nesting | After the strict cut test | Central dimensions $(u,v)$ with multiplicity |
|---|---:|---:|---|
| 12, 19 | 36 | 17 | At $s=9$: $(2,1)$ 6, $(2,2)$ 7, $(3,1)$ 4 |
| 14, 24 | 1309 | 293 | At $s=12$: $(1,4)$ 16, $(2,2)$ 81, $(2,3)$ 90, $(3,2)$ 90, $(4,1)$ 16 |

These counts refer to ordered pivot patterns satisfying the listed necessary tests. One pattern can describe many parameter families. In particular a pair of planes at the order-14 midpoint accounts for only 81 surviving patterns. The accompanying Python script also checks the operator argument independently at $k=5,6$ by exact rational matrix algebra.

## Nonlinear order 12: propagation from the five opening pivots

Let $m=Ac-c^{\odot2}/2$, $I=\{2,\ldots,6\}$ and $R=\{14,\ldots,18\}$. For full order 12 with 19 stages the known saturation and duality results give (i) every forest defect of degree at most five belongs to $F_5$, (ii) restriction to $I$ is injective there, and (iii) $b\odot F_5\subset\widehat F_5$, on which restriction to $R$ is injective.

Assign $x$ weight 1 and $y$ weight 2. For any polynomial $H(x,y)$ of weighted degree at most three, the defect $d_i=m_iH(c_i,m_i)$ has degree at most five. This gives two interpolation tests:

1. If $H$ vanishes at the active opening pairs $(c_i,m_i)$, $i\in I$, $m_i\ne0$, it vanishes at **every** active stage pair. Indeed $d|_I=0$, so $d=0$.
2. If $H$ vanishes at the pairs from $i\in R$ with $b_i m_i\ne0$, it vanishes at every pair with $b_i m_i\ne0$. Apply (iii) to $b\odot d$.

In particular, if only $h\le3$ distinct nodes are active on $I$, use $H=\prod_{j=1}^h(x-a_j)$: every active stage is at one of these same nodes. For each such node $a$, its Lagrange polynomial of degree $h-1$ isolates the defect $m\mathbf1_{c=a}$ globally. If this class has no stage with $b_i m_i\ne0$ on $R$, then **every active stage at $a$ has weight zero**. If it does meet $R$, order gives the separate cancellation $\sum_{i:c_i=a} b_i m_i=0$. These statements allow repeated nodes, signed weights and complex coefficients. They extend the single-node test to exceptional openings. When two nodes share an active abscissa but carry distinct defect values, $y,xy$ are also available for separation.

A concrete next elimination uses the six features $(1,x,x^2,x^3,y,xy)$. All active stage feature rows must belong to the span of the active opening feature rows, and every weighted-active row must belong to the corresponding span from $R$. Thus opening and ending parameters give exact determinantal tests before constructing the middle stages. For example, with four distinct active opening nodes the cubic interpolant $f$ to their defect values forces $m_i=f(c_i)$ at every active stage (provided all active opening pairs satisfy this identity). The cubic interpolant $g$ to the opening values $c_i m_i$ also forces $c_i f(c_i)=g(c_i)$. If $f$ is genuinely cubic, $xf-g$ has degree four and its four roots are exactly the opening nodes. So even **four** active opening nodes suffice to force the global support onto those nodes in this case. Each node can again be isolated by a cubic Lagrange polynomial. If $f$ has degree at most two, the second interpolant gives no node restriction; the global identity $m_i=f(c_i)$ still holds on the active support.

The genuinely cubic branch has a further consequence. Let $H_0$ be the four-dimensional span of the indicators of the four active classes. Then
$$
 F_4=H_0,\qquad \dim ((A H_0+H_0)/H_0)=1.
$$
Indeed $m,Cm,C^2m,m^{\odot2}$ are in $F_4$ by the order-12 branching result. On the four classes their values, after dividing by the nonzero $m_i$, are the values of $1,x,x^2,f(x)$. These are independent since $f$ is genuinely cubic. They vanish on every inactive stage, hence span $H_0$. The known upper bound $\dim F_4\le4$ gives equality and forces a type B opening. Since $AH_0\subset F_5$ and $\dim F_5=5$, the displayed quotient has dimension at most one. If it were zero, $H_0$ would be invariant under $A$ and $C$, and killed by $b$. Quotienting by this space would reduce the Cat realization below its minimum. More explicitly, an invariant subspace for a diagonal $C$ splits into node eigenspaces; using a forward-echelon basis within these eigenspaces preserves the ordered stage filtration, so the quotient has diagonal $C$ and strictly lower triangular $A$. The input and output descend, since the output kills the subspace. Equivalently, one can use the project's minimal generalized-tableau result. Thus the quotient dimension is exactly one. This provides explicit rank-one minor equations on four class sums of columns of $A$. On this branch the established type-B exclusion also forces the opposite end to have type A.

Neither enumeration nor interpolation decides existence in the surviving cases.
