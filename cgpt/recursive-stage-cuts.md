# Recursive cuts for caterpillar order

The 24-stage order-14 search used two residual polynomial spaces, one at each end of an explicit tableau. The 25-stage construction used two ends and one middle stage. Both are instances of a block identity. All pairings below use the actual row weight polynomial (already reflected if the right block was built by reflection).

## An arbitrary middle block

Split the stage indices into consecutive blocks $L,M,R$, where $M$ has $m$ stages. Let $U_j$ be the polynomials of linear combinations of column words of length at most $j$ vanishing on $L$. Let $V_l$ be the weights of row word combinations of length at most $l$ vanishing on $R$. Write $T$ for multiplication by $t$ and $J$ for integration from zero. For each polynomial basis vector of either space choose a word representative. Form the matrices
$$ H_w(v,u)=\int_0^1 v(t)\,[w(J,T)u](t)\,dt. $$
If $j+l+|w|\le p-1$, then for a method of Cat order $p$,
$$ H_w=Yw(A_M,C_M)X. $$
Here the columns of $X$ are the chosen column representatives restricted to $M$, and the rows of $Y$ are the row representatives restricted to $M$. They can be chosen once for all the tested words. Indeed the input column is zero on $L$ and stays zero there under both letters. Its middle entries consequently evolve by the two middle diagonal blocks alone. Entries on $R$ make no contribution to the final pairing. Polynomial order gives the displayed integral. The same argument works on selected subspaces of $U_j,V_l$. At $m=0$ this is the usual orthogonality condition.

In particular $\mathrm{rank}(H_{A^d})\le\max(m-d,0)$ for explicit tableaux. A nonzero rank $r$ requires at least $r+d$ stages between the two cuts. Several words can be tested jointly: the array of blocks $(H_{ab})_{a,b}$ factors as stacked $Y a(A_M,C_M)$ times concatenated $b(A_M,C_M)X$ whenever every tested product meets the degree budget. Its rank is at most $m$. These are necessary tests, including when each end is itself subdivided.

With a single missing stage of node $x$ this says that $H_1$ (empty word) has rank at most one, $H_C=xH_1$, and all matrices for words containing $A$ vanish. For a reflected half paired with itself, $H_C+H_C^T=H_1$. Thus a nonzero $H_1$ forces $x=1/2$ for a single middle stage. This recovers the central node and the equations for the two-dimensional residual plane in the 25-stage construction.

## An exact one-stage completion test via Theorem J

Keep a left opening ordinary and fix a right block as in Theorem J. Append a candidate ordinary stage to the left. Let $N_j$ be the kernel of the map from word combinations to the old left columns, and put
$$ D_j(n)(v)=\langle v,\widehat n\rangle,\qquad v\in V_{p-1-j}. $$
For $n\in N_j$ let $s(n)$ be its entry at the appended stage. The new left kernel is $N_j\cap\ker s$. Hence the orthogonality required for joining to the fixed right block holds **if and only if**, for every $j$, $\ker(s|_{N_j})\subset\ker D_j$. A rank above one for $D_j$ rules out the completion. Rank zero imposes no restriction. At rank one, choose any nonzero scalar component $d_j$ of $D_j$; the condition is $s(n)=\lambda_j d_j(n)$ on $N_j$, with $\lambda_j\ne0$.

For fixed candidate node $x$ this is a linear solve. If $a$ is its coefficient row on the old stages, then $s(C^k)=x^k$ and $s(C^k A w)=x^k a\,w(A_L,C_L)\mathbf1$. Include $a\mathbf1=x$ and solve for $a$ and all the $\lambda_j$ simultaneously. Leaving $x$ unknown gives a univariate polynomial matrix rank problem, with exceptional ranks and the nonzero multipliers checked separately. This tests *all* required degrees, even when the reduced middle-block matrices on one degree pair provide too little information. Under disjoint-node hypotheses, the checked version of Theorem J now supplies a generalized completion. For ordinary tableaux also check normalization on the completed right block, or solve directly for its couplings and the left output weights with the right stage seed fixed to one. For fixed enlarged left and fixed right blocks the latter word equations are linear, since a contributing path crosses the cut at most once. Coincident nodes can also be tested by that direct linear solve.

Recursion can now append one stage, update the *actual* word columns, and apply the test at the next cut. With $m$ stages left one can prune by the middle-block rank bounds. Carry the word-to-stage maps or equivalent realization data: lists of polynomial-space dimensions alone lose the common action of $A_M,C_M$. This gives a recursive search with an exact final one-stage test. It does not imply that two independently feasible joins can be concatenated, nor establish a better asymptotic stage count.

## A two-stage experiment at order fourteen

Try $11+2+11$. The existing order-13 patterns provide 11-stage openings with $U_5=0$ and $\dim U_6=3$. Allow their parameters to vary. With $j=l=6$ the order-14 budget is exactly sufficient for $H_1,H_A,H_C$, all $3\times3$. On the branch $\mathrm{rank}(H_1)=2$, the three matrices have a common left null vector and a common right null vector. Choose a nonsingular $2\times2$ minor $G$ of $H_1$ and use the same indices for $G_A,G_C$. Then
$$ A_*=G^{-1}G_A,\qquad C_*=G^{-1}G_C $$
are simultaneously similar to the physical two-stage middle matrices. This follows by writing $G=Y_0 X_0$ with both factors invertible. So $A_*^2=0$, and the eigenvalues of $C_*$ are the candidate nodes. For distinct real nodes and $A_*\ne0$, its kernel line must be a $C_*$-eigenline: in two dimensions that is exactly what permits strict lower triangular $A_M$ in a diagonalizing basis of $C_M$, with a suitable ordering. A repeated node requires $C_*$ to be scalar. These tests constrain just the opening parameters before a join is attempted. They have to be supplemented by the other degree pairs and ordinary-tableau conditions.

For reflected openings $H_A$ is symmetric because its pairing integrates $v(s)u(t)$ over $s+t\le1$. The identity for $H_C$ above then forces the recovered nodes to sum to one on the rank-two branch (take identical row and column basis indices with nonsingular principal minor). Moreover if $A_*\ne0$, the induced nonsingular symmetric form $G$ is indefinite: $A_*$ is self-adjoint in that form and square-zero, so its nonzero image is isotropic. The particular 22-stage order-13 solution has $H_1=0$ on this space; use its opening pattern, allowing the parameters to move away from that singular point. Lower-rank cases require separate treatment.

## The Jacobi filter at other degrees

Use reflected coordinates and $V_j^{0}=t\mathcal P_{j-1}$. For $j\ge l\ge1$ the kernel of pairing $V_j^{0}$ against $V_l^{0}$ consists of $t$ times the shifted Jacobi modes of degrees $l,\ldots,j-1$ with weight $t(1-t)$. If $U\subset V_j^{0}$ has dimension $d$ and annihilates an opposite $e$-plane in $V_l^{0}$, at least $\max(0,d+e-l)$ dimensions of $U$ lie in this fixed kernel. If $d+e=j$, the whole $j-l$ dimensional kernel is forced and the opposite plane is uniquely prescribed. If $d+e>j$, the proposed dimensions are impossible. The earlier order-14 filter is $(j,l,d,e)=(7,6,5,2)$. For even order $2q$, the pair $(q,q-1)$ is always within budget; any saturated profile there forces the single mode $tP_{q-1}^{(1,1)}(2t-1)$.
