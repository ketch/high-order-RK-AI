# An explicit 29-stage construction for classical order 15

The construction uses the 15-stage left block and 14-stage reflected right block in `realization/one_more/order15`. The first tableau in that directory already passes all the nonlinear order conditions numerically. The tableau `s29-p15-rational-opening.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) is a different member of the same construction. The data file contains all 406 strictly lower triangular entries, the 29 output weights, and the parameters used to generate them. Entries are one-based; take the nodes to be the row sums.

## Constructing the tableau

Use the joining parameters in the second line of the data file. For the left opening choose
$$
 (c_2,c_3,c_5,c_6)/x=(7/20,7/10,9/20,q),\qquad
 q=0.775065477623923342883022875717\ldots .
$$
If $n=Ae_2$ on the first ten stages and $\zeta$ is the grade-six row at stage 10, choose $q$ to solve $\zeta(n^{\odot2})=0$. Append the left evaluation rows, form the reflected right block, join the two, and rescale the input vector to the all-ones vector. The seven equations for the join and the three equations $b^T(t_i\odot t_j)=0$ for $1\le i\le j\le2$ are independent of these three rational opening choices. Here $t_1,t_2$ are the two grade-seven defect directions on the live stages, extended across the join. This gives eleven scalar equations including the opening equation.

Run `construct-order15-29.py` to regenerate the data (the output path must be free). The script uses the project's joining routines and the published-in-project parameters of the first solution. It checks row sums and the same-node compatibility conditions before emitting coefficients. The latter check matters: an opening with $c_3/x=1/3$ in an exploratory test passed the scalar opening equation but had an inadmissible collision and failed at order seven.

## Verification

- `order15-all-trees.log` records the evaluation of every rooted-tree condition at orders 1 through 15 from the stored coefficients, using the project's integer fixed-point checker. The largest normalized residual is $1.5\cdot 10^{-95}$. The same checker on the project's original member gave $1.4\cdot10^{-100}$.
- `certify-order15-join.py` and `order15-join-certificate.log` establish a real zero of the eleven rational equations. Ten joining parameters and the opening parameter $q$ vary. The other parameters are fixed at rationals. All inversions in the certificate use integer ball arithmetic. After two Newton updates, the Krawczyk image of a box of radius $2.71\cdot10^{-166}$ lies strictly in its interior. The recovered exact tableau is within $3.9\cdot10^{-99}$ entrywise of the deposited decimal tableau. Its order-16 bush residual $16b^Tc^{\odot15}-1$ is separated from zero (approximately $-6.86\cdot10^{-8}$).
- This certifies the reduced root. For a proof of the exact order-15 upper bound one must also establish that the stage construction at that root implies the Cat conditions and the defect-space identities used below. Checking intervals containing zero in extra order conditions does not establish these identities.

## A short nonlinear lifting criterion

Let $F_j$ be the Cat defect space of degree at most $j$ and suppose Cat order 15 holds. Write $Z=\{2,3,4,5,6,7,9,10\}$ and $V_Z$ for all columns supported on $Z$. The following are sufficient:
$$
 F_2=\langle e_2\rangle,\quad F_3=\langle e_2,n\rangle,\quad
 n^{\odot2}\in F_6,\quad
 F_6\subseteq V_Z\subseteq F_7,\quad
 F_7\subseteq V_Z+\langle t_1,t_2\rangle .
$$
Together with the three Gram equations these imply full classical order 15.

Indeed, set $H_j=F_j$ up to degree 13 and add the three products $t_i\odot t_j$ to $F_{14}$ to obtain $H_{14}$. Every forest column of degree $j\le14$ equals its exact monomial evaluated at $c$, plus a vector in $H_j$. To prove this inductively, grafting a root uses $A$ and multiplication by a leaf uses $C$; both raise the defect degree by at most one. For a product with smaller degree 2 the defect product is supported on stage 2. If the smaller degree is 3 through 6, the product is supported on $Z$, and is therefore in $F_7$. The only such case of total degree below 7 is $(3,3)$; then the product belongs to $\langle e_2,n^{\odot2}\rangle\subset F_6$. The only remaining split is $(7,7)$, where the three Gram equations kill the new terms after applying $b^T$. The linear terms in every product are powers of $C$ times lower defects. This proves the induction and all order conditions.

For the stored tableau the measured dimensions of $F_2,\ldots,F_7$ are $1,2,4,5,7,10$. The set $Z$ has eight elements, so identifying $F_6$ with the hyperplane of $V_Z$ cut out by the stage-10 row explains the single opening equation. The dimension measurements are numerical.
