# Distinguishing the asymptotic stage counts

Fix a characteristic-zero field. Write S(p) for the minimum stage count for ordinary explicit tableaux satisfying the rooted caterpillar conditions through order p. The known bounds leave room for intermediate growth rates as well as the two endpoint exponents. The following reduction makes a construction at the lower endpoint sufficient using columns alone.

## A quadratic obstruction for parallel uniform Euler chains

Consider any collection of forward Euler chains starting at zero, with a fixed nonzero step h on each chain. Lengths and steps can differ, and the output may use arbitrary signed weights on every individual stage. The chains may share the initial stage. A chain of length L here has L stage evaluations at times 0,h,...,(L-1)h. Duplicate prefixes with the same step may be merged. In this class the caterpillar conditions through order $p$ require
$$
 s\ge 1+\binom p2.
$$
Euler extrapolation attains this bound, even for full classical order.

Define homogeneous word polynomials
$$
 K_0=A,\qquad K_{r+1}=CK_r-K_rC-AK_r .
$$
On a single chain, for $i>j$, the entries of $CA-AC$ and $A^2$ are $(i-j)h^2$ and $(i-j-1)h^2$. Thus $CA-AC-A^2=hA$ and induction gives $K_r=h^r A$. For exact polynomial operators $K_0=J$ and every $K_r$ with $r\ge1$ is zero, since $tJ-Jt=J^2$.

Fix a depth $1\le t\le p-1$. Let $H_t$ be the distinct steps on chains of length greater than $t$. Put $d=|H_t|$ and write $P(z)=\prod_{h\in H_t}(z-h)=\sum_{r=0}^d a_r z^r$. Consider
$$
 W=A^{t-1}\sum_{r=0}^d a_r K_r .
$$
Its maximum word length is $t+d$. On a chain of step $g$ it equals $P(g)A^t$. Every long chain is killed by a scalar factor, and every short chain by $A^t=0$. Restriction to a chain commutes with applying these words even when the first stage is shared, since every row uses only its own predecessors. Yet its exact action on 1 is $P(0)J^t1$, whose integral is $P(0)/(t+1)!\ne0$. Thus $t+d$ must exceed $p-1$, or the order conditions give a contradiction. In particular
$$
 |H_t|\ge p-t\qquad(1\le t\le p-1).
$$
Each distinct step in $H_t$ contributes a stage at depth $t$ beyond the initial stage. Summing the profile gives the claimed bound. Classical Euler extrapolation uses chain lengths $1,2,\ldots,p$ and steps $1,1/2,\ldots,1/p$, sharing the initial stage, and attains equality at every depth. The argument permits arbitrary weights on intermediate stages and complex steps (indeed any characteristic-zero field). Zero-step chains duplicate the initial stage and can be discarded.

There is an exact extension to a variable-step Euler path. Write $h_j=c_{j+1}-c_j$, so $A_{ij}=h_j$ for $i>j$. Then $(K_r)_{ij}=h_j^{r+1}$ for $i>j$, by the same recurrence: the commutator supplies a factor $c_i-c_j$, and left multiplication by $A$ subtracts $\sum_{j<l<i}h_l$, leaving $h_j$. Hence $K_r=A D^r$ with $D=\mathrm{diag}(h_j)$ (the unused last entry is arbitrary). If $H_t$ now contains the distinct nonzero steps leaving stages with at least $t$ downstream stages on their path, the same word restricts to $A^tP(D)$, which vanishes. Thus $|H_t|\ge p-t$ still holds for a collection of variable-step paths. A zero step contributes a zero column of $A^t$ and needs no root. In this setting one long path may supply many distinct steps, so summing the profile no longer gives a quadratic stage count. This identifies precisely which part of the counting argument needs replacement. Products of the $K_r$ retain the step sizes at several positions along a path and give a concrete next class of tests.

## An equivalent minimization without output weights

Take any finite strictly lower triangular A, set c=A1 and C=diag(c), and form the matrix X_k with columns w(A,C)1 for all words of length at most k. Let H_k have as its matching columns the coefficient vectors of w(J,t)1 in the monomial basis, where J is integration from zero and t denotes multiplication. Call the stage matrix admissible at k if ker X_k is contained in ker H_k. Equivalently, stacking H_k underneath X_k leaves its rank unchanged. Let m(k) be the least rank of X_k among admissible stage matrices of arbitrary size. For k at least one,
$$
 S(k+1)\le m(k)\le S(2k).
$$

For the right inequality take any order-2k Cat tableau and use the uniqueness-of-polynomials lemma in the short proofs. For the left inequality select the earliest independent rows of X_k in stage order. Let P select their coordinates, and let L invert the restriction of P to the column space of X_k. Row i of L uses only selected coordinates with original indices at most i, because the rows selected up to i span the first i rows. Thus B=PAL is strictly lower triangular, and B1=Pc. Set D=diag(Pc). On the column space, diagonal multiplication obeys PC=DP, and LP is the identity there. Induction on word length gives w(B,D)1=P w(A,C)1 through degree k. Admissibility now gives a well-defined functional on the compressed coordinates sending each such column to the integral from zero to one of its associated polynomial. Its row vector supplies the output weights. This proves the left inequality, including the empty-word condition.

Consequently, upper and lower power bounds transfer in either direction up to rescaling the argument. In particular an arbitrarily tall family with admissibility and rank O(k^{3/2}) for every k would give actual Cat tableaux with that stage count. Conversely a uniform quadratic rank lower bound on admissible families would give a quadratic stage lower bound. A sequence of constructions at bounded successive order ratios also suffices for the upper bound, by monotonicity.

For a computational test there is no need to enumerate words. Start with the single stacked column (1,1), using polynomial coefficients in the lower part. At each degree keep a basis for the current stacked columns, append its images under the two block operators (A,J) and (C,t), and reduce to a basis again. For a stacked basis of dimension r at k, the test is whether its stage part still has rank r. Earliest independent stage rows then realize the compression above. Exact arithmetic separates genuine polynomial uniqueness from small numerical residuals.

## What one stable interval forces at all later degrees

Use the short proofs' stage-cut spaces U_s(j) of polynomials represented by columns vanishing through stage s. For a stable interval (s,s'] in the degree-j to degree-(j+2) argument the paper proves
$$
 J^2 U_s(j)\subset U_{s'}(j+2).
$$
Write U=U_s(j), N=t\,d/dt, and Q_h(x)=\prod_{a=1}^h(x+a). For every h at least two through the degree of polynomial uniqueness, the following stronger inclusion at the later degree follows:
$$
 U_{s'}(j+h)\supset
 t^h Q_h(N)^{-1}\big(U+NU+\cdots+N^{h-2}U\big).
$$
Only the original two-degree interval has to be stable. After moving past it, all further words preserve the zero prefix.

To see the formula, apply all words of length h-2 after the initial double integration. On an input monomial of degree m the multiplier, apart from the shift by h, is the reciprocal of (m+1)(m+2) times the reciprocal of a product of selected factors m+a with 3 <= a <= h. With common denominator Q_h(m), the numerators span all polynomials of degree at most h-2. Indeed choosing all of the last h-2 operations to be multiplications gives the degree-(h-2) numerator, and replacing just operation a by integration deletes its factor m+a. These h-2 lower-degree numerators are independent by evaluation at -3 through -h. The case h=2 is the original inclusion. Characteristic zero ensures that the diagonal denominator is invertible.

Let M(U) be the number of monomial degrees occurring anywhere in U. Then
$$
 \dim U_{s'}(j+h)\ge \min\{M(U),\dim U+h-2\}.
$$
Indeed the successive sums of powers of N grow by at least one until they are invariant. Since N is diagonal with distinct eigenvalues on monomials, the smallest invariant space containing U has dimension M(U). One can impose the sum of the displayed transported spaces for every length from 2 to h in the same target, since stage-cut spaces are nested by degree. Measuring that sum retains information discarded by the scalar estimate.

## What would discriminate the exponents

For a construction, the first target is a column family whose rank grows like k^{3/2} and which passes the stacked rank test. The layered Cauchy examples in the general superlinear notes control a commutator rank on one interval. One can now test any proposed way of joining such layers directly on its A, using C=diag(A1) for ordinary tableaux. The test identifies the first degree of failure, and a null vector of the stage projection with nonzero polynomial part gives an explicit failed relation.

For a lower bound, enforce the transported subspaces across overlapping degrees and successive cuts. At a fixed cut compute the dimension of their sum, rather than adding dimensions that might overlap. The difficult case is a space spanned by monomials of consecutive degrees: it is invariant under N, and different shifts can overlap almost completely. A quadratic proof by this route needs an additional obstruction to sustaining such spaces, or a comparable amount of overlap, across many cuts. The transport lemma alone proves neither endpoint.

A quadratic lower bound for Cat would automatically hold for full classical order. A Cat upper construction needs separate verification of branching-tree conditions before it gives an upper bound for full order.
