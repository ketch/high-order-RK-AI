# A characteristic-zero unit certificate for the double-quartic outer chart

**[P, X] The eleven polynomials emitted by `a2_solver_input.py both 0 outer` generate the unit ideal in the rational polynomial ring.** The certificate proves emptiness over the algebraic closure and applies the weak Nullstellensatz. It uses the inverse equation in this precise input, including the fibres with zero physical nodes. No Gröbner reconstruction is used. Directions, matrix indices and the input tensors follow the [round-three construction](round3.md).

## The norm polynomial

Write the central quintics as $f=(t-G)q$ and $g=(t'-H)r$. The affine normalizations give $q_1=r_1=1$, and the inverse equation gives $q_4r_4\ne0$. Each resulting quintic has degree five and is a nonmonomial. For example, at $G\ne0$ a monomial could not vanish at $G$, and at $G=0$ the coefficients of degrees two and five are nonzero. The analogous assertion holds for $g$. On $w\ne0,1$ the finite-fibre argument for the eight central equations therefore puts the pair on the residual curve. Even when $G=0$ or $H=0$, the two synthetic-division identities in [round three](round3.md) give the determinants $Q_L=Q_R=0$, since the leading quintic coefficients are units. Neither argument needs a nonzero coefficient of degree one in $f$ or $g$.

On the normalized residual curve the degrees of $w,f,g$ are $40,125,125$. The left quartic determinant is a section of degrees $(4,2,4)$ respectively. Push its effective zero divisor to the projective $w$-line to obtain a binary form $N$ of degree 910, up to scalar. Every branch contributes its local order at the projected node. Reflection gives $N(1-w)$ in the affine coordinate. The following integral normalization makes the modular calculation reproducible.

Let $h=(1,3,-4,7,13)$ and let $M(w,h)$ be the 70-square coefficient matrix for the hyperplane $h(g)=0$ in the [central hyperplane proof](interior/last_pair/README.md). Put
$$
 H_g(w)=\det M(w,h)/(w^{30}(w-1)^{20}),\qquad H_f(w)=H_g(1-w).
$$
As a polynomial in a variable hyperplane, the divided determinant is the Chow form of the moving $g$ shapes times the ten known constant evaluations with their multiplicities, up to a nonzero rational scalar. Indeed the generic product of the moving hyperplanes divides the determinant by incidence. Its $w$ degree is 125, the entire available degree after the two endpoint divisions, and the remaining 30 hyperplane degrees are the explicit constant sections. Equivalently compare over the generic $w$-field and then use those degrees to remove any possible base factor. The chosen $h$ is nonzero at every constant shape. It follows that in the affine chart one representative of $N$ is
$$
 H_f(w)^2 H_g(w)^4\,
 \operatorname{Norm}_{C/\mathbb Q(w)}
       Q_L\big(f/h(f),g/h(g),w\big).
$$
The two hyperplane factors cancel the poles with their multiplicities. Homogenization accounts for infinity. This expression is a polynomial over $\mathbb Q$ of degree at most 910, with no unknown $w$-dependent normalization.

The verifier evaluates this expression at 911 distinct unit fibres modulo 65,537 and checks four further fibres. For $h(f)h(g)$ it uses the invertible 126-square central coordinate pencil. On its 70-dimensional algebra put $Y=y(f)/h(f)$ with $y=(5,-2,9,4,-7)$. Apply $\prod_j(Y-\lambda_j)^{e_j}$ to a fixed vector, where the $\lambda_j$ are the ten values on the constant sections and $e_j=1,1,2,2,3,3,4,4,5,5$. This kills their generic local algebras by Cayley–Hamilton. The 40 successive powers of $Y$ on this vector are checked independent. The next power gives a monic relation and the ten normalized coordinate images give their polynomial representatives in that cyclic basis. The norm is the univariate resultant with this monic relation. The dimension bound and commutation extend by polynomial identity wherever the pencil is invertible. In particular, invertibility of the chosen 40-row minor also gives a valid rational computation at the same integer node. At every interpolation node all denominators are units. The evaluation denominators and the Vandermonde determinant are prime to 65,537, so interpolation gives the reduction of the rational norm with this normalization. Its leading coefficient survives. This supplies the characteristic-zero degree and controls roots tending to infinity at the test prime. [Norm calculation](interior/last_pair/a2_global_norm.py) · [Finite algebra implementation](interior/last_pair/a2_norm.c)

## All common nodes on the residual curve

For $A=2w-1$ and $B=66w^4-132w^3+84w^2-18w+1$, the modular gcd is $A^{10}B^2$ up to a unit. Dividing the left norm by this polynomial gives a unit at every root of $AB$ modulo the prime. Both input norms retain degree 910, so their rational gcd has degree at most 18. The following characteristic-zero charges attain that upper bound.

| Node | Point on the residual curve | Lower bound on the left order per geometric node |
|---|---|---:|
| $B=0$ | The dependent left shape with valuation 1 and degree 3 | 2 |
| $w=1/2$ | The same valuation/degree family | 2 |
| $w=1/2$ | The moving branch through the monomial $f=t^5$ | 8 |

The first two orders are exact in the local eight-equation system. For the third, carrying the constant-section jet through order seven shows that its determinant has order at least eight on the moving branch. The same extension gives six at the $j=4$ section. The [boundary checks](interior/last_pair/a2_quartic_boundary.py) and [extended jets](interior/last_pair/a2_constant_contact.py) use rational numbers and the exact residue number fields. Since $B(1-w)=B(w)$, the reflected norm has the same forced factors. The rational gcd is therefore exactly $A^{10}B^2$ up to a scalar. The left multiplicities themselves cannot exceed the displayed totals, by the unit quotient modulo the prime. Every left zero over those nodes has thus been counted. The degree-three shape violates $f_5\ne0$, and the monomial violates the input factorization and normalization. In particular a collision with an unrecorded affine solution at the same node is excluded.

## The endpoint fibres of the actual ideal

It suffices by reflection to take $w=1$. Keep $G$ and apply the nine one-sided forms in $q,g$. For each of the first eight add $s^i$ times the ninth, $1\le i\le8$, for $s=2,3$. The two 70-square determinants in $G$ are necessary before any guard. Every entry has degree at most four. Exact integer interpolation with degree bound 280 gives two degree-246 polynomials. Their gcd has degree 66 and is proportional to
$$
 G^{20}(G-1)^{18} P_2(G)P_3(G)^2P_4(G)^2P_5(G)^2,
$$
where the coefficient lists of the four primitive quartics in ascending degree are
$$
 (1,-16,72,-120,66),\ (1,-18,90,-165,99),\
 (1,-20,110,-220,143),\ (5,-110,660,-1430,1001).
$$

At $G=0$ the maximal minors eliminating $g$ have $q_1q_4^4$ in their rational row span. At $G=1$ the minors eliminating $q$ have both $g_1g_5^3$ and $g_2g_5^3$ in their rational row span. The first conclusion contradicts the outer guard. The second is impossible since $g_5=r_4\ne0$, $g_1=-Hr_1$, and at $H=0$ one has $g_2=r_1\ne0$.

For $G$ a root of $P_k$, take the trial shape $f=tP_k(t)$ and its exact quotient $q$. The nine remaining linear rows in $g$ have a one-dimensional kernel over the quartic field, with support exactly in degrees $k-1,k$. A rank-69 minor in the full 70-column system of quartic monomials proves that every solution yields this same projective $g$, even if its $q$ was different. For $k=2,3,4$ it has degree below five. For $k=5$ it has $g_1=g_2=0$. These are the two contradictions just used. This covers affine solutions also when either double node is zero and when $w=0$ by reflection. [Endpoint determinant and row certificates](interior/last_pair/a2_quartic_endpoints.py)

## The mixed assignment at the same prime

Of the 910 degrees, exactly 244 reduce to $w=0$ at 65,537. Every degree away from zero is already accounted for by the 554 excluded simple lifts, 90 nonmonomial boundary charges and 22 monomial charges. These points have nonzero reduced node, and the distinct charges in characteristic zero were checked before reducing. A remaining physical common-quartic/regular pair must therefore have middle node of positive valuation at **every** place over 65,537 when the common quartic is on the left. This residual-disk restriction alone does not force its characteristic-zero node to equal zero.

[P, X] The [round-four certificate](round4.md) resolves this residual disk. The 911 interpolation fibres and four extra fibres at 65,537 were rerun with an explicit noncollision check against every constant section. All 915 passed.
