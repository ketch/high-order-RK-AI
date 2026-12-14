# Ordinary IIβ / IIβ

**[P, X] Open.** The [projective degree argument](../degrees.md) gives at most 91,350 points of the normalized source passing the opposite trace, before the opening test. Three distinct points of this divisor lift at 1009 and fail both assignments. Thus at most **91,347** further points can contribute. The first-pivot incidence is used for finding points. The degree bound includes the later pivots by the dimension and finite-fibre argument of [round four](../../../round4.md).

## Computing the moving fibre directly

[P] Use the primitive equations and the seven proved forced factors from the [first-pivot proof](../../first-pivot-proof.md). Hold $k$ fixed. For the cubic $E(D)$ and scale rows $P(c),Q(c)$ the respective $X$ degrees are at most $7,11,18$. Hence $R=\mathrm{Res}_c(P,Q)$ has $X$ degree at most $7\cdot11+6\cdot18=185$ and $D$ degree at most 57. The raw norm has $X$ degree at most $3\cdot185+7\cdot57=954$. The forced factors have $X$ degrees $0,1,3,6,12,14,2$ with multiplicities $82,82,50,7,7,19,3$, totalling 630. The remaining $C(k,X)$ has $X$ degree at most 324. These are polynomial bounds before specialization. At a bad $k$ we skip a fibre if any required degree or unit fails.

[P] At a grid point in $X$, compute in the three-dimensional algebra defined by the monic cubic. In a regular Euclidean chain for degrees $7,6,\dots,0$, the scale resultant is the final constant times the square of the product of the six intervening leading coefficients. This sign convention works because consecutive degrees have even product. All inversions are by the adjugate of the multiplication matrix, and a nonunit rejects just that grid point. If $R_*$ is the quadratic residue of $R$, the raw norm is $E_3^{57}\det(m_{R_*})$. Multiply $R_*$ by $E_3^{55}$ to clear all leading denominators of the cubic pseudoremainder. Its coefficients have degree at most $185+55\cdot7=570$ in $X$. Thus only 571 ordinary grid points are needed for both interpolations, plus four checks. There is no rational factorization per line.

[P] Recover $D$ from the linear remainder of $E$ modulo that quadratic, now in the algebra of all 324 roots of $C$. Recover $c$ by the next-to-last scale remainder. The checker substitutes both back into $E,R_*,P,Q$, verifies squarefreeness and runs the same [reflected operator](../../round5/operators.hpp) with all membership checks. For the older direction $k=2X+w$, the analogous counts are 612 sheets and 1,016 grid points plus four checks. Only the comparison mode uses the derivative of the *monic* polynomial.

[M] In a clean build both 612-coordinate inverse rows at $w=3,4$ agree exactly with the [old line calculation](../../round5/iib_sample.py) at 1,000,003. The new rows together took about 0.05 CPU seconds. A fixed-$k$ run with extra norm measurements took 31.8 CPU seconds for 3,129 accepted fibres. The norm ratios for generic translates of $c,D,z$ fit respective numerator and denominator degree pairs $(352,352),(534,534),(1032,1032)$. These fits are diagnostic only. See [results](checks.log).

## Finding and certifying simple zeros

[H] On an accepted fibre compute the four algebra traces
$$
 \mathrm{Tr}\left(\frac{1}{\tau}\right),\quad
 \mathrm{Tr}\left(\frac{X}{\tau}\right),\quad
 \mathrm{Tr}\left(\frac{D}{\tau}\right),\quad
 \mathrm{Tr}\left(\frac{c}{\tau}\right).
$$
The trace of $q$ is the top coefficient of $q\,C_X/\mathrm{lc}_X(C)$ reduced modulo $C$. At a single simple zero of $\tau$ over an unramified base point with the other sheets regular, the ratios of the last three residues to the first give the coordinates directly. [fit.py](fit.py) uses rational interpolation with held-out samples and extracts the common simple part of the denominators. The samples also store the norm of $\tau$ and three coefficients of $C_X/\tau$. A fit alone provides no completeness result and no lift. The saved JSON gives the prime, the proposed squarefree base polynomial, three coordinate polynomials, the omitted factor of the first denominator and its numerator, all coefficient lists in increasing powers.

[P, X] The following check is independent of interpolation. Given a squarefree polynomial $h(k)$ and proposed coordinates in its reduced algebra, verify the local rows, opening and operator guards, both eigenline assignments and the opposite opening tests. Work modulo $h^2$ with the same initial coordinates. Change each of $X,D,c$ by $h$ in turn. Subtract the old three residuals and divide by $h$ to get each column of the local Jacobian modulo $h$. Its invertibility gives the unique corrections by multiples of $h$ that solve the rows modulo $h^2$. Verify the corrected rows and the full scalar and plane identities. Finally require $\tau/h$ to be a unit modulo $h$. Since $h'$ is a unit, the resulting four-equation Jacobian is invertible. Hensel lifting gives distinct simple points in characteristic zero. They are algebraic by isolation. At these points the opposite eigenvalues stay distinct, both normalized eigenvectors exist, and a unit cubic leading coefficient and constant gcd with the compatibility minor preclude any lift of an opposite IIβ opening. The argument excludes those specific points independently of all other sheets or any other base values. See [lift.py](lift.py).

| $p$ | $k$ | $X$ | $D$ | $c$ | Result |
|---:|---:|---:|---:|---:|---|
| 1009 | 28 | 586 | 396 | 179 | [X] Both assignments excluded |
| 1009 | 379 | 317 | 167 | 77 | [X] Both assignments excluded |
| 1009 | 444 | 50 | 607 | 425 | [X] Both assignments excluded |

[M] These were obtained directly by a linear gcd of the trace with the fibre, without any fitted polynomials. Dropping the opening test leaves the scalar-compatible assignment and all twelve mutual moments in each case. The control constructs synthetic traces with exactly these three poles, recovers the coordinates and verifies them together as a product algebra. Perturbing the recovered $X$ fails verification.

## Reproduction and proposed large run

Run from the parent round6 directory with a fresh absolute work path. The quick target compares the old and new code and checks the three lifts. The measure target is separate.

~~~sh
w=/tmp/rk-round6
sh check.sh "$w" build
sh iib/run.sh "$w" quick
sh iib/run.sh "$w" measure
~~~

[H] For a first larger test, use the following single-threaded targets after the quick build. Each sample call writes disjoint ranges to its own file, so one may distribute them across assigned cores. The sample command takes an inclusive lower and exclusive upper index. Fit collects all completed sample files for that prime. Start with 40,000 base values, about 6–10 core minutes at the measured rate. The count and timing are estimates. Increase the count with new disjoint ranges if the fit fails its checks. Set a memory cap on the workstation. The fit and full replay have only been tested on the small control, so no measured memory or runtime for those large steps is claimed.

~~~sh
sh iib/run.sh "$w" sample 3 40003 1000003
sh iib/run.sh "$w" fit 1000003
sh iib/run.sh "$w" replay 1000003
~~~

A replay failure needs examination of the failing factor. One cannot count an unchecked factor. Even if the entire simple part passes, the unresolved step is to prove a matching upper count after subtracting contributions from rank losses and other inadmissible points on the compact curve. The alternative exact inverse identity method would require recovering the full power basis and controlling the critical fibres as in [the five other pairs](../README.md). The trace fits alone do not justify replacing that step.

## A completeness certificate without a critical-fibre calculation

[P] Let $S$ be the projective normalization of the moving source, $\pi:S\to\mathbb P^1$ the $k$ projection, and $\tau:S\to\mathbb P^1$ the reflected determinant. Its degree $d$ is at most 91,350. The full moving fibre has 324 sheets. The upper bound on that degree is proved above. The nonzero top coefficient on a checked modular fibre gives the matching lower bound by specialization of the primitive quotient.

The following alternative avoids the need to analyze the discriminant of the degree-324 plane projection. Over $\mathbb Q(k)$ form the **whole** binary characteristic polynomial
$$
 \chi(k;Y,Z)=\mathrm{Norm}_{\mathbb Q(S)/\mathbb Q(k)}(Y-Z\tau).
$$
Clear denominators and remove the common polynomial content from the 325 coefficients. Homogenize the base to the largest remaining degree. The resulting polynomial $A$ has bidegree $(d,324)$ in base and value. Its specialization at $Y=0,Z=1$ is an exact eliminant, including all critical points and all points on later charts.

To prove this, the finite map $\pi$ sends each base point to the effective fibre divisor with ramification multiplicities. Map this divisor by $\tau$ into $\mathrm{Sym}^{324}\mathbb P^1=\mathbb P^{324}$. Equivalently work over a local DVR after a splitting extension. For each sheet use the homogeneous value $[u_i:v_i]$ in local primitive coordinates and multiply the linear forms $v_iY-u_iZ$. The product is primitive because none of its linear factors reduces to the zero polynomial. It specializes to the product for the limiting divisor. A different primitive representative changes it only by a unit. At a point of ramification index $e$, summing the $e$ valuations above the base gives the order on the source, since each valuation is divided by $e$ in base units. Thus
$$
  \mathrm{div}(A(\cdot;0,1))=\pi_*(\tau)_0,\qquad
  \mathrm{div}(A(\cdot;1,0))=\pi_*(\tau)_\infty .
$$
These are zero divisors of sections on the base. This proves the degree assertion as well. A zero on one sheet and a pole on another over the same base contribute to *both* of these coefficients. The ordinary scalar norm could cancel them.

[P] There is a finite verification criterion for any proposed integer array of maximal base degree $d_*$. At more than $91350+d_*$ distinct good rational base values, verify that its coefficient vector is nonzero and proportional to the exact characteristic vector. Every two-row minor of the two vectors has degree at most $d+d_*$. Hence all minors vanish identically. Removing the content now recovers the true map. Alternatively verify more than $91350+d_*$ fibres **over a single finite field** to certify only the corresponding reduction, provided the degree and generic-rank arguments apply over that field. The latter test cannot by itself bound the characteristic-zero degree by a smaller observed modular degree.

[H] An exact integer vector would allow a particularly short ending. If its degree-$d$ constant section has $d$ distinct simple residue roots at a prime of good reduction, exhibit a lifted, excluded candidate above each by the local test. This exhausts the zero divisor with no irreducibility test. For multiple roots or degenerate points one needs additional disjoint contributions with the right multiplicities. The same approach works with any proved upper count equal to the total contributions.

[M] [characteristic.hpp](characteristic.hpp) computes all coefficients with two sequences of powers of $\tau$, roughly $2\sqrt{324}$ quotient multiplications. The traces of $X^l\tau^{18j}$ come from ordinary convolution against the power sums of $X$. Multiplication by the matrix of the first 18 powers gives all 324 trace powers. Newton's identities then give the characteristic polynomial. Every sample is checked at $Y=0,1,-1,23$ against independent resultants. At $k=28$ modulo 1009 the constant and linear coefficients are 0 and 48. [charfit.py](charfit.py) recovers a common denominator by a linear combination, then checks all fitted coordinates on all samples. Its small control uses $\tau=k-37$ and $1/(k-37)$ on two sheets. It recovers the zero and pole at 37 even though the scalar norm is constant. It also rejects a perturbed held-out value.

~~~sh
sh iib/run.sh "$w" char 3 40003 1000003
sh iib/run.sh "$w" charfit 1000003
~~~

[H] This second pilot has roughly the same sampling cost as the first. With 40,000 samples, allow several hundred MB for the file and use a workstation for the fit. The output array has 325 rows in increasing value powers and columns in increasing $k$ powers. Further disjoint samples can be added if the degree exceeds the interpolation window. The integer reconstruction and exact characteristic-vector checks have not been performed.
