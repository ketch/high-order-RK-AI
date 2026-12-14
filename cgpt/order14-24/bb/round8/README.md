# Ordinary IIβ / IIβ, round 8

**[P, X, Q] The excluded count is at least 14,757 in characteristic zero.** The [round-seven count](../round7/README.md) supplies 13,829 simple points and 555 boundary contributions. This calculation supplies 373 more on the normalization of the same moving curve. All have either a zero or a pole of the physical scale $c$. This proof of the lower bound on $d=\deg(\tau)$ is independent of the characteristic fits and their comparison logs. It uses the [first-pivot proof](../first-pivot-proof.md), the generic node and scale recovery of [round six](../round6/iib/README.md), and the reductions to the ordinary moving curve cited there.

**[P, X] The missing step is the upper bound.** The unconditional upper estimate from [round six](../round6/degrees.md) remains 91,350. The monomial basis proposed in round seven cannot give a pencil of row-degree sum below **17,465**. [M] The minimal rows suggested by the pilot have degrees 53 and 54. [H] A proposed common factor accounts for the excess of 2,708, pending rational lifting and an exact divisibility check. See the [pencil calculation and run plan](pencil.md). Neither of these modular fits is used for the table below.

## [P, X] Local results

Write $q=6k^2-15k+10$. In the table $e$ is the order of $k-k_*$, or of $1/k$ at infinity. The triple gives the orders of the two normalized nodes $D,T$ and of the scale. The column $h$ is the order of the derivative-pairing determinant in the basis actually used by the code. The normalization of the moments matters for that column. The order of $\tau$ is intrinsic. Counts for $q$ are **per root**. At $q$ the two order-four groups with $h=16$ have distinct edge factors of different degrees.

| Base | Limit or leading ratio | $e$ | $(vD,vT,vc)$ | $h$ | Branches | $v\tau$ | Contribution |
|---|---|---:|---|---:|---:|---:|---:|
| $2$ | $X\to0$ | 3 | $(3,5,-3)$ | −6 | 1 | 4 | 4 |
| $2$ | $X\to0$ | 2 | $(3,2,-2)$ | −6 | 2 | 2 | 4 |
| $2$ | $X\to4$ | 3 | $(0,4,-1)$ | −6 | 1 | 1 | 1 |
| $1$ | $X(k-1)^2\to1/2$ | 1 | $(0,0,2)$ | −2 | 2 | 4 | 8 |
| $1$ | $X\to1$ | 2 | $(-3,0,3)$ | 31 | 2 | 6 | 12 |
| $1$ | $X\to1$ | 4 | $(0,0,6)$ | 56 | 2 | 22 | 44 |
| $1$ | $X\to1$ | 1 | $(0,0,1)$ | 9 | 8 | 3 | 24 |
| $1$ | $X\to1$ | 1 | $(0,0,1)$ | 9 | 8 | 2 | 16 |
| $\infty$ | $X/k\to3/2$ | 3 | $(0,0,1)$ | −27 | 8 | 2 | 16 |
| $\infty$ | $X/k\to3/2$ | 6 | $(0,0,1)$ | −67 | 6 | 2 | 12 |
| $\infty$ | $X\to1$ | 2 | $(0,0,2)$ | −2 | 2 | 4 | 8 |
| $0$ | $X/k\to2$ | 6 | $(6,6,-5)$ | 17 | 6 | 2 | 12 |
| $0$ | quadratic $X/k$ | 3 | $(0,3,-2)$ | 12 | 4 | 2 | 8 |
| $0$ | $X\to5/4$ | 3 | $(3,2,-2)$ | 0 | 2 | 2 | 4 |
| $0$ | $X\to5/4$ | 5 | $(3,5,-3)$ | 4 | 1 | 4 | 4 |
| $0$ | $(X-5/4)/k\to-2/5$ | 2 | $(2,2,-1)$ | 3 | 12 | 2 | 24 |
| $0$ | $(X-5/4)/k\to-5/8$ | 2 | $(2,2,-1)$ | 2 | 12 | 2 | 24 |
| $0$ | degree-16 $X/k$ | 3 | $(3,3,-2)$ | scaled below | 32 | 2 | 64 |
| $q=0$ | $X\to k$ | 2 | $(0,0,2)$ | 16 | 2 | 4 | 8 |
| $q=0$ | $X\to k$ | 2 | $(0,0,2)$ | 15 | 2 | 6 | 12 |
| $q=0$ | $X\to k$ | 2 | $(0,0,2)$ | 17 | 2 | 5 | 10 |
| $q=0$ | $X\to k$ | 2 | $(0,0,2)$ | 16 | 3 | 4 | 12 |

[P, X] Thus $9+104+36+140+2\cdot42=373$. The new finite supports are disjoint from the old scale boundaries by the polynomial supports or unit guards in round seven (also checked below for $q$). The old simple layer has $c$ a unit. A valid physical point would have $c$ regular and invertible on each branch through it. Thus every listed branch fails the scale condition, even when a product such as $cD$ is regular. The count is a lower bound. It does not assert exhaustion of the fibres before the upper bound is proved. No assumption about good reduction of the trace divisor is involved.

## [P, X] An exact equation for the moving plane curve

[crt.cpp](crt.cpp) uses the same grid and the same seven forced factors as the [round-six sampler](../round6/iib/sample.cpp). The interpolation sizes are 325 in $X$ and 421 in $k$ (four additional checks in each direction). The bidegree bounds follow from $7,11,18$ in $X$ and $9,11,18$ in $k$ for $E,P,Q$, the degree 57 bound in $D$ for the scale resultant, and the seven exact divisions. In particular the raw $k$ bound is $57\cdot9+3\cdot185=1068$, and the forced product removes 648. The quotient is the rationally irreducible curve of the first-pivot argument. On this curve $D,c$ are rational functions. One way to see uniqueness is that a second distinct generic solution would give multiplicity at least two in the raw norm away from its fixed factors. The simple-place argument and full rational recovery used in the earlier rounds give the same conclusion. Passing to the normalization therefore permits working with $k,X$ alone, even at poles and with singular special fibres.

[P] Clear the cubic by 28800, the cofactor tuple by 8640 and the six-moment tuple by 120. In the conventions of the sampler $P$ has cofactor degree one, $Q$ has cofactor degree two and both have moment degree one. Hence the grid value must be multiplied by
$$28800^{57}8640^{3(7+2\cdot6)}120^{39}.$$
[bound.py](bound.py) checks integrality, primitivity of each forced factor, the inverse pairing and the coefficient vectors. The quotient is integral by Gauss's lemma. Let $E_*,P_*,Q_*$ bound the sums of absolute coefficients of the three scaled inputs. The two Sylvester expansions have absolute coefficient sum bounded by
$$E_*^{57}(P_*^7 Q_*^6)^3.$$
Indeed the product of row sums includes every determinant summand. To pass to the quotient, logarithmic Mahler measure is additive, and the measure of a nonzero integer polynomial is nonnegative. For the latter claim apply the one-variable Jensen inequality successively to leading coefficients. The coefficient bound for a polynomial of bidegree $(324,420)$ is at most $2^{744}$ times its multiplicative Mahler measure. Apply the univariate coefficient inequality to the first variable, integrate its logarithm over the second circle and repeat for the resulting coefficient polynomial. This proves the required bound without assuming that exact division decreases coefficient norms.

[X] The resulting bound has 4,252 bits. The first 160 primes strictly above $2\cdot10^9$ give 4,944 bits of modulus. The CRT is split after 85 primes and the signed intermediate coefficients retain their content. The final largest coefficient has 1,437 bits before primitive normalization and the content has 304 bits. Only at the end is that scalar removed. The curve digest in [checks.log](checks.log) is a regression check. Reproduction of the proof uses the two stages of CRT. No large data file is required from the workstation.

## [P] Local computation on the plane curve

[tree.hpp](tree.hpp) follows selected Newton polygon edges. A branch record consists of a polynomial in local variables $t,W$, the formula for the base coordinate and $X=X_0(t)+a t^b W$. Initial translations and scalings are specified in the code. In particular for $k_*\ne0,\infty$ the initial base variable is $(k-k_*)/k_*$. For nonzero finite $X_*$ the initial variable is $X/X_*-1$. At an edge of order $n/e$ in lowest terms let $z$ be a nonzero root of the edge polynomial in $W^e/t^n$. Take $jn\equiv 1\bmod e$ (take $j=0$ for $e=1$). Substitute
$$t=z^{-j}v^e,\qquad W=z^{(1-jn)/e}v^n(1+W_1),$$
divide by the minimum weight $m$ and continue at $W_1=0$. Subsequent orders must be positive. For a table of $R$ rows known modulo $t^S$, the unknown terms start at weight at least $e S+\min(0,n(R-1))$. Subtract $m$ from this precision and allow further truncation. Discarding higher rows is allowed only when their entire contribution is beyond that precision. The subsequent positive slopes make this valid. A truncated edge is used only for the indicated terms, with constant and linear coefficients of the transformed polynomial checked exactly. A simple root gives a unique solution by the formal implicit function theorem.

[P] Each step adjoins the edge root, with no arbitrary extra choice of an $e$-th root. Indeed the old $t,W$ have orders $e,n$ in the new parameter and their leading quotient recovers $z$. Bézout's identity recovers the new valuation group. Equivalently the $e$ conjugate leading coefficients at fixed old $t$ are transitively permuted by rotations of the parameter. Iterating proves primitivity and separation of branches by the successive leading quotients. Each embedding of the final residue field supplies one branch, counted once, with ramification the product of the step denominators. [field.hpp](field.hpp) factors over a number field by a separating linear form on the squarefree algebra. It checks the power basis and the two recovered generators before using them. In the log, each step gives $n/e$, absolute degree after extension and multiplicity. The quadratic-base degrees therefore include both roots of $q$.

[P] [series.hpp](series.hpp) records a lower order and an exclusive absolute precision for each Laurent jet. For a sum the precision is at most the smaller precision. For a product the known relative length is at most the smaller relative length. Inversion requires a visible leading term. The coefficient recursion at a simple root uses only the available terms in each power of the variable. [exact.cpp](exact.cpp) first recovers $D$ from $E$, and then $T,s,\beta$ from the generic cofactor formulas. For $c$ it uses the two original scalar rows 2 and 1, with $n_0=\sum A_j c^j n_j$ and $A=(54,-675,3300,-7425,7722,-3003)$. Because the generic functions are rational in $k,X$, their images in the completed field have integer orders with leading coefficients in the current residue field. For $E$, and then for row 2, both endpoints of the polygon must be visible. Each lower vertex has a known nonzero coefficient. All possible integral slopes are visited and every initial coefficient used by the test is known. In the two-row test the leading coefficient must be a root of the gcd of both initial polynomials. Retain only linear factors over the working field. Translate multiple roots and repeat, keeping all choices consistent to the available precision.

[P] The exact generic solution guarantees existence. This is why rejection by a visible nonzero residual and retention of just one possible jet suffice. Vanishing of finitely many coefficients alone would not prove existence. The program checks all six scalar rows as a further control. A zero or pole at the centre never triggers an affine substitution into a formula with zero denominator. Inversion is in the Laurent field at the generic arc.

## [P, X] Pairing and trace

Put $U_j=c^j n_j$, $U_0=\sum A_j U_j$, $M_j=jcT U_{j-1}+(s-2-j)U_j$ for $j>0$, with $M_0$ from row 1 as in [round seven](../round7/README.md). For each of $V=U,M$ the four column entries on monomial $j$ are
$$V_j,\qquad jV_{j-1},\qquad
\begin{cases}\sum G_i V_i&j=1,\\j(j-1)V_{j-2}&j>1,\end{cases}\qquad j^2 V_{j-1}.$$
Here $G$ gives $Jf(1)-f'(0)/56$. The first two rows for both vectors give the constraints. Gaussian elimination with smallest-order pivots gives a basis $Z$ with identity in the two free columns. The last two rows restricted to $Z$ give $H,T_0$. Set $b=\det H$, $L_0=T_0\operatorname{adj}H$, $V=L_0 Z$. In the free columns use
$$S_{0,ij}=(j+1)(b Z_{ij}-V_{i,j+1})-A_j V_{i1},\qquad V_{i7}=0.$$
Here $S_0$ includes the identity shift in the trace condition. Membership holds by the generic identity on the rational moving curve. Evaluate
$$N=\det(\operatorname{tr}(L_0 S_0)I-\operatorname{tr}(S_0)L_0)=b^4\tau.$$
Both leading terms are required visible. The log reports $v(b),v(N)$ and the exclusive precision of $N$. For example in the order-22 pair these are $56,246,250$. The adjacent eight branches with $v(b)=10$ give $v(N)=40$ and contribute zero. Omitting the scale guard permits these formal branches of the compactified source. Other guards can fail there as well. The actual Laurent solutions and the unit group are positive and negative controls for the zero test.

## [P, X] The remaining 32 branches at zero

This calculation avoids Taylor expansions in a degree-32 field. Set
$$z=ck,\qquad k=r z^3,\qquad X=kY,\qquad D=kd,\qquad T=kt.$$
Divide the ordinary moments by $5k$. The primitive opening recurrence of [round seven](../round7/README.md) gives
$$n_j=5k^{j+1-\max(0,j-4)}a_j(k,Y),\qquad
(a_j(0,Y))_{1\le j\le6}=(1+Y-Y^2,Y(1-Y),-Y^2,(18-10Y)Y^2,(20-10Y)Y^2,(20-10Y)Y^2).$$
The normalized ordinary moments are $z^j a_j/k^{\max(0,j-4)}$. Of indices 1 through 6 only the last is nonzero in the limit. Write $H=-3003a_6/r^2$ for the limiting zeroth moment, using central values for the $a_j$ from here on.

[P] Divide ordinary rows $j=5,6$ by $z^j/k^{j-4}$. Only the diagonal terms remain at the centre, giving $s=14,\ \beta=-42$ with an invertible two-by-two Jacobian. Divide rows 1 through 4 by $z^j$. The remaining four central equations in $Y,d,t,H$ are
$$
 (6d-2t)H+20a_1=0,\qquad
 j(j-1)dt a_{j-2}+j((13-j)d-(j+1)t)a_{j-1}+(j-5)(j-6)a_j=0
 \quad(2\le j\le4),
$$
where $a_0=H$. Use equation 3 to solve for $t$, then equation 1 for $H$. The resultant in $d$ of the two cleared equations is
$$9216Y^{12}(11Y^2-21Y+9)^2\phi_{16}(Y).$$
[X] [origin.py](origin.py) generates the degree-16 factor and uses the linear subresultant to propose $d$. It checks all equations, squarefreeness, nonzero entries, the four-by-four Jacobian and the limiting trace test in the full reduced algebra at 1,000,003. No completeness assertion about this elimination is needed. Each of the 16 points lifts by the Jacobian criterion in characteristic zero. Each has two distinct unit choices of $r$, since $r^2=-3003a_6/H$. The two high rows together with the four low ones have invertible Jacobian, using $dH/dr=-2H/r$. The resulting arcs have parameter $z=ck$, with $Y$ and $r$ distinguishing them. Their initial $Y$ differs from 2 and their node orders or ramification distinguish them from the other listed groups.

[P, X] On the punctured arcs the opening and node conditions hold. The cubic pure-direction factor starts with $5k(2-Y)$, and the first opening rank entry starts with $k^4Y(15Y^2-46Y+27)/1728$. The high pivot reduces, after row scaling, to the two diagonal constraints and the entry $12d a_2-20a_3$. These coefficients and $dt(d-t)(d-Y)(t-Y)$ are units. Thus these nonconstant shapes with generic finite scale lie on the moving component. The generic forced-divisor exclusions from round three apply. No valid point can have $c=1/(rz^2)$ at the centre.

[P] For the limiting trace use $G(\xi)$ with $\xi$ the physical variable divided by $z$. Multiply the basis monomials by $k^{\max(0,j-4)}$. In the first constraints the block at 5 and 6 is invertible because $a_5a_6\ne0$ and the two multipliers $12-j$ differ. Those columns tend to zero in the second constraints, the scaled derivative pairing and the scaled node pairing. On indices 1 through 4 use
$$V=(H,a_1,\ldots,a_4),\quad W_0=6H,\quad W_j=(12-j)a_j+jt a_{j-1}.$$
The second constraints have entries $jV_{j-1}$ and $jW_{j-1}$. The other two rows have entries $j(j-1)V_{j-2}$ (zero at 1) and $j^2 V_{j-1}$, and likewise for $W$. The shift from monomial 5 to 4 vanishes. The correction from $K'$ has coefficient proportional to $z^j/k^{\max(0,j-4)}$, which stays bounded and vanishes on indices 1 through 4. These are precisely the scaled operator formulas with the common factor $z$ removed from $L$. [X] The checker verifies the kernel pivot, invertibility of the pairing, membership and the unit limiting determinant. Hence $\tau$ has order two, proving the last 64. Changing the first equation by 1 rejects the residue data.

## Reproduction

[X] Run in this directory with a new absolute work directory. A standalone build needs FLINT, GMP with its C++ bindings, pkg-config, a C++17 compiler, Python 3 and the round-six Python dependencies. Tested with FLINT 3.6.0, Python 3.13.9, SymPy 1.14.0 and NumPy 2.3.4. Use SymPy at least 1.13 for the parent scripts. No msolve input is used. All checks are single-threaded. Keep assertions enabled.

~~~sh
w=$(mktemp -d)
sh run_all.sh "$w" build
sh run_all.sh "$w" curve
sh run_all.sh "$w" check
~~~

[X] These are the three parts of the default target. The CRT parts took about 43 and 38 CPU seconds locally. The local branch checks together took about 36 seconds. The largest data arrays have 136,825 entries for the curve and at most 325 by 421 field elements for its initial Taylor table. [H] Budget 1 GB RAM and 0.5 GB temporary disk for these checks. The pencil and characteristic comparison are separate targets. [checks.log](checks.log) records actual results.

