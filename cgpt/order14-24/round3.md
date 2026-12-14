# Round three: finite A2 tests and B–B sections

[P, X] The two-common-quartic assignment is excluded on the full eleven-generator outer chart. For the regular/common-quartic assignment at most 244 central pairs remain, all reducing to $w=0$ at 65,537 in the common-quartic orientation. The two univariate rank tests per assignment and the B–B component list are given below. The [first-pivot certificate](bb/first-pivot-proof.md) proves ordinary II-beta/II-beta finite as well. Exclusion of the isolated B–B candidates remains open. [Unit and norm certificates](quartic-certificate.md) · [Check log](round3.log)

## A four-by-four quartic test

[P] Use local time on the left. Write $F(x)=f(t)/t|_{t=x}=a_0+\cdots+a_4x^4$, with $a_4=f_5$. For the central pair define $S_i=B(t^i,(t'-(1-w))g)$ and $m_i=S_{i+3}/((i+2)(i+3))$ for $0\le i\le4$. Thus $m_i=S(J^2t^{i+1})$. The two central equations $B(J^2f,g)=B(tJ^2f,g)=0$ give $\sum a_i m_i=0$ by adjointness of reflected multiplication. Put
$$
 b=-\sum_{i=0}^3 a_i m_{i+1},\qquad
 d=-a_4\sum_{i=0}^2 a_i m_{i+2}-a_3 b,\qquad
 M=\begin{pmatrix}
 m_0&m_1&m_2&a_4m_3\\
 m_1&m_2&m_3&a_4m_4\\
 m_2&m_3&m_4&b\\
 a_4m_3&a_4m_4&b&d
 \end{pmatrix}.
$$

[P, X] On $a_4\ne0$, extend the moments by the recurrence $F$ to obtain $m_5,m_6$. Then $b=a_4m_5$, $d=a_4^2m_6$. The matrix is the Gram matrix of the moment functional on $K[x]/(F)$ in the basis $1,x,x^2,a_4x^3$. For the cubic synthetic-division tail $L$ of the [one-end proof](interior/end_checks/README.md), the fixed-degree binary resultant satisfies
$$
 \operatorname{Res}_{4,3}(F,L)=a_4^5\det M .
$$
The checker expands both determinants over the integer polynomial ring. It substitutes $m_4=-\sum_{i<4}a_i m_i/a_4$ by first scaling all five moments by $a_4$. Homogeneity recovers the identity on the chart. This also handles a repeated quartic root or a drop in the cubic degree. The determinant itself is polynomial on the boundary. [Universal identity and controls](interior/last_pair/a2_round3.py)

[P] Each determinant term has degree two in $a$ and four in $m$. On the normalized residual central curve the resulting section has degree $2d_f+4d_g+4d_w=910$, using the exact degrees $(125,125,40)$ proved in the [last-pair note](interior/last_pair/README.md). At the degree-40 place the test is nonzero in both orientations, so the section is proper, also on the conjugate geometric components. It bounds all projective zeros counted with their orders. The raw Sylvester degree was 1,535. This cancellation alone saves 625.

### Charges on the residual curve

[P, X] Each of the 554 previously certified simple lifts has a unit **reflected quartic determinant**, in addition to a unit opposite regular-prefix resultant. This is checked in the entire squarefree residue algebra at 65,537. Thus these points already fail the two-quartic equations themselves. Their distinctness as central pairs and their characteristic-zero existence use the earlier substitution, Jacobian, and unique-node checks in the same verifier. [Lift check](interior/last_pair/a2_lift.py)

[P, X] The next 90 zeros counted with multiplicity occur at pairs with a vanishing outer coefficient. Take the explicit dependent shapes from the [parent proof, Section 6](README.md), with valuation and degree $(m,n)$. For each indicated irreducible factor in $w$, the verifier solves the original eight equations linearly for the partner over the exact number field. Both polynomials are nonmonomials, so these points are outside the ten constant sections. At $w\ne0,1$ every central component dominates the node line; thus the points belong to the residual curve. The $8\times9$ affine Jacobian has rank eight. Fix one nonzero coefficient of each shape and use a free tangent coordinate as the local parameter. At every order the program solves eight linear equations and checks all eight. It computes the local order of the four-by-four determinant by truncated convolution over the number field. Field embeddings, repeated projections, and interchange of the ends are handled before adding the charges.

| $(m,n)$ on the left | Orbit degree | Rank deficiency of $M$ | Exact local order | Charge |
|---|---:|---:|---:|---:|
| $(1,3)$ | 1 and 4 | 2 | 2 | 10 |
| $(2,4)$ | 5 | 3 | 6 | 30 |
| $(3,5)$ | 5 | 4 | 10 | 50 |

[X] In particular, subtracting just the rank deficiency would miss half of this contribution. [Boundary points](interior/last_pair/a2_quartic_boundary.py) · [Local orders](interior/last_pair/a2_quartic_contact.py)

[P, X] Another 22 units of degree belong to moving branches that meet constant sections $(t^j,g_j)$, with $g_j$ the fixed partner from the central jet calculation. Normalize $f_j=g_1=1$. Over $\mathbb Q(w)$ seven of the eight equations solve for seven shape coefficients in terms of the remaining coordinate $x$ (centered at the section). The remaining equation has expansion $x^j(A_j(w)+O(x))$. The verifier checks every coefficient below $j$ exactly and verifies that the seven-row pivot is a unit and $A_j$ has a simple zero at every factor listed below. Formal implicit solution gives a smooth branch $w=w_0+O(x)$ of the residual equation after division by $x^j$. It leaves the constant section, and the central fibre over $w_0$ is finite. On the seven-equation surface, if the coefficient of $x^i$ in the quartic determinant vanishes to order $v_i$ at the factor, its order on this branch is at least $i+v_i$. The minimum of these bounds and the first omitted Taylor order gives the fourth column.

| $j$ | Factor in $w$ | Orbit degree | Local lower bound | Charge |
|---:|---|---:|---:|---:|
| 2 | $91w^2-98w+15$ | 2 | 2 | 4 |
| 3 | $7w-6$ | 1 | 4 | 4 |
| 4 | $9w-7$ | 1 | 6 | 6 |
| 5 | $2w-1$ | 1 | 8 | 8 |

[P, X] These four orbits have a monomial left shape, the previous ones have two nonmonomial shapes, and every lift has all four outer coefficients nonzero. The remaining degree is therefore at most $910-554-90-22=244$. This bound is for distinct central pairs even if a particular pair admits several opening parameters. [Monomial-section check](interior/last_pair/a2_constant_contact.py)

## Two systems in the single unknown w for each A2 pairing

[P] Use the eight physical central forms of [the central pencil](interior/end_checks/central_matrix.py). In its degree-five coefficient matrix let $T$ denote the 56 rows from five of the eight equations. For a ninth bilinear form $h$ let $A(h)$ denote the 70 rows using four central equations and $h$, and $D(h)=[T;A(h)]$. These have 126 columns. Use the two integer forms $h=L,N$ in the existing cover. At every $w\ne0,1$ at least one $D(h)$ is invertible by the gcd of the two exact determinants. This handles a collision of any number of central points.

[P] On either chart define 25 matrices of size 70 by
$$
 Z_{ij}= A(f_i g_j)D(h)^{-1}\binom{0_{56\times70}}{I_{70}}.
$$
They are the commuting coordinate operators for $f_i g_j/h$ on the finite central fibre. To see this first use eight general bilinear forms. Their intersection consists of 70 distinct points. For a point with quintic $f$, its vector of degree-five monomials lies in $\ker T$. In every lower row, expanding in the ninth form gives a multiple of its value at $(f,g)$: four independent coefficient rows in $g$ have cofactor vector proportional to $g$, and at smaller row rank that row is zero. Thus $A(h)$ of the monomial vector is a nonzero joint eigenvector with the displayed eigenvalues. A separating linear combination gives 70 independent eigenvectors. Commutativity and the determinant identity for every linear combination extend to all inputs on $\det D(h)\ne0$ by polynomial identity. More explicitly the characteristic determinant for a test form $l$ is $\det D(zh-l)/\det D(h)$. Its projective incidence interpretation was proved in the [last-pair note](interior/last_pair/README.md). It gives precisely the hyperplanes $l(f,g)=zh(f,g)$ for the geometric central pairs. Since the operators commute, simultaneous triangularization identifies their joint characters with those pairs, with multiplicity. This argument allows nonreduced fibres.

[P] Set $f_i^*=Z_{i1}$ and $g_j^*=Z_{1j}$ (one-based indices). Away from the outer guard their characters are independently scaled versions of the two shapes. Let $Q$ denote the quartic determinant above evaluated with these commuting inputs. Let $R$ denote the binary resultant of the two prefix equations of prescribed degrees 7 and 12 from [the prefix derivation](interior/end_checks/one_variable_prefix.py). Reverse the ends and replace $w$ by $1-w$ for the second test. For the following assignments form the two block rows
$$
 C=[C_L\ C_R],\qquad C^+=[C_L\ C_R\ (Z_{11} Z_{55})^{70}].
$$

| Assignment | $C_L,C_R$ | Number of systems | Scalar variable | Matrix sizes |
|---|---|---:|---|---|
| Regular / regular | $R,R$ | 2 | $w$ | $70\times140$, $70\times210$ |
| Common-quartic / regular | $Q,R$ | 2 | $w$ | same |
| Common-quartic / common-quartic | $Q,Q$ | 2 | $w$ | same |

[P] The test is $w(1-w)\det D(h)\ne0$ and $\operatorname{rank}C^+>\operatorname{rank}C$. On a local simultaneous generalized eigenspace a cut with nonzero value is invertible. If both cuts have zero value their images together are proper, as follows by simultaneous strict triangularization there. The guard is either invertible or its seventieth power is zero. This proves equivalence to a central point with all four outer coefficients nonzero passing both specified polynomial cuts. In particular points escaping the affine representation used for the 554 lifts are tested on exactly the same footing. The two rank systems are finite since their first cut meets the residual curve properly. For regular/regular the earlier degree-69 invariant bounds *physical* points by 11,385. The unreduced degree-201 resultant used here can retain additional points. For the mixed assignment at most 244 physical central pairs still require examination. The reflected norm excludes the entire $Q,Q$ assignment. To recover points at a retained node, solve the joint eigenvalue equations, recover the two projective shapes, and apply the original opening charts, coupling and rank guards. A positive rank test alone establishes the two indicated cuts.

[X, M] The circuit checks the universal quartic identity, both orientations at the degree-40 place, all 25 joint eigenvalues there, commutation and the Segre identities. The guarded image has dimension 40 in the test fibre. The prefix circuit uses a fixed-degree Sylvester determinant with a division-free recursion. At $p=19,w=3$ one central pair passes the right regular cut and fails the other three cuts. At $p=19,w=11$ another passes both left cuts and fails both right cuts. All four outer coefficients, the coupling and both rank-six guards survive in these controls. Reflection interchanges the deleted ends. An attempted global symbolic expansion of the smaller $Q,Q$ circuit stopped after 50.1 seconds at 217.5 MiB without a univariate gcd. The two regular-containing rank loci remain unevaluated globally. The two-quartic calculation uses the separate norm certificate. [Coordinate pencil](interior/last_pair/a2_round3.py) · [Exact univariate input circuit](interior/last_pair/a2_rank_circuit.py)

[P, X] The complete fibres over $w=3$ and $w=-2$ are excluded for all three assignments. On an invertible chart put $V=(Z_{11}Z_{55})^{70}$. Its generic rank is at most 40 since the ten constant sections account for 30 dimensions with multiplicity and the guard vanishes there. All 41-row minors therefore vanish at every characteristic-zero specialization on that chart. At $w=3$, reduction modulo 1,009 gives rank 40. On the image of $V$, the verifier restricts both cuts in both orientations, verifies the intertwining equations in dimension 70, and finds rank 40 for each restriction. Hence each product of a cut with $V$ has rank at least 40 over the rationals. Each cut is invertible on the whole guarded image. Reflection gives the fibre at $-2$. [Complete fibre calculation](interior/last_pair/a2_guarded_fibre.py)

## Exact status of the eleven-polynomial ideal

[M, H] For the specified input with $q_1=r_1=1$ and $u q_4r_4=1$, msolve's prime-field run at 65,537 returned the unit basis. Its rational reconstructions remain [H]. The physical univariate system above uses additional guards. Its reduction is not an ideal identity for this input.

[M] In the projective groups $(q,r,w,G,H)$, multidegree $(2,2,2,2,2)$ gives a $1600\times2700$ integer Macaulay matrix. Its rank at 65,537 is 1,503. Appending the outer target $q_1q_4r_1r_4 w_0^2G_0^2H_0^2$ raises the rank to 1,504. The attempted $(2,2,3,3,3)$ dense reduction reached the memory cutoff (980 MiB sampled). The reproducible runner includes the smaller probe and preflights the dense allocation. Neither result certifies rational membership or nonmembership. The characteristic-zero certificate for $1$ uses the [two reflected norms and the exact endpoint row spaces](quartic-certificate.md). [Matrix generator](interior/last_pair/a2_round3_macaulay.py)

## The component list for ordinary II-beta / II-beta

[P, X] On the open chart of [the B–B supplement](bb/README.md), take the generic line $k=mX+b$ over $K=\mathbb Q(m,b)$ with independent transcendentals $m,b$. Every opening curve has a point over $\overline K$ on this line. Indeed the linear function $k-mX$ is nonconstant on every geometric curve after extending by $m$. The earlier cubic, affine-rank and scale results make the fibres over an opening shape finite. This single list therefore covers curves vertical over either opening coordinate.

[P, X] Use the primitive cubic $E(D)$ of the supplement. Write $(t,s_0,b_0,u)$ for the cofactors on rows 4,5,6. Their common coefficient content in $k,X$ is $k^8(k-1)^3X^5$ and the common content of the six moments is $k(k-1)$. Both divide a guard on the first-pivot chart. Divide these contents separately. The cofactor entries have total opening degree at most 11, with respective $D$-degrees $2,2,3,2$. The six primitive $n_j$ have opening degree at most 7. In row 2 clear the denominator by using the moment vector
$$
 \left(2[3(Du+t)-Ds_0]n_1+[b_0-3(4u-s_0)]n_2,\; 2Dt n_1,\ldots,2Dt n_6\right).
$$
Insert this vector in the two scale rows of [the backward recurrence](bb/backward.py), retaining the rows before removal of any further content. Denote them by $P,Q$. The following are upper bounds.

| Polynomial | Degree in $X$ over $K$ | Degree in $D$ | Degree in $c$ |
|---|---:|---:|---:|
| $E$ | 13 | 3 | 0 |
| $P$ | 18 | 3 | 6 |
| $Q$ | 29 | 6 | 7 |
| $R=\operatorname{Res}_c(P,Q)$ | 300 | 57 | 0 |
| $H=\operatorname{Res}_D(E,R)$ | 1,641 | 0 | 0 |

[P, X] Use the fixed scale degrees 6 and 7. The existing residue test at $(p,k,X)=(1009,2,2)$ gives a full cubic, and its roots retain the scale leading coefficients, the removed contents, and a nonzero scale resultant. Hence $H$ is nonzero before and after the generic-line substitution. Padding the $D$ degree of $R$ only multiplies the norm by a power of the cubic leading coefficient. Any resulting extraneous opening points are checked in the original equations.

[P] The exact list needed is as follows.

1. For each irreducible $L(X)\mid H$ over $K$, form $K_L=K[X]/L$ and specialize $E,R$ there. Retain the irreducible factors of the affine gcd in $D$, of degree at most three. If $R$ specializes to zero use $E$. The nonzero-cubic theorem in the supplement applies at every retained physical shape.
2. For each retained node extension, impose $uDt\ne0$ and all original opening and node guards. Recover $T=t/u$, $s=s_0/u$, $\beta=b_0/u$ and $n_0$. Factor the affine gcd of the original scale rows at their actual degrees. The first scale polynomial is nonzero at a physical point, so the scale extensions have degree at most six. Retain $c\ne0$.
3. On each resulting field test the reflected plane, its trace and the two eigenline assignments, and the ordinary reflected opening with its first-pivot guards. Finiteness follows if every list entry fails. A surviving entry would give a curve of the tested necessary conditions and would require the remaining bridge checks.

[P, X] Thus the request is for a factor list over a specified function field, followed by extensions of degrees at most three and six. The projection-degree bound and the nonzero specialization were checked. The [completed factor and trace certificate](bb/first-pivot-proof.md) gives seven forced divisors of total degree 1,029. The residual degree-612 component is irreducible over $\mathbb Q$ and the reflected trace cuts it properly. [Degree and unit checks](bb/round3_components.py)

## The six finite B–B pairs

[P, X] For I-alpha the source curve in $(D,T)$ has bidegree $(36,18)$. For I-beta and II-alpha the surviving source curves in $(a,D)$ have bidegree $(90,54)$, where $a=X$ in I-beta and $a=k$ in II-alpha. The zero-node, singular-pencil and exceptional-vertical exclusions needed here are from [the B–B supplement](bb/README.md). Each row below excludes the **whole indicated section for every opposite opening**. Interchange of the two ends is allowed.

| Source | Newly excluded sections | Off-boundary orbit degrees on the section |
|---|---|---|
| I-alpha | $D=2$; $D+T=0$; $T=2D$; $D=2T$; $D+T=1$ | $18$; $36$; $36$; $36$; $45,2$ |
| I-beta | $X=3$; $D=1,1/2$; $T=1,1/2$ | $54$; $57,87$ respectively; $132,177$ respectively |
| II-alpha | $k=3$; $D=1,1/2,k$; $T=1,1/2,k$ | $54$; $57,87$, empty respectively; $131,177,37$ respectively |

[P, X] For prescribed $D$ or an affine relation between $D,T$ in I-alpha, substitute into the exact source resultant or its previously isolated moving factor and factor the resulting univariate polynomial. For a prescribed simple node $T=R(a)$ on the backward charts, take $\operatorname{Res}_D(C,t-R(a)u)$ against the moving curve $C$. The checker factors it over $\mathbb Q$ and accounts for every base factor. At $T=k$ the degree-19 factor has a linear common node which violates the guard in the exact base field. On the degree-37 factor the reflected trace excludes the scale. For the quadratic orbit at $D+T=1$, remove the exact zero-scale powers on that orbit before testing the remaining two scale polynomials. Their degrees are 3 and 4 and they are coprime at the indicated place. The source satisfies $c\ne0$.

[P, X] At each other retained base the chosen simple place preserves at least one full node degree and has a unique common residue node when a node still needs to be recovered. The first scale equation retains its leading coefficient there. Every common algebraic scale is therefore integral and reduces to a root of the verified residue gcd. On each such root the opposite plane calculation has unit denominators and a nonzero trace determinant. This is an exclusion of an entire rational orbit in characteristic zero. Exact row contents, orbit multiplicities and single-equation deletion checks are recorded in the log. The finite sets elsewhere on the three source curves still require the opposite opening and bridge tests. [Source fibres](bb/round3_fibres.py) · [Double-node and I-alpha sections](bb/round3_node_sections.py) · [Simple-node sections](bb/round3_simple_nodes.py)

[P, X] On a dense open subset of the I-alpha source curve $C(D,T)=0$, the remaining scale is a rational function of the nodes. For its degree-six and degree-seven scale rows $P(c),Q(c)$, set
$$
 A=\left.\partial_z\operatorname{Res}_c(P,Q+zc)\right|_{z=0},\qquad
 B=\left.\partial_z\operatorname{Res}_c(P,Q+z)\right|_{z=0}.
$$
Reduce both polynomials modulo $C$ and cancel their common content. Before cancellation $B$ is nonzero modulo $C$. At the generic point the leading coefficients are units. The product formula for the resultant then shows that exactly one root of $P$, counted with multiplicity, is a root of $Q$. Differentiation of the vanishing factor gives that root as $c=A/B$. The verifier interpolates the derivatives from seven exact resultant values, restoring the rational scalar of each primitive resultant before interpolation. The representatives both have bidegree $(58,41)$. At $(p,D,T)=(1009,2,802)$ their ratio is 320, the independently recovered root of the linear scale gcd. Exceptional points of $B=0$ still require direct scale rows. An exact integer-packed attempt to project $C=B=0$ stopped at 19.8 seconds and 869.2 MiB sampled RSS before producing a polynomial. The full finite-pair exclusions require imposing the opposite constraints on these source curves. [Generic scale calculation](bb/round3_scale.py)

### Both node projections on the I-alpha source

[P, X] On every surviving I-alpha/II-beta point of the plane curve $C(D,T)=0$, both $C_D$ and $C_T$ are nonzero. This excludes every singular node pair as well as all smooth ramification points of either coordinate. For each partial derivative take its resultant with $C$ in $T$, removing only the forbidden $D=0,1$. Both resultants have four linear and two quadratic base factors. Over five of these fields every common node violates a guard. Over $3D^2-3D-2=0$ the only guarded common node satisfies $D+T=1$, a section already excluded above. The complete list of larger factors follows.

| Derivative | Base degree and multiplicity | Simple place $(p,D,T)$ | Affine fibre |
|---|---|---|---|
| $C_D$ | $196$ once | $(1009,526,236)$ | One residue node, one scale, trace a unit |
| Both | $196$ twice | $(1009,845,986)$ | One residue node, two distinct scales, trace a unit at both |
| $C_T$ | $162$ once | $(1009,285,107)$ | One residue node, one scale, trace a unit |
| $C_T$ | $36$ once | $(1009,474,-)$ | Leading coefficient of $C$ vanishes in this number field. Its true degree 17 is preserved at the place and the affine derivative gcd is one. |

In the first three rows $C$ retains its full node degree 18 at the place, and the first scale row retains its full scale degree with unit constant coefficient. Every geometric candidate therefore reduces to one of the stated nodes and scales. At these points the reflected-plane pivots are units. [Critical-fibre verifier](bb/round3_singular_ia.py)

[P, X] There is consequently a single rational expression for the scale at **every** surviving I-alpha node pair. Off the original guards, the scale resultant equals the irreducible $C$ with multiplicity one up to a local unit. At a smooth point its gradient is nonzero. A binary scale gcd of degree at least two would give the Sylvester matrix corank at least two, annihilating every derivative of its determinant. Thus a surviving finite scale is the only projective common root and the binary gcd is linear, even at a degree drop. Form the 11 rows of binary degree eleven consisting of six monomial multiples of $P$ and five of $Q$. They are independent, since the smallest relation for binary forms of degrees 6 and 7 with a linear gcd has degree 12. Their kernel is generated by $(1,c,\ldots,c^{11})$ at an affine scale. The first two signed maximal minors give $c=U/V$, with $V\ne0$. Removing their common content, supported on $DT(D-1)(T-1)=0$, gives numerator and denominator of bidegree $(24,12)$. This removes the exceptional denominator test from the earlier derivative formula. Eliminating $T$ directly from the same scale rows gives one factor involving both $D$ and $c$, of bidegree $(18,18)$. The degree-18-by-18 factor contains the projection of the moving curve by irreducibility and the unit place $(1009,2,320)$, which avoids every other factor. The opposite opening and trace still have to be tested on this remaining locus. In a direct characteristic-zero expansion using the smaller scale formula, the four rows defining the reflected plane had bidegrees $(123,63),(147,76),(123,63),(147,76)$ after reduction on $C$. Computing their maximal minors reached the resource cutoff at 10.7 seconds and 821.1 MiB sampled RSS before a full reflected-plane equation was obtained.

## Reproduction

[X, M] From this directory, `sh run_all.sh round3` reproduces the new checks. The default `sh run_all.sh` includes the same block after the earlier checks. The 22 timed cases in the recorded run took 64.7 seconds in total. The slowest took 32.6 seconds and the highest sampled resident set was 707.9 MiB. They run serially with a per-case resource limit. The laptop used Homebrew msolve `HEAD-f5216f9`; modular coefficients are reduced to signed representatives in the input generator. The rational reconstructions remain available separately in `interior/last_pair/run_a2.sh`. The original order-12 and stored 25-stage controls are in the parent suite. [New check log](round3.log)
