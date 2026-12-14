# Round 5. The I-alpha / II-beta exclusion

**[P, X] I-alpha / II-beta is excluded over every characteristic-zero field.** The complete admissible I-alpha source after the reflected trace consists of 422 geometric points, all in one Galois orbit. At each point one of the two assignments passes the opposite scalar identity. Both assignments fail the II-beta opening. [P, X, Q] With the preceding A-branch results, six finite B–B pairs remain. The labels have the meanings in the [parent README](README.md).

| Source / opposite opening | Characteristic-zero result | Additional round-five check |
|---|---|---|
| I-alpha / II-beta | [P, X] Excluded | [M] Full degree 422, squarefree at 1,000,003. Both assignments checked on all six residue orbits. |
| I-beta / I-beta | [P, X] Finite, open | [M] I-beta cubic nonzero on both assignments at 2,335 sources. |
| I-beta / II-alpha | [P, X] Finite, open | [M] II-alpha cubic nonzero on both assignments at the same 2,335 sources. |
| I-beta / II-beta | [P, X] Finite, open | [M] II-beta cubic and compatibility minor coprime on both assignments at the same 2,335 sources. |
| II-alpha / II-alpha | [P, X] Finite, open | [M] II-alpha cubic nonzero on both assignments at 2,301 sources. |
| II-alpha / II-beta | [P, X] Finite, open | [M] II-beta cubic and compatibility minor coprime on both assignments at the same 2,301 sources. |
| II-beta / II-beta | [P, X] Finite, open | [P, X] The ordinary sections $k=2X+4$ and $k=2X+5$ are excluded on all four pivots. Round four covered $k=2X+3$. |

## A polynomial certificate for the complete I-alpha source

[P] Let $C(D,T)$ be the primitive bidegree-$(36,18)$ source equation. Use its original leading coefficient when differentiating. On the surviving chart the scale is $c=A/B$, where $A,B$ are the two degree-eleven Sylvester cofactors after common-content removal. Round three proves $B C_T\ne0$ at every possible solution, including the singular and degree-drop fibres of the original scale resultant. The directions $D,T$ are the normalized double and simple bridge nodes in opening coordinates. The simple node in plane coordinates is $z=1-cT$. Write $v=D_z f$ and $\tau=\det(bI-tL)$, where $S$ includes the added identity, $t=\operatorname{tr}S$ and $b=\operatorname{tr}(LS)$. These are the operators of Section 9. [Source equations](bb/ia.json) · [Critical fibres and global scale formula](round3.md) · [Reflected trace and degree bound](round4.md)

[P, X] The archived integers give one univariate polynomial $H$ and a polynomial $U=\sum_{j=0}^{17} U_j(D)T^j$ satisfying
$$
                   \tau U = H C_T \quad \text{in }\mathbb Q(C).
$$
The first line gives the 440 coefficients of $H$, and the next 18 lines give the 478 coefficients of each $U_j$, all in ascending powers of $D$. The maximum coefficient length is 1,621 bits. This identity makes $H(D)=0$ necessary even if a different sheet above the same $D$ has a pole of the trace. [Integer certificate, gzipped text](bb/round5/ia-inverse.txt.gz) · [Integer input generator](bb/round5/export.py) · [Verifier](bb/round5/exact.cpp)

[P, X] To verify the identity, take the smooth projective normalization. The pole divisors of $D,T$ have degrees 18 and 36. In the fixed pivot of columns $1,2,3,4$, the two homogeneous sections defining $\tau$ have bidegree $(26,26)$ in $(f,v)$. Indeed the cleared numerator is the section in round four and the denominator is $d^4\Delta^3$, with $d=\det\mathcal H$ in the cofactor basis. The line bundle degree on the source is at most $26(2\cdot198+54)=11,700$. Hence the rational function on the left minus the right has pole degree at most
$$
 11,700 + 18\max(477,439+36) + 36\cdot17 = 20,898.
$$
The maximum uses the common pole divisors of the two coordinate functions. Each accepted rational $D$ preserves degree 18, has squarefree $C(D,T)$, and has unit cofactor, pivot and reflected pairing denominators on the entire fibre. The verifier works over $\mathbb Q[T]/C(D,T)$ and tests equality of every coefficient. Of 1,200 distinct reduced fractions it accepts 1,196, giving 21,528 distinct zeros. The four unused fractions are $1/2,3,5/3,11/7$. Rational irreducibility of $C$ suffices for this count. If its geometric components split, they are conjugate, and a nonzero rational function cannot vanish identically on just some of them. [Exact computations](round5.log)

[P, X] The same fibres check both plane membership rows in all six polynomial coefficients. For the degree argument, take the two kernel vectors in cofactor coordinates. They and $\Delta$ have bidegree $(2,2)$. The image vector after multiplication by $d$ has bidegree $(7,7)$. Multiplying this vector by $\Delta$ and subtracting its two complementary coordinates times the kernel vectors gives a residual of bidegree $(9,9)$. Its section degree is at most $9(2\cdot198+54)=4,050$. Thus membership holds generically and extends wherever the plane and operator are defined. There the trace is intrinsic, so the displayed certificate also applies across changes of rank-four pivot. [Matrix arithmetic](bb/round5/operators.hpp)

[X] Up to a rational scalar, the exact denominator is
$$
 H=(D-1)^3(2D^2+3D+2)
 (36D^6-60D^5-39D^4+20D^3+321D^2-470D+200)^2 F(D),
 \qquad \deg F=422.
$$
The primitive coefficients of $F$ are archived in ascending powers of $D$. The integer factorization is recomputed, compared with those coefficients, and its product is checked coefficient by coefficient. Independently, at $1009,1013,1019,1021,1031$ the reductions of $F$ are squarefree and keep degree 422. Intersecting the subset sums of the modular factor degrees leaves zero possible proper rational factor degrees. This certifies the single rational orbit. [Exact eliminant](bb/round5/ia-eliminant.txt) · [Factorization](bb/round5/factor.cpp) · [Degree certificate](bb/round5/orbit.py)

### The small and multiple fibres

[P] At an admissible source $C_T\ne0$, so $D-D_0$ is a uniformizer at that geometric point. If its base factor occurs to order $e$ in $H$ and $\tau=0$, then $\operatorname{ord} U=e-\operatorname{ord}\tau<e$. In particular a simple base root requires $U\ne0$. A double base root requires either $U\ne0$ or $J\ne0$, where $J=C_T U_D-C_D U_T$. This uses the valuation of a polynomial on the source normalization and accounts for trace zeros of different orders on different sheets.

[X] Exclude $D=1$ by the original node guard. For each of the quadratic and sextic base fields form the entire degree-18 fibre $C$ there and let $G=T(T-1)(T-D)A C_T^2$. Every admissible point has $G\ne0$. The following are exact remainders in the indicated number field, computed modulo its monic $C$ in $T$. There is no reduction modulo a prime in this test. [Remainder verifier](bb/round5/small_fibres.py)

| Base degree | $e$ | $GU\bmod C$ | $GJ\bmod C$ | Conclusion |
|---:|---:|---:|---:|---|
| 2 | 1 | 0 | unnecessary | [P, X] No admissible trace zero. |
| 6 | 2 | 0 | 0 | [P, X] No admissible trace zero, including a simple zero above the double base factor. |

### Coordinates on the degree-422 orbit

[P, X] Write $C_j=[T^j]C$ and set
$$
 t_* = \frac{C_{18}U_{16}-C_{17}U_{17}}{C_{18}U_{17}}\quad\bmod F.
$$
All 18 coefficients of $(T-t_*)U$ vanish modulo $(F,C)$ after clearing the displayed denominator, which is nonzero modulo $F$. The checker verifies divisibilities in $\mathbb Z[D]$. Since $U_{17}\ne0$ modulo $F$, multiplication by $T-t_*$ kills a nonzero polynomial of degree less than 18. Therefore $C(D,t_*)=0$. Every admissible zero above $F$ has $U\ne0$ and hence $T=t_*$. Conversely $C_T(D,t_*)$, $U(D,t_*)$, $B(D,t_*)$, the rank pivots and all source guards are units at the recorded simple place. In particular $\tau=0$ at the lifted point. The global scale formula and the source recurrence give the local equations there. This proves there is exactly one such point above each root of $F$, all coordinates in $\mathbb Q[D]/F$. [Exact support identities](bb/round5/support.cpp)

[M] At $p=1,000,003$ the reduction of $F$ retains degree 422 and factors without repetition in degrees $1,2,4,81,128,206$. The coefficient file records the eliminant and the residues of $T,c$, the opening parameters $a,b$, $s,\beta$, both physical source nodes and the source vectors. For each assignment it also gives the simple and double reflected nodes, the scalar parameters, the normalized eigenvector $g$ with $g_1=1$, the six physical moments and both opening polynomials in $X$. Every listed field element is in ascending powers of $D$. The squarefree degree count refers to the exact guarded characteristic-zero eliminant. The proof uses round three to treat characteristic-zero critical fibres before reduction. [Residue coordinates](bb/round5/ia-roots-mod.json) · [Checks over the product algebra and every factor](bb/round5/eigenlines.py)

## Tests on both reflected eigenlines

[P, M] At each root the verifier checks $P(c)=Q(c)=0$ and the full source identity $(D_y+I)(D_z f+s f)=\beta f$. It builds the four moment rows anew, checks rank four and inverts the reflected pairing. It checks all coefficients of plane membership, $t\ne0$, the distinct eigenvalues $w=b/t$ and $Y=\operatorname{tr}L-w$, and both left eigenvectors. For either proposed simple node it solves for $s'$ so $v'=D_w g+s'g$ belongs to the other eigenline. It checks all twelve joint moments, determines $\beta'$ from the linear coefficient, then tests $(D_Y+I)v'=\beta'g$. Swapping the assignment swaps $w,Y$ in this test.

[P] Put $m_j=B(Jg,t^j)$. For any candidate opposite scale $c'$, the normalized moments are proportional to $m_j/(c')^j$. The II-beta equations of Section 3 eliminate this common scale and the other opening node from two necessary conditions. For $h_j=m_{j+1}-Xm_j$ set $d=h_1h_3-h_2^2$, $s_h=h_1h_4-h_2h_3$, $p_h=h_2h_4-h_3^2$. Test the recurrence $r=d h_5-s_h h_4+p_h h_3$ and the compatibility minor $q=AE-BG$ with the coefficients of Section 3. They are necessary also when the moment determinant vanishes. The coefficient of $X^3$ in $r$ is a unit at every recorded root, so the homogeneous cubic excludes $X=\infty$. A constant affine gcd then excludes every possible normalized II-beta opening over the algebraic closure. [Opening equations and derivation](README.md)

| Assignment at each of the six residue orbits | Four-row rank, plane, twelve joint moments | Opposite scalar rows | II-beta opening |
|---|---|---|---|
| $w=b/t$ simple | [M] Pass | [M] Pass all six | [M] $\deg r=3$, $\gcd_X(r,q)=1$. |
| Other eigenvalue simple | [M] Pass | [M] Fail | [M] $\deg r=3$, $\gcd_X(r,q)=1$. |

[P, X] To lift, take the simple place $D=522782$ of the irreducible $F$ at $p=1,000,003$. The degree-422 support identity already identifies the unique source in its base field. The denominators of $T,c$ and of both plane and eigenline reconstructions are units, the two eigenvalues remain distinct, and the normalized eigenvectors remain nonzero. In the eigenbasis, $b=w t$ says $(Y-w)S_{22}=0$. The vanishing of this diagonal entry gives the full scalar condition for the compatible assignment by Section 9, also in characteristic zero. The cubic leading coefficient is a unit, so every possible $X$ over any further extension is integral at a place above this one. The residue gcd rules out every such $X$. Equivalently the homogeneous resultant is a local unit. Conjugacy excludes the entire orbit and hence the pair in characteristic zero.

[M] **Deletion control.** At $(D,T,c)=(522782,50292,667878)$ take the scalar-compatible simple node $w=710653$. Deleting $AE-BG$ from the two necessary II-beta tests leaves the root $X=958052$ of $r$. The deleted minor evaluates to $172801$. This source and assignment satisfy both local scalar identities, the rank and plane conditions, and all twelve joint moments. The control concerns the two opening equations used in the exclusion. [Recorded output](round5.log)

## I-beta and II-alpha sources

[M] Write $a=X$ or $k$ and work over the degree-54 fibre of $C(a,D)$. After cancellation, the two scale cofactors have bidegree $(63,38)$. On each source evaluate $C_D/\tau$ in the power basis in $D$ at $a=2,\ldots,15001$ modulo 1,000,003. Each state gives 14,998 usable fibres. Fit the constant and two highest coordinate functions. At a simple common pole of the highest coordinates, take their residue ratio and subtract $C_{53}/C_{54}$. Each proposed node is substituted into the original curve, both scale equations, the ordinary opening with its guards, and the full local scalar identity. Thus the results in the table can be checked independently of any claim about completeness of the fits. [Sampling kernel](bb/round5/trace.cpp) · [Residue and opening tests](bb/round5/other_roots.py)

| Source | Degrees of first fitted numerator and denominator | Residue orbit degrees directly rejected on both assignments | Geometric points |
|---|---|---|---:|
| I-beta | [M] 2,501 and 2,409 | [M] 6, 9, 10, 47, 112, 150, 569, 1,432 | 2,335 |
| II-alpha | [M] 2,433 and 2,341 | [M] 2, 3, 3, 5, 8, 22, 636, 787, 835 | 2,301 |

[M] At these sources both homogeneous opposite cubics of Section 3, for I-beta and for II-alpha, are individually nonzero on each assignment. For II-beta the cubic and $AE-BG$ have gcd one on each assignment. The scalar-compatible assignment passes all twelve mutual moments and the opposite scalar rows. Deleting the opposite opening leaves this assignment on every reported orbit. For I-beta the untested repeated factors have degrees and multiplicities $(1,2),(2,2),(28,2)$. For II-alpha they are $(1,2)$ three times, $(1,4),(2,3),(6,2)$. In each state one simple degree-2 and one simple degree-10 factor encounter a zero scale or affine-pivot denominator. These factors, critical fibres and possible bad reductions prevent a whole-pair conclusion from the modular checks. [Orbit-by-orbit output](round5.log)

## Ordinary II-beta sections

[P, X] Apply the exact fixed-line calculation from round four with $k=2X+w$. On each of $w=4,5$ the degree-612 base factor has a simple place where the original node cubic is full degree and its gcd with the scale projection is linear. The unique common scale passes the source equations and has nonzero trace. The degree-3, 11, 22 and 25 bases are handled on all admissible pivots at their actual node and scale degrees. At a later pivot only roots where the preceding pivots vanish are retained. Exact gcds with forbidden node divisors are taken before the residue checks. The full retained node degrees and unit scale leading coefficients allow the local lifting argument for all algebraic roots. Dropping the trace retains the degree-612 witnesses. The lower-base checks include single-scale-equation controls on nonempty retained fibres. [Section verifier](bb/round5/sections.py) · [Original line argument](round4.md)

| $w$ | Simple place $(p,X,D)$ for the degree-612 orbit | Opposite test |
|---:|---|---|
| 4 | [X] $(1009,189,294)$ | [X] Nonzero trace at the unique common scale. |
| 5 | [X] $(1013,434,763)$ | [X] Nonzero trace at the unique common scale. |

## Systems and workstation runs for the six open pairs

[P] Use an independent copy of the ordinary source at each end. For I-beta and II-alpha its coordinates are $(a,D,c)$. Solve rows $4,5,6$ of the local recurrence by cofactors for $(T,s,\beta,1)$ and use row 2 for $n_0$. Keep the two scale equations. For II-beta use $(k,X,D,c)$ and any three of rows $3,4,5,6$ with nonzero affine minor. Keep the omitted row and the two scale equations. Rounds two and three treat lower ranks and exceptional openings. Across the ends impose the eight $B$-moments with multipliers $1,t$ on the two bases and the single equation $B(Jf,g)=0$. Section 9 recovers the other three. Retain all scalar and vector guards, including the endpoint derivatives and the four spectral differences. A projected zero requires the original tail and bridge checks. [Exact circuit and guards](bb/systems.json) · [Compact systems and bounds](round4.md)

| Pair | Compact unknowns / equations | Choices of pivots (left × right) | Source bound |
|---|---:|---:|---:|
| I-beta / I-beta | [P] 6 / 13 | 1 × 1 | 68,796 |
| I-beta / II-alpha | [P] 6 / 13 | 1 × 1 | 68,796 |
| I-beta / II-beta | [P] 7 / 14 | 1 × 4 | 68,796 |
| II-alpha / II-alpha | [P] 6 / 13 | 1 × 1 | 68,796 |
| II-alpha / II-beta | [P] 7 / 14 | 1 × 4 | 68,796 |
| II-beta / II-beta | [P] 8 / 15 | 4 × 4 | 1,773,486 |

**[H] First five pairs.** Reconstruct the two inverse traces over the rationals first. Three pairs share the I-beta source and two share the II-alpha source. The driver uses successive primes greater than $10^9$ and a fixed linear combination of the components formed by Horner evaluation at 131. At every usable prime it checks all component numerators on extra fibres. The CRT output is a proposal until the exact identity check passes. Prime ranges and disjoint blocks of rational test nodes can be distributed independently. At the fitted degrees the pole bounds for $\tau U-H C_D$ are 208,620 and 204,948. This requires respectively at least 3,864 and 3,796 **accepted** degree-54 fibres. In these states $C_D$ or the scale cofactor can vanish at a candidate. A verified inverse still requires analysis of these loci. Intersect $C$ with its partial and the scale cofactors, restore the original scale rows at their actual degrees, and use the guarded systems on the exceptional fibres.

[N, H] One usable prime for all 54 numerator rows took 4.1 s and 80 MiB for I-beta, and 3.9 s and 84 MiB for II-alpha. The integer source-table builds peaked at 733 and 789 MiB. The cache uses 0.53 or 0.51 MiB per usable prime. Budget roughly 1–3 core-hours per source for a first 1,000–2,000-prime run, plus the CRT cost as the coefficients grow. The required heights are unknown. An exact trace evaluation at $a=-2$ took 8.7 s and 60 MiB for I-beta, 15.4 s and 120 MiB for II-alpha. A later I-beta fibre reached the 55 s pilot cutoff. At 10–150 s per accepted fibre, exact verification alone takes roughly 11–160 core-hours per source. Allow 2–8 GiB per worker as a planning estimate for the coefficient arrays and larger fibres. The driver caps each Linux job's address space at 30 GiB. The exceptional-fibre cost is unmeasured.

[X, H] From this directory, pick a working directory with space for the cache. Prime indices and fibre ranges are half-open. The verify stage prints the accepted fibres and geometric zeros. Sum disjoint ranges only. Run the same commands with state `IIa` for the other source. [Workstation driver](bb/round5/workstation.sh) · [Reconstruction](bb/round5/reconstruct.py)

```sh
driver=bb/round5/workstation.sh
w=/tmp/rk-round5-work
sh "$driver" prepare "$w"
sh "$driver" primes "$w" Ib 0 100
sh "$driver" crt "$w" Ib 2000
sh "$driver" verify "$w" Ib 0 20
sh "$driver" residues "$w" IIa
```

**[H] II-beta / II-beta.** For the first-pivot projection use $w=k-2X$. The sampler factors the integer line projection, selects the degree-612 factor, and checks squarefreeness after reduction. In $\mathbb F_p[X]/C_w$ it recovers $D$ as the linear gcd of the cubic and the scale projection, then $c$ as the linear gcd of the original scale rows. It checks the pivot units and plane membership before exporting the 612 power-basis coefficients of $(\partial_X C_w)/\tau$, with $C_w$ monic in $X$. Both test lines $w=3,4$ gave complete length-612 samples at 1,000,003. The other pivots and isolated boundary points still require the original equations. [Line sampler](bb/round5/iib_sample.py)

[N, H] Two complete sample lines at small intercepts took 10.9 s together and peaked at 197 MiB. At that rate 1,024 lines take about 1.6 core-hours and 100,000 lines about six core-days per prime. Large intercepts can take longer. The trace bound 1,773,486 counts source points and does not predict the degree of this particular interpolant. Start with short ranges and double the fit size with independent holdouts. Use the larger prime 1,000,000,007 for long runs. The fitter retains three projections per line and requires at least 32 holdouts. It reports proposed numerator/denominator degrees or an incomplete fit. The cost of the complete rational projection is unknown.

```sh
sh "$driver" iib-lines "$w" 3 1100 1000000007 > "$w/iib-lines-3-1100"
sh "$driver" iib-fit "$w" --prime 1000000007 --count 1024 \
  --out "$w/iib-fit.json" "$w/iib-lines-3-1100"
```

[X, H] For direct elimination the driver can also write all 27 pair/chart inputs or run any one. In II-beta, pivot indices $0,1,2,3$ omit rows $3,4,5,6$ respectively. Use index 0 for a degree-54 state. The exported system introduces coordinates for moments and plane vectors, reciprocal scalar guards, and affine witnesses $\sum_i v_i q_i=1$ for vector nonvanishings. Its projection is the guarded ordinary system on the named pivots. The lifted implementation has 105 variables and 78 equations. A positive-dimensional basis can include the free witness variables. A unit basis excludes that chart modulo the prime. A survivor requires projection and verification in the compact system. The msolve driver uses build HEAD-f5216f9, one thread, seed 131 and prime 1,000,003 with coefficients in $[0,p)$. Set `MSOLVE` and, for paths omitting the revision, `MSOLVE_SOURCE` to the corresponding executable and checkout. [Input generator](bb/round5/pair_input.py) · [Bounded solver driver](bb/round5/run_pair.py)

```sh
sh "$driver" input "$w" IIb IIb 3 2 > "$w/IIb-IIb-3-2.ms"
sh "$driver" pair "$w" IIb IIb 3 2 3600
```

[N, Q, H] The three-second msolve smoke run parsed the input with one thread and reached its time limit. Previous direct systems reached 25.7 GB. A one-hour trial per chart, under the 30 GiB Linux cap, gives a 27 core-hour first pass. Completion within that cap is unknown. Output distinguishes a modular unit basis, another basis requiring inspection and a resource stop. [Earlier resource measurements](../../realization/one_more/order14_24_branches/NOTES.md)

## Reproduction

[X, M] Run `sh run_all.sh round5` for the I-alpha factor, support, small-fibre and eigenline tests and the two new exact II-beta lines. Use `sh run_all.sh round5-exact` for the separate full characteristic-zero inverse-identity check. Use `sh run_all.sh round5-residues` for the I-beta and II-alpha residue checks and two full II-beta samples. All targets run single-threaded. To regenerate the integers use `prepare` followed by `crt "$w" Ia` with the workstation driver. The array was recovered at the 120th prime and independently verified over $\mathbb Q$. Its uncompressed SHA-256 is `e39d6929cbdc1a7bc8b26b5142817e46d75a3b4cd4d07134c9bee56a53a7e950`. [Verification log](round5.log)

[P, X, M] No inspected source and assignment survives all necessary tests. The five degree-54-source pairs and II-beta / II-beta remain open. [Q] Branch 1 and A2 retain their earlier certificates.
