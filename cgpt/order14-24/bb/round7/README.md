# Ordinary IIβ / IIβ, round 7

[P, X] There are at least **14,384** units of the zero divisor of the reflected trace in characteristic zero, all accounted for by excluded branches. This adds 555 on the two scale boundaries to the 13,829 simple lifts of the first pilot. [X] Both supplied point files pass local replay. Only the first is used in the count. [M] The proposed full characteristic degree is 14,757 in both fits. Thus the numerical gap is 373. **The upper bound of 14,757 remains to be proved.** The two-prime agreement does not prove it. The arithmetic argument here is independent of the projective degree estimate used in round six.

This is a standalone calculation for the ordinary IIβ / IIβ branch of the 24-stage order-14 problem. The labels distinguish proof [P], exact computations [X], quoted inputs [Q], modular observations [M] and conjectural statements [H]. The [first-pivot reduction](../first-pivot-proof.md) is an input. The [degree analysis](degree.md) proves the matching lower bound of 14,757 given the quoted sample runs. The [A2 checklist](a2.md) covers a separate branch.

## Why the replay at one prime suffices for 13,829 points

[P] In round-six notation let $h$ be the supplied monic polynomial of degree 13,829 and $R=\mathbb F_p[k]/h$, with $p=1000003$. Work in all factors of this algebra. The test of $h'$ makes it a product of separable fields. Lift a residue of $k$ to the unramified local extension with that residue field. In the proof below a unit means nonzero on **every** geometric factor. Nonunits used as divisors require a split or rejection.

[P] The proposed $X,D,c$ are elements of $R$. The replay in [lift.py](../round6/iib/lift.py) recovers $T,s,\beta$ using the rows 4–6 pivot, then verifies $E=P=Q=0$ in the original equations, the reconstructed moments, the local scalar identity and $\tau=0$. Here $P,Q$ may be used in the unsaturated local formulas of the program since all denominators are units. Required units include the opening guard and a nonzero entry of its rank vector on each factor, the affine pivot, $c,D,T,D-T,D-X,T-X$, the first coefficients of both reconstructed vectors, the four-row pivot minors used to form the opposite plane, and the determinant of the derivative pairing.

[P] The tangent calculation uses $\mathbb F_p[k]/h^2$. Holding $k$ fixed, increment each of $X,D,c$ by $h$, subtract the three old residuals and divide exactly by $h$. The three columns are the Jacobian of $E,P,Q$ in these three variables modulo $h$. Unit pivots give an invertible Jacobian. Correct all three variables by multiples of $h$ to solve the three equations modulo $h^2$. The recomputed trace is divisible by $h$ and the quotient is a unit modulo $h$. In the local parameter $k-k_0$, its first derivative along the three equations is $h'(k_0)(\tau/h)(k_0)$. Thus the four-equation Jacobian is invertible, by its Schur complement. The computation does not require that the rational trace fits be complete.

[P] Multivariate Hensel lifting now gives one simple characteristic-zero point per geometric root of $h$. These are algebraic since the lifted system over $\mathbb Q$ has full Jacobian rank. Embed all these points in one algebraic closure of the local field. Distinct residues give distinct points. The first three equations give a smooth local curve with parameter $k$, so its projection to the opening plane is nonconstant. The guards are units here. The seven forced orders in the [first-pivot argument](../first-pivot-proof.md) are exact, excluding any further admissible component projecting onto one of those factors. Thus this germ lies over the degree-612 moving component $S$, with the unique generic node and scale. On the smooth curve they each contribute one zero. The opposite test uses the nonzero trace of the operator $S$ to select an eigenvalue, distinct eigenvalues, nonzero eigenvector normalizers, the spectral differences across the ends, and both eigenline assignments. For each assignment the recurrence cubic has unit leading coefficient and its gcd with the compatibility minor is 1. Any putative further opening coordinate is integral by the cubic, and its residue would solve both equations in an extension, which the gcd forbids. Deleting this last opening test leaves the scalar-compatible assignment and the mutual moments. This proves the exclusion on the lifted layer with one prime.

## The scale-zero divisor

[P] Write $n_j=n_j(k,X)$ for the primitive six moments, $m_j(f)=B(Jf,t^j)=c^jn_j$ for $1\le j\le6$, and $n_0=\theta=m_0(f)$. Use $u=D_z f+s f$ with $z=1-cT$ and $y=1-cD$. Put $m_j(u)=c^jr_j$. Directly from the scalar equations,
$$
\begin{split}
r_0&=cT Jf(1)+(s-2)\theta+(1-cT)f_1/56,\\
r_j&=jT n_{j-1}+(s-2-j)n_j,\qquad j\ge1,\\
0&=jD r_{j-1}-(j+1)r_j-\beta n_j,\qquad 1\le j\le6 .
\end{split}
$$
Here $f_1=f'(0)$. The normalization of $n$ is immaterial. For reproduction, put $F_j=(k^{j-1}-k^2(6k^2-15k+10))/(k-1)$, $a_1=1$, $b_1=0$, $a_{j+1}=Xa_j$, $b_{j+1}=Xb_j+F_j$. Put $L n=4n_6-(9+6k)n_5+(5+15k)n_4-10kn_3$. Use $n_j=a_j Lb-b_j La$. Reconstruct $f$ by the inverse six-moment matrix and $\theta=\sum f_i/((i+1)(i+2))$.

[P] Set $c=0$ in these regular equations. Then $\theta=r_0=0$ and $(6-2s-\beta)n_1=0$. In the first case take $\beta=6-2s$. The remaining five rows are linear in $(DT,D+T,Ds,s,1)$ with coefficients
$$
 \big(j(j-1)n_{j-2},-j(j+1)n_{j-1},j n_{j-1},-(j-1)n_j,(j-1)(j+4)n_j\big),\quad j=2,\ldots,6 .
$$
For $n_1=0$ and $n_2\ne0$ take $\beta=12-3s$ and use $j=3,\ldots,6$, replacing the last two entries by $-(j-2)n_j,(j-2)(j+5)n_j$. If $(P,L_*,R,S,U)$ are the four-row cofactors, impose $PS^2-R(L_* S-UR)=0$ and either the five-row determinant or $n_1=0$. Keep both quadratic assignments when $S=R=0$. This explains how to find the small residue systems. No claim about resultant completeness enters the proof.

[P, X] The certificate checks the following data. The three modular groups use a squarefree base polynomial and coordinates in its residue algebra. The parameters are $k,k,k+D$ respectively, and in the third group $k$ satisfies $360k^6-918k^5+585k^4+66k^3-9k^2-6k+1=0$. The coordinates are in ascending powers. The two cubics are exact.

| Group | Number of branches | Order of $\tau$ | Contribution |
|---|---:|---:|---:|
| $n_1\ne0$, ordinary scaled pairing | 110 | 2 | 220 |
| $n_1=0$, $n_2\ne0$ | 80 | 2 | 160 |
| $s=0$ in the residue algebra, two choices for $D$ | 12 | 2 | 24 |
| $10k^3-7k^2+7k-1=0$ | 3 | 2 | 6 |
| $6k^3-9k^2-3k+1=0$ | 3 | 3 | 9 |
| Total | 208 | | **419** |

[P] In the modular groups verify the original six rows and the invertibility of their six-by-six Jacobian in $k,X,D,T,s,\beta$ with $c$ fixed. The derivatives of $n$ are computed by the exact five-value formula for polynomials of degree at most four in each variable. It applies by expansion of the recurrence, with the leading powers of $X$ cancelling. To avoid a quotient at $k=1$ one can use the polynomial $F_j$. The group with $n_1=0$ lifts with this equality since $6-2s-\beta=s-6$ is a unit at the residue. The other groups lift by the same Jacobian criterion. Different groups have coprime base supports, and within each the indicated parameter separates points. Distinct from the first pilot layer follows also by the unit $c$ in that layer.

[P] At each lift the ambient local curve is smooth with parameter $c$. On it the opening and pivot guards are units, as are $D,T$ and the high moment $n_6$. The punctured branch belongs to the moving component of the [first-pivot proof](../first-pivot-proof.md). Indeed a fixed shape would give finitely many nodes and scales, and a curve of admissible pivot solutions cannot lie over any of the forced divisors. The only remaining opening curve is rationally irreducible and the generic node and scale are unique. This only needs the pivot, opening, $DT$ and finite-scale conditions. No assumption that the two bridge nodes stay distinct at the limiting point is needed. Every listed point itself violates $c\ne0$.

### Computing the order in scaled coordinates

[P] Represent an opposite polynomial as $g(t)=G(t/c)$. Against a column $a=f,u$ with normalized moments $v=n,r$, respectively, the four row formulas on the $j$th monomial of $G$ are
$$
 B(g,Ja)=v_j,\quad c B(g,a)=j v_{j-1},\quad
 c^2\mathcal H(g,a)=
 \begin{cases}
 c(Ja(1)-a_1/56)&j=1,\\
 j(j-1)v_{j-2}&j\ge2,
 \end{cases}
 \qquad c\mathcal T(g,a)=j^2 v_{j-1}.
$$
The first two rows for both columns give the scaled kernel. The last two give $\widehat H,\widehat T$ on this kernel. Thus $L=c\widehat L$, $\widehat L=\widehat T\widehat H^{-1}$, and in the variable $q=t/c$,
$$
 S G=qG'+G-(\widehat L G)' +(\widehat L G)'(0)K'(cq).
$$
Consequently $\tau=c^2\det(\mathrm{tr}(\widehat L S)I-\mathrm{tr}(S)\widehat L)$. At $n_1\ne0$ in the first and third groups the scaled kernel pivot, $\det\widehat H$ and the last determinant are units at $c=0$, checked in the residue algebra.

[P] At $n_1=0$ all six coordinates vary by $O(c^2)$ since the $c$ derivative of the original system vanishes. In the coefficient of $q$ of $G$, use the rescaled basis $c^{-2}q$ instead. Write $\theta_2=-675 n_2$, $r_{02}=675(4-s)n_2$. The first row gives $[c^2]n_1=(Dr_{02}-2T\theta_2)/(6-s)$. Hence the two scaled kernel entries from the first column of this basis have finite limits $[c^2]v_1,[c^2]v_0$ and the scaled derivative-pairing entry in that column tends to zero. The $q$ coefficient of the derivative correction in $S$ tends to zero in the rescaled basis. Its $q^2$ coefficient gains $675$ times the rescaled first coordinate of $\widehat L G$ from $K'(cq)$. Higher corrections tend to zero. These are the entries checked in the second group, with the same three unit checks. The trace order is exactly two.

[P, X] The final two cubics have $X=1-k$, $D=T=1/2$, $s=7,9$ respectively, and $\beta=6-2s$. Their scaled pairing is singular. Work over each cubic algebra over $\mathbb Q$ through degree five in $c$. Solve the same six rows by Taylor correction and check every residual coefficient. Take the last four kernel columns as pivots. Let $d=\det\widehat H$ and compute the scaled matrices $d\widehat L,dS$ without dividing by $d$. The determinant formed with those two matrices equals $d^4\tau/c^2$. The orders of $d$ are 1 and 1, and those of the last determinant are 4 and 5. These are identities over the rational cubic algebras, including all the zero coefficients and the unit tests of the leading coefficients. Thus the two orders of $\tau$ are 2 and 3. This step needs exact arithmetic since a vanishing leading coefficient modulo a prime need not vanish after lifting.

## Another scale-zero group with two leading moments zero

[P, X] The projective equation for this group is
$$
 (2k-1)(3k^2-3k-1)=0.
$$
One can find these points by imposing $n_1=n_2=0$ and $n_3\ne0$. Indeed $F_1$ vanishes, $n_1=0$ gives a cubic in $X$, and row 3 gives $\beta=20-4s$. Solve rows 4–6 by the same pivot and impose this last equality. The extra certificate takes the 24 distinct solutions with $D\ne T$ in the residue computation, separated by $D+5X+95k$. Its coordinates are verified in the original equations. The leading moment tests separate this group from every other scale-zero group above.

[P] The six-row Jacobian is invertible. At $c=0$ the first two rows force $n_1=n_2=0$ on the lift because $s-7,s-8$ are units there. At positive order the unknowns first vary at order at least three. Write $a_j=[c^3]n_j$ for $j=1,2$, $\theta_3=3300 n_3$ and $r_{03}=(s-5)\theta_3$. The first two equations give
$$
 2(s-7)a_1=2T\theta_3-D r_{03},\qquad
 (s-8)a_2=-2DT\theta_3-2(Ds-3(D+T))a_1.
$$
Use $c^{-3}$ times both of the first two basis monomials of $G$. For those columns use the third-order coefficients of $v_0,v_1,v_2$ in the scaled kernel, derivative pairing and $\widehat T$. The correction from $K'$ survives only in the degree-three slot with coefficient $-3300$ multiplying the first rescaled coordinate of $\widehat L G$. The checker verifies the kernel pivot, membership, pairing and limiting trace factor. At the two centres with $T=X$ modulo the prime, the exact lifts have $k=1/2$, $8X^2-8X-1=0$, $T=X$, $s=2$, $\beta=12$ and $D=(24X-53/2)/(20X-24)$. [The exact substitution](../round9/centres.py) checks the rows and identifies both residues, so uniqueness of the lift applies. The third coefficient of $T-X$ is a unit at both. Thus its order is exactly three. The 24 smooth branches give **48** more units of the zero divisor.

## Four groups at infinite scale

[P, X] These account for **32** additional units of the characteristic-zero divisor. They are distinct from both earlier groups since $1/c$ vanishes here. In particular the quadratic with simple zeros is explained by a branch of ramification index **five** under projection to $k$.

Write $p<q$ for the two indices in $\{3,4,5,6\}$ with nonzero limiting $n_j$. In this section only, $p$ is an index. Set $u=1/c,\ d=cD,\ t=cT$. At $D=T=0$ the four high equations have diagonal coefficient $(j+1)(j+2-s)-\beta$. With $s=p+q+3,\ \beta=-(p+1)(q+1)$ this equals $(j-p)(j-q)$. Solving for the other two moments to vanish gives the following useful points. Their completeness is unnecessary.

| $p,q$ | Polynomial in $k$ | $X$ | Branches per root | Order | Contribution |
|---|---|---|---:|---:|---:|
| 3,5 | $6k^2-7k-6$ | $5k/3$ | 1 | 1 | 2 |
| 4,5 | $22k^3-23k^2-11k-13$ | $(11k-1)/7$ | 1 | 2 | 6 |
| 4,6 | $18k^2-17k-17$ | $(9k-1)/6$ | 2 | 4 | 16 |
| 3,6 | $3k-5$ | $5/2$ | 2 | 4 | 8 |

[P] Normalize the ordinary moments to $N_j=u^{q-j}n_j$. For $j>q$ introduce separate variables $N_j$ with equations $n_j=u^{j-q}N_j$. Put $\theta=N_0$, recovered from the six $N_j$ with coefficients $(54,-675,3300,-7425,7722,-3003)$. Define $M_j$ by the earlier formula for $r_j$, with $c=1$, $T=t$ and $N$ in place of $n$. These formulas are regular. At the centre only $N_q=n_q$ is nonzero among $N_1,\ldots,N_6$. Write $\theta_*$ for the central value of $\theta$. Then $M_0=(p+1)\theta_*$.

[P] Put $\rho=-(p-2)(q-2)n_2/((p+1)\theta_*)$, using central values. Let $z$ be the local series variable, and set $d=v w$, $t=v b$. For $q=5$ use $u=\rho z^2$, $v=z^3$, $w(0)=\rho^2$. For $q=6$ use $u=z$, $v=z^2$, $w(0)^2=\rho$. In both cases $b(0)=(p+1)w(0)/2$. Divide rows 1,2 in ordinary moments by $v,v^2$ respectively, use rows $3,\ldots,q$ in the original scaled moments with $D=ud,\ T=ut$, and keep the remaining rows in ordinary moments. The new rows are regular since $u^{q-2}/v^2$ is constant. Their first two central equations are
$$
 (p+1)w=2b,\qquad
 2wb\theta_*+(p-2)(q-2)(u^{q-2}/v^2)n_2=0.
$$
The checker works in the rational residue algebra, adjoining both choices of the square root for $q=6$. It inverts the full Jacobian for $k,X,w,b,s,\beta,(N_j)_{j>q}$, computes the unique formal arc through each centre, and checks all residual coefficients. The opening guard is a unit. The affine determinant on rows 4–6, the two nodes, their difference, the high moment and the two first coefficients are nonzero on each punctured arc. Thus the first-pivot reduction applies. At $q=5$ the orders of $k-k_*$ and $u$ are 5 and 2 so the parametrization is primitive. At $q=6$ the order of $u$ is 1, and $d/u^2$ separates the two branches.

[P, X] Compute the opposite kernel in ordinary moments. Use four columns with least determinant order $a$ and divide the Cramer determinants by $z^a$ before taking the quotient. Use the two remaining columns for coordinates and verify the resulting operator preserves the kernel. Let $h=\det H$ for this kernel basis. With the same adjugate calculation as above but now in ordinary moments, the numerator is $h^4\tau$. The table gives the truncation length before loss of $a$ coefficients.

| $p,q$ | Length | $a$ | Free columns, one-based | $\operatorname{ord}h$ | $\operatorname{ord}(h^4\tau)$ |
|---|---:|---:|---|---:|---:|
| 3,5 | 24 | 6 | 3,4 | 4 | 17 |
| 4,5 | 19 | 4 | 2,3 | 3 | 14 |
| 4,6 | 17 | 4 | 2,3 | 2 | 12 |
| 3,6 | 26 | 5 | 4,5 | 4 | 20 |

[P] In all four rows the available length exceeds the displayed numerator order after subtracting $a$. Testing the first nonzero coefficients for invertibility is essential in the algebras with both signs. All centres have infinite scale and so cannot give an admissible solution. The two zeros in the first row are simple on the normalized curve even though the projection is ramified.

## A second scaling at $X=0$ and $c=\infty$

[P, X] There are 12 more branches over each of $k=5/3$ and $k=3/2$. These account for another **48**. Set $(p,k_*)=(4,5/3)$ or $(5,3/2)$, and $m=9-p$. Write $n_j=X^{\min(2,j-1)}a_j$ and denote by $A_j$ the central values of $a_j$ at $(k_*,0)$. Only $A_m$ vanishes. Put
$$
 z=1/c,\quad X=z^2 w,\quad D=Xd,\quad T=Xt,\quad \epsilon=X/z.
$$
Normalize the ordinary moments to $N_j=X c^j n_j$. For $j=1,2$ this is $\epsilon^j a_j$ and for $j\ge3$ it is $z^{6-j}w^3 a_j$. The central value of $N_0$ is $H=-3003 w^3 A_6$.

[P] Use rows 4–6 in scaled variables after dividing by $X^2$. The two nonzero moments give $s=p+9,\ \beta=-7(p+1)$ and row $m$ gives $a_m=0$ at the centre with simple derivative in $k$. Row 3 divided by $X^2$ and rows 1 and 2 in ordinary moments divided by $\epsilon$ and $\epsilon^2$ yield
$$
 (12-6d)t=3(p+5)d+3(p-3)A_3/A_1,\qquad
 ((p+1)d-2t)H=-5(p-1)A_1,
$$
$$
 2dtH+2((p+6)d-3t)A_1+4(p-2)A_2=0.
$$
Substitution gives a quartic in $d$. In order $p=4,5$, the ascending coefficient lists are $(9324,10152,-25020,3240,3600)$ and $(13824,15552,-36720,5184,4752)$. The quartics are squarefree. All required divisions and leading coefficients are units, verified at one prime. Since $w^3$ is a unit this gives twelve simple solutions for each $p$, hence formal arcs by the triangular Jacobian. Both nodes and their difference are nonzero on each punctured arc. The affine pivot after removing $X^2$ in each row is nonzero at the centre by expansion in row $m$. Row $m$ also shows that $(k-k_*)/X$ has nonzero limit, by the nonzero first variation checked in the script. The curves have parameter $z$ and are distinguished by $D/X$ and $X/z^2$.

[P] Use the kernel calculation at scale $\epsilon$ with basis monomials multiplied by $X^{b_j}$, where $b_j=\max(0,j-3)-[j=m]$. In the first constraint for each column the two coordinates $p,6$ give an invertible two-by-two block since the two ratios $s-2-j$ are different. Their entries in the second constraint, the derivative pairing and the $\widehat T$ row tend to zero. Every other entry in the two first constraints is bounded because $a_m=O(X)$. Thus only indices $1,2,3,m$ enter the remaining calculation.

[P] On these indices the second constraints have entries $j V_{j-1}$, the $\widehat T$ rows have $j^2 V_{j-1}$, and the $\widehat H$ rows have $j(j-1)V_{j-2}$ with the entries for $j=1,5$ set to zero. Use the two lists
$$
 V=(H,A_1,A_2,A_3,A_4),\qquad
 W_0=(p+1)H,\quad W_j=(s-2-j)V_j+\mathbf 1_{j<4}jtV_{j-1}.
$$
For the differentiated term of $S$ keep a shift only when $b_{j+1}=b_j$. The correction from $K'$ vanishes in the four retained coordinates since $\epsilon^j/X^{b_j}$ tends to zero there. The other two coordinates remain bounded. In the quartic algebras the second-constraint pivot on 1 and 2, the derivative pairing and the scaled trace factor are units. These tests involve no choice of cube root. Hence $\tau$ has order two on each arc. This argument avoids taking long Taylor series over degree-twelve algebras.

## The indeterminate opening at $k=3/2$, $X=2$

[P, X] The two remaining branches required for the predicted multiplicity 32 at $3/2$ occur where the primitive moment formula vanishes. Retain $n_1$ as an unknown and impose $n_{j+1}=Xn_j+F_j$, together with $Ln=0$. This is the same projective moment vector wherever the opening guard is nonzero. Take the central values
$$
 (n_1,\ldots,n_6)=(13/8,3/4,0,0,9/4,81/8).
$$
Use the infinite-scale equations with $p=5,q=6$, $s=14,\ \beta=-42$ at the centre. Here $w(0)^2=4/81081$, and both choices are retained. The augmented Jacobian is invertible. The opening guard and the affine pivot both have order three, hence neither vanishes identically. The first coefficients are units. Both arcs have parameter $1/c$ and the two values of $w(0)$ separate them. The projection has ramification index three.

[P, X] In the quadratic algebra use length 32. The minor with columns 1,2,5,6 has order three. Each replacement determinant is checked to vanish through degree two. In the resulting basis $\det H$ has order six and the cleared trace numerator has order 28. Thus the trace order is $28-4\cdot 6=4$ on each of the two branches. This supplies the final **eight** for this fibre in the predicted count.

## Remaining work

[H] Conditional on the fitted multiplicity pattern, the unassigned 373 would consist of 36 over $k=\infty$, 140 at 0, 104 at 1, nine at 2, and 42 at each root of $6k^2-15k+10$. The total count proved above uses neither a factor comparison with the files nor an assertion of completeness for any of these fibres. The comparisons below test the proposed factors modulo the pilot primes. They cannot establish an upper bound in characteristic zero.

## Pilot comparison and reproduction

[X] The [standalone boundary checker](boundary.js) uses the [residue coordinates](boundary.json) and exact BigInt rational arithmetic for the Taylor computations. The modular products use integers of magnitude below $2^{53}$, including the unreduced convolution sums. Use Node.js 18 or later. The first two large residue lists are verified over 1,000,003. Each listed residue point is checked directly, so discovering the lists by elimination is unnecessary for replay. The checker rejects a perturbed node. Removing the scale restriction gives the formal solutions of the six rows with the trace vanishing to the listed orders. These give positive controls for the local systems.

[M] [compare.py](compare.py) divides row zero by the simple layer and the fixed candidate supports. At 1,000,003 the remaining degree-380 square is exactly the square of the product of the degree-110 and degree-80 supports up to scalar. At 1,000,033 the squarefree root has degree 190. There is no identification of the individual large factors across primes. The 175 other identified finite contributions, the 380 just described and the 337 remaining finite contributions account for $14721-13829=892$. The difference of 36 between the maximal base degree and the zero row is the proposed contribution at $k=\infty$. The negative control changes the constant term. A comparison against a fitted support in this paragraph concerns the residue field only.

[X] The [log](checks.log) records the boundary calculation, denominator controls with the two original archives, comparisons and independent replays. The two complete replays give the same size. Adding them would double-count evidence. The raw 39,998-fibre comparisons are [Q] from the pilot logs. They are used only for the lower bound in [degree.md](degree.md).

Run from this directory. The default target requires only Node.js and Python 3. The separate comparison needs NumPy. Replay uses the same four libraries as round five, Python 3, SymPy 1.13 or later and NumPy. Set the paths to the read-only pilot directory and a separate build directory, respectively.

~~~sh
sh run_all.sh quick
data=/tmp/rk7
sh run_all.sh compare "$data"
w=$(mktemp -d)
(cd ../.. && sh bb/round5/build.sh "$w")
sh run_all.sh replay "$w" "$data" 1000003
sh run_all.sh replay "$w" "$data" 1000033
# Optional regression check on the two inverse identities
sh run_all.sh archives /tmp/rk5
~~~

[Q, X] The regression check reads the header and enough entries of the U rows of each original archive to recover the additional denominator. It tests the common-scale routine using these exact coefficients and a synthetic modulus. It does not repeat the 600-prime workstation reconstruction. The jet report test runs the aggregator twice with recorded subprogram results and checks an unchanged input and identical output. It does not regenerate the geometry. The independent positive and negative assignment controls are in the [round-six pilot](../round6/iib/README.md). No workstation jobs are launched by these commands.
