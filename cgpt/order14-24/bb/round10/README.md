# Order 14 on 24 stages, round 10

**[P, X, Q] Ordinary IIβ / IIβ is excluded in characteristic zero.** On the normalization of the moving curve,
$$
 \deg(\tau)=3\cdot4883+108=14757.
$$
[Round seven](../round7/README.md) and [round eight](../round8/README.md) already exclude $13829+555+373=14757$ zeros counted with multiplicity. There is no room for another zero. This closes the last ordinary B–B pair under the earlier reductions. The separate gamma Gb dependency in [Section 1](../../README.md) is outside the present argument.

[P] The key is to use the principal divisor of a single rational determinant and **charge the orders of its common factors before counting poles**. The calculation needs neither a reconstruction of the characteristic pencil nor a good-reduction assertion about its degree. We also verify all 4,883 ordinary poles directly. See the [log](checks.log), [sum](count.py), [recurrence calculations](recurrence.md), and [replay instructions](#replay).

## [P, X] Pole divisor

Counts in all tables include conjugates. The rows labelled by a letter and an index refer to the complete branch records in the log. Every other order is zero.

| Centre | Branches | Pole order | Contribution |
|---|---:|---:|---:|
| Ordinary determinant zeros | 4,883 | 3 | 14,649 |
| $k=0$, zero 4, $X\to0$ | 6 | 2 | 12 |
| $k=0$, zeroX 2, $X\to5/4$ | 6 | 2 | 12 |
| $k=0$, z3 1, $X\to-11/9$ | 2 | 2 | 4 |
| $k=\infty$, inf 1, $v(X)=-2$, $v(k)=-3$ | 1 | 6 | 6 |
| $k=\infty$, inf 7, $X/k\to3/2$ | 2 | 2 | 4 |
| $X=0$, z 1, quartic below | 8 | 2 | 16 |
| $1/c=0$, degree 9, $v(T)=1$ | 9 | 2 | 18 |
| $1/c=0$, degree 18, $v(T)=6$ | 18 | 2 | 36 |

[X] The quartic is $4050k^4-17583k^3+27814k^2-18325k+3850$. The two last base polynomials are the first rows of [cn.dat](cn.dat) and [ct.dat](ct.dat). In particular **no place over either root of $6k^2-15k+10$ is a pole**, including the finite-scale sheets. The proof does not assign exponents by following nearby numerical sheets.

## [P, Q] Curve and conventions

Use the [first-pivot proof](../first-pivot-proof.md) and the exact [round-eight curve](../round8/README.md) $C(k,X)$ of degrees $420,324$ respectively. Sum over the geometric normalization, including all components after scalar extension. The generic coordinate functions $D,c$ are rational there. Only uniqueness as a set is needed. For instance, two distinct common scales at one generic node give Sylvester corank at least two, hence resultant order at least two, and distinct common nodes also contribute separately. The simple moving factor and the earlier rational recovery suffice. No inference about the multiplicity of a single common root of just one polynomial is needed.

Write $E=\sum_{i=0}^3 E_i D^i$ for the primitive node cubic, $u$ for the degree-two cofactor denominator of $T,s,\beta$, $n_1,\ldots,n_6$ for the primitive moments, and
$$
 \delta=k(6X^2-15X+10)-4X^3+9X^2-5X .
$$
These are precisely the round-eight input polynomials. For clarity, using $A=(54,-675,3300,-7425,7722,-3003)$, the six scalar equations used for lifts are
$$
 n_0=\sum_{i=1}^6 A_i c^i n_i,\quad
 r_j=jT n_{j-1}+(s-2-j)n_j,\quad r_0=\sum_{i=1}^6 A_i c^i r_i,
 \qquad jD r_{j-1}-(j+1)r_j-\beta n_j=0
$$
for $j=1,\ldots,6$. The first formula for $r_j$ applies for positive indices. In particular $r_0$ is computed after the substitution for $n_0$. The degree-six leading coefficient in row 2 is $2DT A_6n_6$.

[P, Q] We repeatedly construct a nonconstant curve germ of these six equations. It suffices that $k(k-1)X\delta DTc$ be nonzero on the punctured germ, and the opening $(k,X)$ vary. Indeed the rank and [later-pivot elimination](../README.md#finiteness-when-the-first-affine-pivot-vanishes) rule out a curve with $u$ identically zero. The guards in that elimination come from the opening row content and the pure factor. For the primitive $n$ the opening minor gcd is $k^5X^2(k-1)$, checked in [identities.py](identities.py). The original moments differ by the common opening factors supported at $k=0,1$. The rank-loss exceptions at q and j are fixed openings only. The first-pivot argument now puts the germ on $C$. In particular the forced node and cofactor factors cannot absorb another generic solution with nonzero $DTu$, and the divided-column test covers the leading-moment factor. This use of the previous elimination concerns the six scalar equations alone. The additional reflected-plane and opening tests are not assumed on a germ.

[P] The same argument gives the usual coverage of admissible points on the ordinary chart, as in [round four](../../round4.md). The equations on a nonzero pivot define a positive-dimensional germ through any candidate, and exceptional openings and later pivots are covered by the earlier exclusions. The rational trace agrees with its regular evaluation at any admissible lift, because the physical pairing and rank minors there are units. The simple zeros already removed by round seven fail the opposite assignment tests. The other removed zeros fail the scale condition.

## [P] Counting with a principal divisor

Use precisely the **unscaled** round-nine representatives
$$
 U_j=c^{j-1}n_j,\qquad M_j=j cT U_{j-1}-j U_j,\qquad
 U_0=A\cdot U,\quad M_0=A\cdot M,\qquad
 h=\det[U,M,\ell U,\ell M,HU,HM].
$$
The brackets stack rows indexed by $1,\ldots,6$. Put $\ell V_j=jV_{j-1}$, $H=\ell^2$, $J=\operatorname{diag}(1,\ldots,6)$ and $P=J\ell$. In particular $(HV)_1=\sum G_j V_j$, with $G_j=54 A_j+(j+1)A_{j+1}$ and $A_7=0$. The first four rows are denoted by $K$. The last two on its kernel give the derivative pairing. Replacing $M$ by $M+(s-2)U$ leaves $h$ unchanged. Generic nonvanishing follows from the earlier pairing checks, or the ordinary pole test below.

For each place put $p_\tau=\max(0,-v(\tau))$. In the last two columns of the [sum](count.py) an entry $(b,p)$ means the inequality
$$
             3v(h)-p_\tau\ \ge\ 3b-p.                     \tag{1}
$$
An entry with $p=0$ may at first express only this inequality. A direct calculation of $v(h)$ and $p_\tau$ also gives such an entry. Since $\sum v(h)=0$, the sum gives $\deg\tau\le\sum p-3\sum b$. In particular a zero of $h$ need not cost three poles.

[P] Here are the local rules from [round nine](../round9/README.md). With $m=\min_j v(U_j)$ and $w=cT$, one can take $b=6m-\max(0,-v(w))$. Indeed scale both vectors to make the first primitive. If $w$ has a pole, use $M-w\ell U$ and $\ell M/w$ among the constraints, and multiply the first restricted column by $w$ and the second by $1/w$ in both pairings. The round-nine identities give regular representatives. On a primitive kernel the [adjugate estimate](../round6/README.md) costs at most three times the restricted derivative determinant order. A nonprimitive constraint minor can only increase the stacked order.

If $w,s$ are regular and $cD$ has a pole, one can add $2(-v(cD))$ to $6m$ by the second transformation in round nine. If $m\ge0$, $w$ is regular and $M$ is proportional to $U$ modulo the $l$th parameter power, take $b=3l$ by subtracting that multiple and dividing the second vector. A separate two-order saving used for poles of $s$ is proved in [recurrence.md](recurrence.md). No two savings are superimposed without a simultaneous basis change.

## [P, X] Exhausting the possible denominators

The last section of [checks.log](checks.log) prints the actual additions, one per Newton group or indicated family. The first eight columns are orders or lower bounds for $X,E_3,n_6,D,u,T,c,\delta$, in that order. A zero can simply mean that a regular function is given no credit. Read these columns successively.

1. The degree of $k$ is 324. The direct Newton groups over infinity have total ramification 87. The two simple charts below add $185+52$, so all points at infinity are present. The poles of $X$ have degree $6+80+282+52=420$, its full degree. Its listed zeros also sum to 420.
2. Now $E_3,n_6,\delta$ are regular elsewhere. All their possible poles are at the accounted poles of $k,X$. The listed lower orders sum to zero separately for $E_3,n_6$. Thus every lower bound is attained and all their remaining orders are zero.
3. The equation $E(D)=0$ makes $D$ integral away from the accounted places because its leading coefficient is a unit. The listed orders of $D$ sum to zero. Next $u$ is a polynomial in $k,X,D$, and its orders sum to zero as well. Therefore $T,s,\beta$ are regular away from the list. Applying the same sum to $T$ accounts for every zero and pole.
4. Away from these places, the leading coefficient of row 2 is a unit. Consequently $c$ is integral. Its listed orders sum to zero. The only other special places needed are zeros of $\delta$.
5. The known orders of $\delta$ sum to $-264$. Every possible pole is included and its orders on the listed branches are exact. At other zeros, $u,DTcXn_6$ are units. The polynomial identities modulo $\delta$ give $n_j\equiv X^{j-1}n_1$, $T\equiv X$, $s\equiv2$, $\beta\equiv0$ (the last from a high row). Row 2 then gives $n_0\equiv n_1/X$. Thus $M\equiv0$ modulo $\delta$ including slot 1. The remaining 264 orders supply $3\cdot264$ determinant units without needing simplicity or any factorization of this support.

[P] This proves that the ordinary rule $b=p=0$ applies at every place outside the count. The resulting totals are $\sum b=-4883$, $\sum p=108$. Hence
$$
 \deg\tau\le 108-3(-4883)=14757 .
$$

## [X, P] Branch certificates

All modular certificates below use the fixed prime $1000003$. A unit check means invertibility over the full finite reduced algebra. The algebra is defined by a squarefree polynomial, with ascending coefficients. Simple initial systems lift by Hensel's lemma first to characteristic zero, then in the formal parameter. Distinct residues separate the geometric lifts in a fixed algebraic closure of the local field. Discovery of the residues used modular interpolation. **No fitted norm, point count over a finite field, or assumed completeness of a modular factorization enters (1).**

### Newton groups and the origin

[X] [cases](cases) lists chart, precision and inclusive branch indices. [generate.py](generate.py) and [upgrade.py](upgrade.py) specialize the [round-eight arithmetic](../round8/README.md) for [all.cpp](all.cpp). The log gives chart, index, absolute residue degree, ramification over the base and successive edge data. The string after “vals” gives the orders of $X,E_3,n_6,D,u,T,c,s,\beta,\delta$. A displayed order of an auxiliary $s$ or $\beta$ can be only a lower bound when the jet is zero. The determinant order is the sum of the four elimination pivot orders and the restricted pairing determinant order, **minus $6v(c)$** because the direct calculation uses $c^j n_j$. The numerator order minus four times the pairing order gives $v(\tau)$, or a lower bound if the numerator jet is zero. An unknown numerator is accepted only with nonnegative lower bound. For q 1 the code checks proportionality through order one instead, which suffices for $b=3$.

[P, X] Each used Newton edge of weight $m_0$ with substitution orders $e,n$ in a table of $R$ rows known modulo $t^S$ now has the explicit test $eS+\min(0,n(R-1))>m_0$ before reading its coefficients. The vertex entries are visible and all omitted terms are strictly higher. Subsequent transformations reduce the available precision as in round eight. The Newton groups alone give the row
$$
 (130,163,696,283,547,462,-135,251;\ 168,54).
$$

[P, Q] The omitted group over the degree-16 origin factor is exactly the 32 branches of [round eight](../round8/origin.py), also checked in FINDINGS 237. There $v(k)=v(X)=v(D)=v(T)=3$, $v(c)=-2$, $v(\delta)=3$. The weighted monomials give $v(E_3)\ge9$, $v(n_6)\ge15$, $v(u)\ge12$. The orders of $U_j$ are bounded below by $(6,7,8,9,7,5)$. The same bounds apply to $M$ since $v(cT)=1$. The $\ell,H$ rows have the same column bounds less one and two, respectively, including slots 1 and 2. Thus $v(h)\ge42-6=36$. The trace has order two by the origin calculation.

### Transverse centres

[X] [centres.json](centres.json) is checked by [lifts.py](lifts.py), [generic.py](generic.py) and [checkhigh.py](checkhigh.py). For the first five entries below adjoin the boundary equation to the six scalar equations. The full Jacobian is invertible and the derivative of $k$ with respect to the boundary parameter is a unit. The supplied coordinates are checked by substitution. The inverse charts use $1/D,\beta/D$ or $1/T,s/T,\beta/T$ and multiply the equations by the inverse node.

| Key | Boundary | Points | Determinant units $b$ per point |
|---|---|---:|---:|
| ed | $E_3=0$ | 1,462 | 0 |
| uc | $u=0$ | 1,226 | 0 |
| ns | $n_6=0$ | 423 | 0 |
| di | $1/D=0$ | 418 | 2 |
| ti | $1/T=0$ | 1,032 | −1 |
| dz | $D=0$ | $21\cdot6$ | 0 |
| tz | $T=0$ | $52\cdot6$ | 0 |

[P] At di the reversed cubic forces $v(E_3)\ge1$ and $v(u)\ge-2$. At ti the cofactor equation forces $v(u)\ge1$. At dz and tz, row 2 loses its scale term. Check rows 2–6 and the boundary equation first. Their six-variable Jacobian is invertible, and row 1 is a degree-six polynomial with nonzero extreme coefficients and invertible discriminant. The dependence of row 2 on the scale has zero derivative here. These give simple germs with the vanishing node as parameter. The opening varies since $E_3,u$ are units and fixed opening would fix both nodes.

### Normalized moment charts

[P, X] The following table uses local parameter $t$. The six unknowns are $y$, the two node coordinates, the two affine parameters and $c$. Divide all six moments by $t^m$ before forming the equations. The six-by-six Jacobian in these variables is a unit at every listed centre. Both $T,c$ are units. In the infinite-$D$ subgroups use the same inverse chart as di.

| Keys | $k$ | $X$ | Points | $m$ | $v(E_3)$ | Lower bound for $v(u)$ at finite $D$ |
|---|---|---|---:|---:|---:|---:|
| af | $5/6+t$ | $3t/5+t^2y$ | 54 | 2 | 2 | 1 |
| onef | $1+t$ | $-t+t^2y$ | 54 | 2 | 2 | 1 |
| bXf | $3/2+t$ | $2+ty$ | 126 | 1 | 3 | 3 |
| r0f,r1f | $k_*+t$ | $5-3k_*+ty$ | $132+132$ | 1 | 3 | 3 |
| xxf,xxi | $y$ | $1/t$ | $212+70$ | −4 | −6 | −7 |
| kif | $1/t$ | $y$ | 185 | −4 | −9 | −7 |
| kxf,kxi | $1/t$ | $y/t$ | $35+17$ | −7 | −12 | −11 |

Here $9k_*^2-23k_*+15=0$ gives two simple residues. The suffix i denotes $D$ infinite. In both inverse groups the minimum cubic weight is one less than the order of $E_3$ and the scaled $E_2$ is a unit. The homogenized cubic therefore forces $v(1/D)=1$. This identity holds also before proving $1/D$ nonzero, by taking the determinant of the four high rows, multiplying them by $1/D$ and rescaling the $\beta$ unknown. The homogeneous affine column for $\beta/D$ removes one of the four powers, leaving the reversed cubic. The removed opening content is nonzero on the punctured chart. Lower the $u$ bound by two in these 87 cases, and add two to $b=6m$. The leading $\delta$ coefficients are units at orders $0,0,1,1,-3,-1,-3$, respectively. All lower terms needed for the substitutions vanish over the rationals by identities.py.

### Three recurrences and disjointness

[P, X] The [recurrence note](recurrence.md) proves the seven remaining groups at unit scale with exceptional high equations. Their construction supplies the local parameters, the determinant savings and the cofactor orders. For q the separate Newton groups have either positive scale order, order-one base variation at unit scale, or $v(u)=2$ with bounded $s$ at ramification two. The new q families have ramification two and either $D$ away from $k_*$ with $u$ a unit or $s$ a pole. In j and on the pure support, the separated node, bounded meeting nodes, and pole of $s$ likewise distinguish the charts.

[X] [separation.py](separation.py) verifies squarefreeness and pairwise disjointness of 32 projected supports, counting the two charts over each shared base only once where appropriate. Within common fibres the leading coordinates, pole orders or ramification separate the listed families. In particular the simple chart over $(3/2,2)$ differs from the ramified bX group, the simple slopes at infinity avoid $3/2$, and the finite limits there avoid 1. The pure recurrence charts have $\delta=0$, $Xn_6E_3$ a unit, nodes and scale units, and either $u=0$ or $s$ a pole. They cannot coincide with the other groups by their guards and coordinates. Remaining pure orders are assigned only after subtracting all listed orders. All centres of the old finite scale-zero sets have $\delta$ a unit.

### Scale boundaries

[P, X, Q] The 122, 80 and 24 branches in the [round-nine table](../round9/README.md) contribute lower bounds $9,11,15$ to the **raw** order of $h$ by adding back $6m$. The other six cubic branches of round seven contribute at least ten each. Indeed scale column $j$ by $c^{1-j}$, both $\ell$ rows by $c$ and both $H$ rows by $c^2$. The resulting determinant is $c^{-9}h$ with integral entries. The scaled restricted pairing has order one by the round-seven calculation. All those trace orders are positive.

[X] There are three more branches at zero scale. They have $6k^3-9k^2+k+1=0$, $X=1-k$, $D=T=1/2$, $s=11$, $\beta=-24$. The exact Taylor calculation [arcs.cpp](arcs.cpp) uses $c$ as parameter. The projected cubic shares its support with the 24 two-leading-moment zeros of round seven, which have $D\ne T$ at the centre. Here $E_3,u,n_6$ are units, so the varying scale forces varying opening. The Jacobian is invertible, $v(h)=18$ and $v(\tau)=0$.

[P, X] At the two remaining pole supports of $c$ take $v=1/c$, $T=v^l a$, and $q=5$ for $l=1,5$ or $q=6$ for $l=6$. When $q=5$ add $n_6=v\eta$ as an equation and replace $n_6$ accordingly. Use $U_j^*=v^{q-j}n_j$ and $V^*=M^*+(s-2)U^*$, with $M^*$ defined from $U^*$ by the same formula as $M$. This scales both vectors by $v^{q-1}$. The first two equations become
$$
 D V_0^*-2T U_0^*+v^q(6-2s-\beta)n_1=0,
\qquad
 2DaU_0^*+v^{q-l}\big(2(Ds-3(D+T))n_1+(12-3s-\beta)n_2\big)=0.
$$
Use rows 3–6 unchanged. The data files give the polynomial of $k$ and $k,X,D,s,\beta$ in its quotient algebra. Each line stores the length and ascending rational numerator-denominator pairs. For $l=1$, $\eta=-A_5n_5/A_6$ initially. For $l=5$ it starts at zero. The remaining equation linear in the initial $a$ is solved directly. The checker verifies all initial equations, inverts the Jacobian, solves coefficient by coefficient and rechecks the residuals. The positive order of $T$ and unit $E_3,u$ rule out constant opening. Subtract $6(q-1)$ from the scaled determinant order.

| $l$ | Number | $v(n_6)$ | $v(h)$ | $v(\tau)$ |
|---:|---:|---:|---:|---:|
| 1 | 9 | 1 | −15 | −2 |
| 5 | 9 | 2 | −18 | 0 |
| 6 | 18 | 0 | −21 | −2 |

## [X, P] Exact ordinary poles and sharpness

[main.json](main.json) contains a squarefree polynomial of degree 4,883 and residues for $X,D,c$ in ascending order. [main.py](main.py) recovers the other coordinates by the unit cofactor. In the whole algebra it verifies the scalar rows and solves the tangent equations with $dk=1$ using the invertible six-variable Jacobian. Eliminate the first four columns of $K$ using unit pivots. Write $d_H$ for the derivative determinant in this basis. Its value is zero and its derivative a unit. Thus the seven-equation system including $d_H=0$ has invertible Jacobian and each residue lifts to a simple pairing zero in characteristic zero.

[P, X] In the notation of round eight the cleared numerator $N=d_H^4\tau$ vanishes there by the adjugate identity (equivalently the local pole bound). The tangent computation verifies $N'$ a unit. Hence each lifted pole has order exactly three. These places are disjoint from all exceptional poles by the projected-support check. Along with the directly computed 108 orders this attains the upper bound, proving every unlisted place is regular. In particular this also settles the points where only the inequality (1) was used. Equality in the sum forces equality in each local inequality. Thus, writing $B_*$ for the divisor of the listed $b$ values, the adjusted determinant divisor
$$
            (h)-B_*=\sum_{i=1}^{4883} P_i
$$
is reduced of degree 4,883, supported on exactly those ordinary places. The raw rational function $h$ has degree 18,552 by summing its negative orders (the 87 corrections decrease existing poles). The pole calculation is independent of the lower count of excluded zeros.

## [P, X] Independent upper bound 72 for Iβ and IIα

[degree72.py](degree72.py) builds the high tuple, cofactor, low moments and two primitive scale polynomials from the recurrences using SymPy. [degree72.cpp](degree72.cpp) computes the univariate fixed content by integer specialization and FLINT interpolation. It does not use the earlier mixed factorization. The degrees in $(a,D,c)$ are bounded by $(13,6,6)$ and $(18,9,7)$. Thus the $D$-resultant has degrees at most $225$ in $a$ and $96$ in $c$. Evaluate at 97 distinct integer scales. At each scale interpolate the exact resultant at 226 distinct integer arguments of full node degree. The maximal degree in $a$ is 219 and the gcd of the 97 polynomials has degree 147 in each state. Invertibility of the scale Vandermonde matrix gives these same values for the degree and coefficient content of the bivariate resultant. The primitive part has degree 72 in $a$.

[P] On the previously proved irreducible moving source, $a$ is nonconstant and $c$ is rational in $(a,D)$. If $c$ is nonconstant, a generic scale avoids every exceptional source point, including points over the fixed content. Each distinct $D$ above one $a$ contributes at least one to the Sylvester corank at that $a$, hence at least that many resultant orders in total. Distinct points of a generic scale fibre have distinct $(a,D)$ because the normalization is one-to-one off a finite set. Thus $\deg c\le72$ without a birationality test for $(a,c)$ or a modular point count.

## Replay

[X] Use the two exact input files from the [round-eight build](../round8/run_all.sh). Their SHA-256 digests are enforced. The following targets use a new absolute work directory as first argument and the round-eight directory containing curveq and iib as second argument. Run in this folder.

~~~sh
sh run_all.sh "$work" "$round8" small
sh run_all.sh "$work" "$round8" arcs
sh run_all.sh "$work" "$round8" newton
sh run_all.sh "$work" "$round8" total
~~~

[X] The default is small. The four commands together are also available as the separate all target. The 34 independent Newton checks took about 216 CPU seconds total, the largest about 47 seconds here. Allow several minutes for the complete serial run, with 1 GB per process as a working budget. There is no workstation reconstruction. The log combines the verified components. The small target includes a perturbed-coordinate rejection. The newton target depends on the factor order of the stated FLINT version. The branch paths in the log identify the choices. All arithmetic is deterministic, single-threaded, and uses no msolve calls or random seeds. Keep assertions enabled. Tested with Apple Clang 16, C++17, FLINT 3.6.0, Python 3.13.9, SymPy 1.14.0 and NumPy 2.3.4.

[Q] Earlier inputs are the generic coverage, plane and pairing arguments cited above and the excluded-zero proofs of rounds seven and eight. The new checks do not rerun the 13,829-point opposite-assignment tests. See FINDINGS 235–237 for the team's separate checks of P4, B–B inputs, and round eight.

