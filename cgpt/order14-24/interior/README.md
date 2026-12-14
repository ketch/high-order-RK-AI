# Finite systems for the two interior A–A branches

**[P, X] Branch 2 is excluded over characteristic zero, including its last regular/regular pair.** All three assignments in branch 3 are now excluded by the [round-four result](../round4.md). Both degree-250 pencil sections were already excluded here. The single-prefix bounds are 11,385 central pairs and 1,535 with a specified common-quartic end. [Final A1 certificate and A2 bounds](last_pair/README.md).

**[P, X] The preliminary one-end exclusions cover 19 of 20 charts in each branch.** Both ends of a pair surviving those tests must be ordinary II-beta F2. The last regular component in branch 2 is excluded by the subsequent opposite-end test. In branch 3 these preliminary tests retain the regular and common-quartic components. The isolated pencil bases are settled in both branches. In A2 the central pairs lie on at most one further curve of degree 40 over the physical node. The updated single-prefix bounds are 11,385 pairs and 1,535 with a specified common-quartic end. [Proofs and chart status](end_checks/README.md) · [Residual equations](end_checks/remaining.json).

**[P, X, Q] Both branches have finitely many candidates over an algebraic closure of $\mathbb Q$.** Each uses 20 one-end systems, comprising ten opening charts and two flags. The largest ordinary opening curve that requires a scale test has bidegree (48,29). A one-end system uses four scalars in branch 2 and five in branch 3. Once an end is known, the opposite quintic is unique up to scale in branch 2, and unique for each choice of the common node in branch 3. Alternatively one can intersect pairs of the finite systems, at most 210 unordered chart pairs per branch. This is finiteness of the listed **necessary** systems on their stated open sets. The [last A1 pair](last_pair/README.md) and [all A2 assignments](../round4.md) have since been excluded on the stated hypotheses.

| Branch | Variables at one end | Machine-readable equations | Extra nonzero quantities |
|---|---|---|---|
| 2. A1, neither endpoint | Opening parameters $a,b$, pencil parameter $\lambda$, physical opening scale $c$ | [Opening charts](openings.json), [A1 circuits](branch2.json) | At the join, $\Delta,\pi,\Delta-\sigma+\pi,\sigma^2-4\Delta\pi$ |
| 3. A2, independent central columns, rank six | $a,b,\lambda,c$ and physical common node $w$. The other end uses $1-w$ | [Opening charts](openings.json), [A2 circuits](branch3.json) | $w(1-w)$, a nonzero four-column minor, and at the join $B(Jf,g)$ |

[P] Common open conditions are the state factor and cofactor content in the chosen chart, a nonzero component of the quartic line, $c f_1 f_5\ne0$, and at least one nonzero six-column minor. All constants are rational. No component of a row, subdiagonal coupling, or difference of two opening nodes is implicitly inverted. The chartwise contents actually used are recorded in `openings.json`. The individual elimination pivots below are local choices with their complements treated separately.

## Branch 2. A1 without an endpoint

[P] Write $t$ for normalized local time and $x=ct$ for physical local time. For a normalized quintic $f$ form the seven coefficient rows (powers 1 through 7) of the six polynomials
$$
 Q(f)=[f,tf,t^2 f,Jf,tJf,J^2f],\qquad Jv(t)=\int_0^t v(s)\,ds.
$$
Let $M_j$ be the signed maximal minor deleting coefficient row $j$, with sign $(-1)^{j-1}$. The tail $T_7(11)$ has dimension six. These six columns belong to it and their rank is six, so they span its polynomial image. It contains the end polynomial $K$. Thus the physical scale satisfies
$$
 \Phi(c)=\sum_{j=1}^7 K_j M_j c^{j-1}=0,\qquad
 (K_1,\ldots,K_7)=(1,-27,225,-825,1485,-1287,429).
$$
All $K_j$ are nonzero over characteristic zero. Consequently every admissible shape has a **nonzero polynomial** $\Phi$ of degree at most six, even when a chosen maximal minor vanishes. The rank condition and the scale equation in both JSON files use all seven minors.

[P, X] In physical units $\psi_j=M_j c^{j-1}$ annihilates the physical space $Q$. Its first six entries are not all zero by $\Phi=0$ and $K_7\ne0$. There is a unique $u\in V_6=xP_5$ with $B(x^j,u)=\psi_j$ for $j=1,\ldots,6$, where $B(x^i,x'^j)=i!j!/(i+j+1)!$. The seventh equality follows because both functionals kill $K$. The first row of the inverse six-by-six pairing matrix is
$$
 (-336,7560,-50400,138600,-166320,72072)
   =\bigl(-56(7-j)K_j\bigr)_{j=1}^6.
$$
Hence $u_1=-56(6\Phi-c\Phi')$. The line $T'_6(13)$ has disjoint physical support from $T_7(11)$. The reflected $Jg$ is on this line because the central edge vanishes. It is nonzero and has zero linear coefficient. Therefore **$\Phi(c)=\Phi'(c)=0$**, and the partner quintic is proportional to the derivative of $u$ in reflected local time. This involves no division by a central moment.

[P] For joining two candidates, use their physical quintics $f,g$ and set $m_j=B(x^jf,g)$, $0\le j\le3$. Define
$$
 \Delta=m_0m_2-m_1^2,\qquad
 \sigma=m_0m_3-m_1m_2,\qquad
 \pi=m_1m_3-m_2^2 .
$$
The two nodes are the roots of $D(x)=\Delta x^2-\sigma x+\pi$. The two nonzero central masses and the distinct nodes give $\Delta\ne0$, even if $m_0=0$. The other three nonvanishings in the table say exactly that the roots are distinct and avoid 0 and 1. The join requires the six moments $B(x^aJ^d f,g)=0$ for $1\le d\le3,\ 0\le a\le3-d$. Indeed a positive integration word kills the central block. It also requires
$$
 K\in\langle Df,Jf,xJf,J^2f\rangle
$$
on each side, using $D(1-x')$ on the right. The four columns span the four-dimensional tail through cut 13 by the rank argument of the parent note, Section 6. The minors in the export involve no root extraction.

## Branch 3. A2 with independent central columns

[P] The calculation of $\Phi$ and $u$ still applies. Now a generator of the opposite line is $(x'-(1-w))g$. It vanishes through the two central stages by equality of their nodes. For fixed $f,c,w$, polynomial division of $u$ by this **monic** linear factor recovers the only possible partner up to scalar. A nonzero remainder excludes it.

[P] In normalized units let $W=w/c$. When $\Phi=0$ there are unique coefficients $E_i$ with
$$
 K(ct)/c=(E_0+E_1t+E_2t^2)f+(E_3+E_4t)Jf+E_5J^2f.
$$
The central four columns are $(t-W)f,t(t-W)f,(t-W)Jf,J^2f$, up to independent nonzero factors. Their independence and the four-dimensional tail imply that they span $K(ct)/c$. Equivalently
$$
 E_0+E_1W+E_2 W^2=0,\qquad E_3+E_4 W=0.
$$
The constant term of the first equation is $E_0=1/f_1\ne0$. Thus there are **at most two possible common nodes per scale**, including $E_3=E_4=0$. A necessary equation, with no division by $E_4$, is
$$
 H(c)=E_0E_4^2-E_1E_3E_4+E_2E_3^2=0.
$$
For the finiteness certificates interpolate the six $E_i(c)$ using any invertible six-row restriction of $Q$ on the vector $(K_j c^{j-1})_j$. At roots of $\Phi$ these are the required coefficients. The exported system is stronger than the single eliminant $H$. It uses all five-column minors for inclusion of $K(ct)/c$ and the open four-column rank test, with $ct-w$ in place of $t-W$. Thus it also tests the roots when $E_4=0$.

[P] Put $L=x-w$ in physical coordinates. The join pairs each of
$$
 Lf,\ Lxf,\ LJf,\ Lx^2f,\ LxJf,\ J^2f,\ xJ^2f,\ J^3f
$$
to zero with $g$. Each operator vanishes on the two-stage block, since $C=wI$ there and its strictly triangular $A$ has square zero. The remaining coupling moment $B(Jf,g)$ is the product of the two nonzero pivot entries and the nonzero central coupling. No division by a weight is used.

## The opening equations common to the branches

[Q] Inputs used here are listed explicitly.

- The parent [README](../README.md), Section 1, gives the tight cut dimensions, exhaustions, the polynomial pairing and the end line of $K$. Its Section 11 lists the underlying lemmas in `writeup/proof/short_proofs.tex`, the zeroth dimension penalty in `realization/order12/NOTES.md`, Section 2, and the forced-state exclusions in `realization/one_more/order14_proof5/NOTES.md`, Sections 2–8 with their stated dependencies.
- `realization/checks/order16_end/CHECK.md`, Section 3, and `realization/one_more/order14_proof/NOTES.md`, Section 4 (“Levels”), give the four opening states, pivot and faithfulness statements, and the stage-seven and stage-nine row identities. The missing alpha subcase is excluded in `realization/one_more/order14_proof5/NOTES.md`, Section 3.
- Parent Sections 5–7 give the central-edge split, the four columns at the cut, nonvanishing of the central masses or coupling, degree five, the rank-six hypothesis after the earlier exclusions, and the two necessary prefix flags. No enumeration of half-tableaux over finite fields enters the finiteness proof.

[P] Work at one end throughout, with $c=c_4\ne0$. Let $V=U_5(9)\subset tP_4$. Its dimension is two. Put
$$
 q_4=t^2(t-1)^2\quad(\mathrm I),\qquad
 q_4=t(t-1)(t-1/2)(t-k)\quad(\mathrm{II}).
$$
At stage seven the moments on $t^j$ are $F_j=j+d[j=1]$ with $d\ne0$ in I, or $F_j=k^j-k^3(6k^2-15k+10)$ with $k\ne0,1$ in II. In alpha, normalize the nonzero integration coefficient of the stage-nine row to one, write $N_1=b$, $N_{j+1}=(j+1)F_j$, and take three rows $(F_j),(jF_j),(N_j)$, for $1\le j\le5$. Their common kernel is $V$ by the quoted stage-nine identities. Here $a=d$ or $a=k$ respectively. A distinguished vector is $h=Jq_4$.

[P] In beta take $(a,b)=(x,d)$ in I, $(a,b)=(k,x)$ in II, where $x=c_9/c$. Generate six moments of each of two rows by
$$
 A_1=1,\quad P_1=0,\quad A_{j+1}=xA_j,\quad P_{j+1}=xP_j+F_j .
$$
Then $N=uA+vP$ with $[u:v]\in\mathbb P^1$ and $ue+vp=0$, where $e=A(J^2q_4),\ p=P(J^2q_4)$. This follows by applying the stage-nine difference identity to monomials; the coefficient $v$ may vanish. Use the three rows $F,N,NJ$ on $V_5$, with $(NJ)_j=N_{j+1}/(j+1)$. Indeed $N$ ends at 9, $NJ$ is represented by its row times the tableau matrix ending at 8, and $F$ ends at 7. When the stage-eight coefficient of that product vanishes the end is assigned to alpha. In genuine beta the three rows are independent by faithfulness and different last pivots. Their common kernel is $V$. Here $h=(t-x)q_4$.

[X] Off $e=p=0$ take $[u:v]=[p:-e]$. On the exceptional locus, take the resultant of $e,p$ in the second parameter, factor it over $\mathbb Q$, and compute their specialized gcd over each first-coordinate number field. This includes common roots where a leading coefficient vanished. After the opening nonzero conditions there is no I-beta exceptional point. The full II-beta list of $(k,x)$ is
$$
 (3/2,2),\quad(5/6,0),\quad (k,5-3k),\qquad 9k^2-23k+15=0
$$
where the quadratic condition applies only to the last pair. At each, $a=k$ and the new variable $b$ parametrizes either $[u:v]=[b:1]$ or $[1:b]$. Both charts, including their overlap, are exported. The ordinary charts have indices 0–3, and the exceptional charts 4–9; each entry names its condition. In the ordinary beta chart the cofactor-rank open condition below already removes $e=p=0$, since the raw row $N$ then vanishes.

[P, X] Take signed three-row minors of the first four coefficient columns of the state matrix to obtain a quartic-or-lower vector. Those columns have rank three on every true end. Indeed a nonzero row combination vanishing there would be supported only in coordinate five, whereas it kills $h$ and $h_5\ne0$. Write the raw cofactor vector as $r q$ where $r$ is its polynomial gcd. Require $r\ne0$ and $q\ne0$, using a disjunction for the latter. The two vectors $h,q$ span $V$. In each chart the program verifies by exact substitution that the three rows kill both vectors (modulo the defining polynomial for exceptional charts). Normalize the actual quintic to $f=h+\lambda q$ using its nonzero degree-five coefficient. Thus a pure $q$, a zero row, and arbitrary zero coordinates of a nonzero row have been distinguished without dividing by one chosen moment.

[P] Write $S_f=\langle f,tf,Jf\rangle$. In the F4 flag, $JV\subset S_f$. In each such inclusion the coefficient of the bare $f$ is zero, since $f_1\ne0$. Differentiating gives $V\subset\langle f,tf'\rangle$; equality follows by dimension. Require the three-by-three minors of $[h,q,tf']$ to vanish. In F2 there exists $G$ with $(t-G)V\subset S_f$. In particular $(t-G)q\in S_f$. If the coefficient of $Jf$ is nonzero, then $Jf\in\langle h,q,th,tq\rangle$. If it is zero, the four columns $f,q,tf,tq$ are already dependent. In both cases require the five-by-five minors of $[h,q,th,tq,Jf]$ to vanish. This keeps every $G$, including zero and coincident nodes. These flag equations have the form $A_i+\lambda B_i=0$.

[P] For both flags, strict triangularity sends the tail of $q$ at cut 9 into cut 11 after two integrations. Therefore
$$
 D(\lambda)=\det[Q(h+\lambda q),J^2q]=0.
$$
Its degree is at most five: subtract $\lambda J^2 q$ from the column $J^2f$. This degree bound is used even when leading coefficients vanish.

## Why each one-end system is finite

[P] It suffices to rule out curves over the algebraic closure in the locally closed solution set. A single shape has at most six scales, and in A2 at most two nodes per scale. A family must therefore project to infinitely many base parameters $(a,b)$ or contain infinitely many $\lambda$ over one base point. The following checks address both possibilities. The files retain the original equations at every isolated point of every chart.

**[X] Curves in the opening parameters.** On each ordinary state/flag chart choose a non-identically-zero $B_i=n$, put $m=A_i$, set $f_* = nh-mq$ and remove its polynomial content. On $n\ne0$ this is a valid projective representative since $h_5\ne0$. A projected curve must divide every $A_j n-B_jm$ and the determinant with $f_*$. Their gcd is nonzero in all eight charts. The other projected curves to test are the factors of $n$ itself. In the exceptional charts use the defining irreducible polynomial of $a$ as the candidate curve. For each factor $C$, `curves.py` reduces the equations **anew modulo $C$**. It uses another pivot where available, and tests admissibility, consistency, the linear and quintic terms, and the determinant. A failed generic test leaves only isolated base points on that component. Reducible loci over the algebraic closure are covered because the defining equations are rational and the absolute components of a rational irreducible curve are conjugate.

[X] Where those tests leave the curve intact, the log gives one specialization $(p,a,b)$ on it. In each witness the shape has rank six, $\deg\Phi=6$, $\Phi(0)\ne0$, and both univariate gcds
$$
 \gcd(\Phi,\Phi')=\gcd(\Phi,H)=1
$$
hold modulo $p$. These are certificates that the two scale resultants are **nonzero in the characteristic-zero function field of the curve**. Indeed the minor obtained by deleting row 7 is nonzero at the witness by full degree. Use this pivot to clear the denominators of $H$. If the rational resultant were identically zero on the curve, its numerator would be divisible by the primitive defining polynomial and would vanish at the modular witness by Gauss's lemma. Computing with the prescribed generic degree for the second polynomial only multiplies its degree-dropped resultant by a power of the nonzero leading coefficient of $\Phi$. A generic common root on any absolute component is therefore impossible. The witness is not used to infer emptiness from absence of rational points modulo a prime.

| Ordinary state | Bidegrees of curves requiring the two scale tests, F4 | F2 |
|---|---|---|
| I-alpha | (0,1) | (7,4) |
| I-beta | (1,0), (3,1) | (27,7) |
| II-alpha | (7,1) | (48,7) |
| II-beta | (11,7) | (48,29), plus the free pencil below |

[P, X] If all $B_i$ vanish generically, any nonzero $A_i$ rules out dominance. If all coefficients vanish in F4, both $h,q$ and their Euler derivatives $t h',t q'$ belong to $V$ on the open rank chart. The Euler operator has distinct eigenvalues 1 through 5. Its invariant plane is spanned by two monomials (apply the polynomial spectral projections). Then the three columns $t^2 f,tJf,J^2 f$ use at most two powers, so $Q(f)$ cannot have rank six. This also applies over a *fixed* base point. In F2 two curve factors, $x=1$ in I-beta and $6k^2-15k+10=0$ in II-alpha, give $h_1=q_1=0$ by exact polynomial reduction. The only further factor with a free pencil is the II-beta F2 curve of bidegree (3,3). The six exceptional charts, for each flag, have either generically inconsistent linear equations or a nonzero tail determinant. They contribute no other projected curve.

**[X] The free pencil on the cubic.** The defining factor in $(a,b)=(k,x)$ is
$$
 18a^3(b-1)^2+a^2(-12b^3-15b^2+65b-37)
       +a(24b^3-25b^2-21b+20)-12b^3+23b^2-10b .
$$
In its function field $D(\lambda)$ has degree five, $q_1\ne0$ and $(h_1+\lambda q_1)^2\mid D\!\left(\lambda\right)$. The program interpolates the six coefficients exactly from the integer arguments 0 through 5, substitutes $-h_1/q_1$ in both $D,D'$, clears powers of $q_1$ and checks both remainders are zero modulo the curve. The square contributes only inadmissible shapes. At $(p,a,b)=(1009,6,159)$ the quotient has full degree three and splits into the distinct roots $60,138,628$. Each of the three fails both scale tests. To see why this suffices, use the cubic made monic after localizing at its leading coefficient and at $q_1$. The product of the six-row pivots at its three roots is a unit at the witness. After localizing also at this norm, the two scale resultants are defined in the cubic algebra. Each has nonzero norm at the witness (a product of three nonzero values), hence nonzero generic norm. Thus no residual root can supply a dominant family. All of these localizations concern generic dominance only; none discards an individual solution of the exported files.

**[X] Fibres over isolated base points.** In F2 an infinite pencil over fixed $(a,b)$ requires every $A_i,B_i,D(0),\ldots,D(5)$ to vanish. These are sufficient tests for identically zero linear and determinant equations in $\lambda$. In F4 the Euler argument already forbids such a pencil. The fixed-point program removes factors of the opening nonvanishings, cofactor content and common content of $h_1,q_1$. When this latter content vanishes, both linear terms vanish. The gcd of the remaining ordinary-chart equations is a unit in all four states. Pairwise resultants in $b$ give a nonzero univariate projection in $a$. At each irreducible factor $L(a)$ the program specializes **all** equations and takes their univariate gcd in $b$ over $\mathbb Q[a]/L$. Leading-coefficient drops in the first projection are consequently harmless. On exceptional charts it uses the defining $L$ from the outset and the undivided equations. It removes roots where a required factor vanishes, $q=0$, or $h_1=q_1=0$.

| State of surviving fixed pencil | Degree of $L(a)$ | Degree of monic gcd in $b$ | Place $(p,a)$ | All distinct residue values of $b$ |
|---|---:|---:|---|---|
| II-alpha | 3 | 1 | (1013,411) | 815 |
| II-beta | 10 | 1 | (1009,358) | 791 |
| II-beta | 3 | 2 | (1013,411) | 572 |

[X] These last pencils have $\lambda=1$ with both scale resultants nonzero at each indicated residue point. In detail, $a$ is a simple root of the primitive $L$ at the stated prime and lifts to the corresponding local field. The gcd in $b$ is monic with integral coefficients at this place (the program checks their rational denominators). Every conjugate value of $b$ over this embedded field is integral and reduces to a root of the reduced gcd. The code checks splitting by comparing the number of distinct roots with the degree of its squarefree part. Repeated residue roots are allowed here: no lifting assertion for a simple $b$ is needed. Since every residue root has the witness, on every characteristic-zero fixed pencil the scale resultant is a nonzero rational function of $\lambda$. Exceptional values of its chosen rank pivot are finite as well. Thus at most finitely many pencil parameters survive. Together with finite scales and nodes, this proves both finiteness assertions over every characteristic-zero extension.

## Reproduction and remaining test

[X, M, N] Run `./run_all.sh > checks.log` **in this directory**. It uses Python 3 with SymPy 1.13 or later (tested with 1.14.0), NumPy and mpmath, a C compiler, and FLINT 3 available through pkg-config. It rebuilds the arithmetic helper in a temporary directory, verifies all three equation files against their generators, runs the characteristic-zero finiteness certificates, and runs the positive controls. FLINT and the numerical libraries use one thread. [Check log](checks.log).

[P] In the JSON circuits, `input` and rational `constant` are leaves, and `add`, `multiply` and `determinant` refer to earlier nodes by zero-based indices. Every node in every `zero` list must vanish; **each** `nonzero_groups` list must have **some** nonzero entry. Opening charts specify polynomials in $a,b$, with every individual `nonzero` entry required nonzero. To evaluate a rational pair, run `python3 evaluate.py 2 candidate.json` (or use `3`; optionally add `--prime 17`). The input has `left` and `right` objects, each with `index`, `flag` (`F2` or `F4`), `a`, `b`, `lambda`, `c`, and in branch 3 a single top-level `w`. Rational inputs may be strings. The evaluator substitutes $f_{\rm phys}(x)=c^5 f(x/c)$ and the reflected scale automatically. The mathematical systems themselves have rational coefficients and may be used directly over algebraic number fields.

[M] All 40 exported one-end chart/flag systems have explicit one-equation-deletion controls in [sample_points.json](sample_points.json), checked by [controls.py](controls.py). For branch 2 delete $\Phi'=0$. For branch 3 use a certified six-row pivot and delete only $E_3+WE_4=0$, retaining the quadratic node equation, the scale equation, all opening and tail tests, and both rank conditions. In 12 of 20 branch-2 systems and 10 of 20 branch-3 systems the witness even satisfies the omitted equation. Each witness is tested with the exported circuit and each recorded full A2 result is also checked with the independent two-coefficient test. These are one-end zeros modulo their indicated primes. The new certificates test the opposite end as needed.

[M] At each specialization used to prove the nonzero scale resultants, the program deletes the second equation from each of the two scalar systems $(\Phi,\Phi')$ and $(\Phi,H)$. An explicitly printed irreducible factor gives a nonzero retained root in a finite extension, at which the omitted equation is nonzero. The same exported central and F4-plane circuits admit positive controls over $\mathbb F_{17}$ in both branches at two changes of units. These controls use the plane $\langle f,tf'\rangle$ at each end; they test the middle equations separately from the initial opening classification. The reconstruction code recovers each planted partner from its opposite end, in both directions. Perturbing the partner (branch 2) or the repeated node (branch 3) breaks the join. No emptiness claim for the full paired systems is based on these deletion or planted controls.

[M, N] The 19-stage order-12 modular and stored tableau checks and both ends of all three stored 25-stage order-14 tableaux run through the existing tableau checker. At order 12 the tight space is in degree six. At 25 stages the left defect dimensions are $(5,8,10)$ and the two ends are not simultaneously the tight 24-stage ends. On each stored right end, [stored.py](stored.py) reconstructs the stage-seven and stage-nine rows from the tableau, obtains the actual quintic from its vanishing prefix, and recovers it in the exported I-alpha opening coordinates. The F2 flag minors, second-integral determinant, rank six and scale equation all pass. The physical scale is a simple root in each case, with computed derivatives about $-9.17\times10^{-7}$, $-9.17\times10^{-7}$ and $4.82\times10^{-9}$. The repeated-root step uses the opposite 24-stage cut.

[P, X] The finite systems here are intermediate reductions. The [one-end exclusions](end_checks/README.md) leave ordinary II-beta F2. The [A1 discriminant divisor](last_pair/README.md), [A2 unit certificate](../quartic-certificate.md) and [A2 same-point norms](../round4.md) finish the joined tests. The 20 charts can overlap.
