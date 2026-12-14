# Order 14 on 24 stages, round four

**[P, X] Both outstanding A2 assignments are excluded over every field of characteristic zero.** In the common-quartic-left orientation the mixed same-point norms at parameters 1 and 2 have rational gcd $w^{240}$. The two regular/regular norms have rational gcd $w^{833}(w-1)^{833}$. Gcds here and below are monic. Each physical middle node avoids both endpoints. The B–B systems listed below are the only open branches, using the [quoted branch-1 completeness and exclusions](../../realization/one_more/order14_24_branches/NOTES.md).

| A2 assignment, up to reflection | Characteristic-zero result | Control |
|---|---|---|
| Common quartic / common quartic | [P, X] Excluded by the [eleven-generator certificate](quartic-certificate.md). | [X] The degree-910 calculation passes the new separation check on all 915 fibres. |
| Common quartic / regular | [P, X] Excluded. The common endpoint multiplicity is 240. | [M] Pairing the quartic with the regular cut at the same end recovers the entire quartic norm. |
| Regular / regular | [P, X] Excluded. The common endpoint multiplicities are 833 and 833. | [M] Deleting the reflected regular cut retains the degree-11,385 left divisor. The earlier one-end controls are in the [prefix certificate](interior/end_checks/README.md). |

## A characteristic-zero representation of the moving shapes

[P, Q] Use the residual projective central curve, of multidegree $(125,125,40)$, and the eight central bilinear forms of the [central-curve proof](interior/last_pair/README.md). Take $h=(1,3,-4,7,13)$ and $y=(5,-2,9,4,-7)$. We write $Y=y(f)/h(f)$ and use $H_g(w)$ for the primitive integer multiple of the residual $h(g)$ norm. Choose $H_f(w)=H_g(1-w)$. The 4-by-4 common-quartic cut $Q$ and the degree-69 polynomial $I$ are the cuts of [round three](round3.md) and the [prefix-invariant proof](interior/end_checks/README.md). For $I$ we use $J_4\ne0$ at every regular end, proved in the prefix-invariant argument. The common-quartic cut $Q$ needs only $f_5\ne0$ in the corresponding orientation.

[P] A tilde indicates evaluation at the shapes $f/h(f)$ and $g/h(g)$. In $I_L$ use the seven moments $S_i=B(t^i,(t'-(1-w))g)$ for $1\le i\le7$; in $I_R$ exchange $f,g$ and $w,1-w$. With the norm over the moving fibre, the two polynomials under consideration are
$$
 \Psi_z^{\rm mix}=H_f^{69}H_g^4\operatorname{Norm}(\widetilde Q+z\widetilde I_R),\qquad
 \Psi_z^{\rm reg}=H_f^{69}H_g^{69}\operatorname{Norm}(\widetilde I_L+z\widetilde I_R).
$$
Their affine expressions extend as norms of homogeneous sections. For instance, in the mixed case the shape factors inside that section are $Qh(f)^{67}+zI_R h(g)^4$, using the common homogenization in the middle node. Their degrees in $w$ are bounded by 11,885 and 20,010 from the multidegree of the residual curve.

[X] Evaluate the raw $70\times70$ hyperplane determinant by integer interpolation with its degree bound 175. Division by $w^{30}(w-1)^{20}$ is exact. The primitive quotient $H_g$ has degree 125 and nonzero values at both 0 and 1. Thus **each residual normalizing factor has order zero at each endpoint**. The orders 30 and 20 belong to the determinant before the constant components are removed. [Hyperplane determinant and cover reconstruction](interior/round4/endpoint_cover.py)

[M, X] At each of the first 45 primes above $10^8$, use 253 separated fibres to interpolate coefficients in $w$. If $m$ is the monic degree-40 relation for $Y$, the quantities interpolated, with the final common factor of two included, are
$$
 P=2H_f m,\qquad
 U_i=2H_f\operatorname{rem}_m(m' f_i/h(f)),\qquad
 V_i=2H_f H_g\operatorname{rem}_m(m' g_i/h(g)).
$$
The bounds used for interpolation in $w$ are 125, 125 and 250. Centered CRT gives integer polynomials in $(w,Y)$. Their validity over $\mathbb Q$ follows from the following exact identities and the degree-40 count. This uses no height assumption on the CRT reconstruction.

[X] Write $P_Y=\partial_Y P$. In $\mathbb Q(w)[Y]/(P)$ the verifier checks
$$
 h(U)=P_Y,\qquad y(U)=Y P_Y,\qquad h(V)=H_gP_Y,
 \qquad B_j(w;U,V)=0\quad(1\le j\le8).
$$
Here $B_j$ are the original eight central equations. Their coefficient matrices are read independently of the interpolated shapes. For the eight bilinear identities the program verifies exact multivariate division by the primitive integer polynomial. At $(p,w)=(1000003,2)$, $P$ has degree 40, has no repeated root, and avoids all ten constant values of $Y$. Hence these properties hold generically in characteristic zero. For each generic root the two normalized shapes are $U/P_Y$ and $V/(H_gP_Y)$. They give that root back under $y/h$, so they account for 40 distinct moving points. The known residual fibre degree shows that this is the entire generic fibre. [Integer identity verifier](interior/round4/verify_cover.c)

## The local contributions at zero

[P, X] Factor $P(0,Y)$ over $\mathbb Q$ and follow each repeated root through successive Newton polygons. At a slope $-l/h$ substitute the old uniformizer $t_{\rm old}=t^h$ and the residual variable $t^l X$, remove the common power of $t$, and translate by the edge root on continuing. All nonterminal translations in this computation are rational. At a final simple edge root $\alpha$ of an irreducible factor $L$, the transformed equation has a unique solution $X(t)\in\mathbb Q(\alpha)[[t]]$ with $X(0)=\alpha$. All shift numerators, denominators, primitive edge polynomials and multiplicities are in the [log](round4.log). [Newton polygons and transformations](interior/round4/endpoint_places.py)

[P, X] In the table $e$ is given by $w=t^e$, $d=\deg L$ is the number of geometric sheets represented for a fixed choice of $w^{1/e}$, and $N$ is the retained length of the final series. Thus each tabulated $t$-order has weight $d/e$ in the order of the norm in $w$. The three ramified rows have a nonzero first nonintegral term with slope denominator 2, 2 and 4 respectively, with numerator one at the final Newton step. Their conjugates are already included in $d$. The 19 terminal factors account for all 40 sheets. In particular the five sheets in rows 0–3, whose separating coordinates at zero are not those of the five left monomials, are included individually in the calculation.

[P, X] Compute the root by Newton iteration to precision $t^N$ and check the substituted equation and the unit derivative. After substituting into $P_Y,U,V$, remove the same common power of $t$ from the denominator and numerators. The verifier checks that the resulting $P_Y$ and $H_g$ are units. Both shape series are therefore in the power-series ring. Evaluate the quartic Gram determinant and the two prefix cuts on those series. For the latter use the polynomial identity
$$
 I\,\operatorname{Res}(D,E)^3 J_4^{15}=\operatorname{Res}(F,B).
$$
The three matrices have sizes 6, 4 and 19, respectively. Here $D,E,F,B$ are polynomials in the prefix parameter, reconstructed by exact interpolation at consecutive integers using their degree bounds $3,3,7,12$. [Truncated number-field arithmetic and valuation verifier](interior/round4/endpoint_orders.cpp)

[P] To bound a determinant at finite precision choose an entry of least valuation $v<N$, permute it to the first position and use it to eliminate its column. Each multiplier is determined modulo $t^{N-v}$. Every entry in the pivot row is divisible by $t^v$, so the smaller matrix remains known modulo $t^N$. Accumulate $v$ for each pivot. If the remaining $r$ by $r$ matrix is zero to working precision, add $rN$ as a lower bound. Otherwise every pivot is resolved and the total is exact. Subtract the denominator orders in the displayed identity only when both are resolved. Else use the lower bound zero from polynomiality. This distinction matters in rows 1 and 3.

[X] The three middle columns below are certified lower bounds, in $t$-units, for the normalized cuts. The two right columns give the guaranteed contributions in $w$-units. The log gives the three intermediate determinant orders, their exactness flags, and the normalized limiting coefficients of both quintics. For example, the left limit in row 0 is proportional to $-t+165t^5$, and in row 2 to $-t+165t^4$.

| Row | $e$ | $d$ | $N$ | $\widetilde Q$ | $\widetilde I_L$ | $\widetilde I_R$ | Mixed | Regular |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 |
| 1 | 1 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 2 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 |
| 3 | 1 | 2 | 1 | 1 | 0 | 0 | 0 | 0 |
| 4 | 1 | 1 | 9 | 0 | 12 | 23 | 0 | 12 |
| 5 | 1 | 2 | 3 | 0 | 6 | 14 | 0 | 12 |
| 6 | 1 | 1 | 12 | 4 | 42 | 24 | 4 | 24 |
| 7 | 1 | 2 | 8 | 2 | 16 | 24 | 4 | 32 |
| 8 | 1 | 2 | 8 | 2 | 10 | 24 | 4 | 20 |
| 9 | 1 | 3 | 11 | 4 | 19 | 24 | 12 | 57 |
| 10 | 1 | 5 | 10 | 6 | 34 | 24 | 30 | 120 |
| 11 | 2 | 2 | 22 | 22 | 48 | 48 | 22 | 48 |
| 12 | 1 | 2 | 14 | 6 | 26 | 44 | 12 | 52 |
| 13 | 1 | 4 | 12 | 9 | 27 | 24 | 36 | 96 |
| 14 | 1 | 1 | 11 | 4 | 25 | 24 | 4 | 24 |
| 15 | 1 | 2 | 13 | 14 | 24 | 24 | 28 | 48 |
| 16 | 2 | 2 | 34 | 16 | 72 | 108 | 16 | 72 |
| 17 | 1 | 2 | 22 | 10 | 48 | 48 | 20 | 96 |
| 18 | 4 | 4 | 61 | 48 | 121 | 120 | 48 | 120 |
| **Total** | | **40** | | | | | **240** | **833** |

[P] Let $q,l,r$ denote one row's three lower bounds. Every coefficient in $z$ of $\widetilde Q+z\widetilde I_R$ is divisible by $t^{\min(q,r)}$. The regular sum has the analogous bound $t^{\min(l,r)}$. Multiply over the 40 geometric sheets in a common Puiseux extension. Combining the table with the unit hyperplane factors proves
$$
 w^{240}\mid\Psi_z^{\rm mix},\qquad w^{833}\mid\Psi_z^{\rm reg}
 \quad\text{in }\mathbb Q[w,z].
$$
This calculation allows arbitrary cancellation within the sums at special $z$.

[P] Reflection sends $(w,f,g)$ to $(1-w,g,f)$ and exchanges the two regular cuts including their moment arguments. The product of hyperplane factors in the regular norm is symmetric, by our choice of scalar representatives. Exchanging the summands in every one of the forty factors gives the polynomial identity
$$
 \Psi_z^{\rm reg}(1-w)=z^{40}\Psi_{1/z}^{\rm reg}(w).
$$
It holds first for generic $w,z$, hence coefficientwise everywhere after the displayed power of $z$ clears the denominator. Reversing the coefficients in $z$ preserves the common endpoint factor. Thus $w^{833}(w-1)^{833}$ divides the regular norm in $\mathbb Q[w,z]$.

## Separated fibres, the modular upper bound and the exclusion

[P, X] The [fibre evaluator](interior/last_pair/a2_norm.c) now requires $m(\lambda_j)\ne0$ at all ten constant sections. It evaluates the monic relation by Horner's rule after the 40-column cyclic solve. A collision has a separate rejection code. On the rank-40 cyclic summand the constant annihilator is invertible by coprimality. The complementary constant sections carry their prescribed generic multiplicities, totaling 30, in the 70-dimensional fibre. Equivalently the 30 constant characteristic factors persist under specialization and are coprime to the recovered degree-40 relation. They exhaust the complementary dimension. The unit minor also lifts the cyclic extraction at the integer sample to the local ring. This identifies the rational moving summand and its reduction. The rerun of the quartic norm at 65,537 had **zero collisions** on all 911 interpolation and four verification fibres and returned the same degree-910 polynomial up to normalization and the same reflected gcd.

[M] The independent [same-point implementation](interior/round4/same_point.py) works in the cyclic algebra and uses the Euclidean resultant for the two prefix resultants. Every division is by a unit at the accepted fibres. The norm of a cut is its resultant with the monic relation. The factors multiplying the mixed, regular and same-end products are respectively $H_f^{69}H_g^4$, $H_f^{69}H_g^{69}$ and $H_f^2H_g^{69}$. At $p=1000003$ all 20,043 consecutive nodes $2,\ldots,20044$ were accepted. Both interpolants in each row have the indicated full degree. Six unused nodes check each polynomial, including the independently interpolated quartic norm.

| Norm at $z=1,2$ | Degree at 1000003 | Monic gcd at 1000003 |
|---|---:|---|
| Mixed, $Q_L+zI_R$ | 11,885 | $w^{240}$ |
| Regular, $I_L+zI_R$ | 20,010 | $w^{833}(w-1)^{833}$ |
| Same-end positive control, $Q_L+zI_L$ | 11,635 | $N_Q$, degree 910 |

[M] Deleting the reflected regular cut leaves $N_{I_L}=H_g^{69}\operatorname{Norm}(\widetilde I_L)$. The independent interpolation attains degree 11,385 and has order 1,756 at zero.

[P] The interpolation nodes are distinct modulo the prime. At these integral nodes all chart, rank, resultant and hyperplane denominators used are units. Inverting their Vandermonde matrix therefore gives integral-at-$p$ coefficients for a fixed rational normalization of each norm, and the certified degree bounds imply that the interpolants are its reductions. Since the reductions have full degree, specialization bounds the rational gcd degree above by 240 and 1,666. The characteristic-zero endpoint factors already have these degrees. For a physical simultaneous zero the homogenized section vanishes on its central point for every $z$, even if a chosen affine hyperplane vanishes there. The middle node would therefore be a root of the rational gcd. The physical condition $w(1-w)\ne0$ excludes all such points. [Q, M] The [finish notes](../../realization/one_more/order14_24_finish/NOTES.md) also report both gcds at 998244353.

## B–B exclusions on whole fibres

[P, X] In each of I-alpha, I-beta and II-alpha, fix the **physical opening scale** $c=1$ or $1/2$. The earlier vertical, rank-loss and zero-node certificates leave the backward charts of the [B–B supplement](bb/README.md). Specialize the two scale equations and remove only factors of the excluded guards. Eliminate $T$ in I-alpha and $D$ in the two other states. Over each small irreducible base factor the exact number-field gcd contains only forbidden nodes. The one remaining irreducible factor in each case and a degree-one place are given below. The columns at a place are $(p,D,T)$ in I-alpha and $(p,a,D)$ otherwise. [All scale-fibre checks](bb/round4_scales.py)

| Source | Two equation bidegrees | Remaining orbit degree in the base | Place at $c=1$ | Place at $c=1/2$ |
|---|---|---:|---|---|
| I-alpha | $(4,3),(6,4)$ | 18 | $(1013,521,114)$ | $(1009,117,856)$ |
| I-beta | $(13,6),(18,9)$ | 72 | $(1021,518,968)$ | $(1009,34,919)$ |
| II-alpha | $(13,6),(18,9)$ | 72 | $(1013,784,12)$ | $(1013,28,294)$ |

[P, X] At each place at least one node polynomial retains full degree, so every common algebraic node is integral. Their residue gcd is linear. At its unique root the reflected plane has unit pivots, passes membership and fails the scalar trace. Deleting the trace leaves the local residue solution as a control. This excludes **every** partner at these scales over characteristic zero.

[P, X] In ordinary II-beta take the entire line $k=2X+3$. With $D$ as the variable and $X$ as base, form the original cubic $E$ and the four alternating three-row cofactor vectors. For the first pivot, eliminate $c$ from its degree-six and degree-seven scale rows. In the subsequent $D$-resultant with $E$, include the removed cofactor content and both removed scale contents. This covers points at which all four raw first-pivot cofactors vanish, even though another pivot then supplies the affine solution. Indeed if the primitive cofactors still vanish simultaneously, the uncleared scale equations both vanish there. After the opening guards, the distinct irreducible base degrees are $612,3,11,22,25$. [Whole-line certificate](bb/round4_line.py)

[P, X] The degree-612 orbit has a unique residue node and scale at $(p,X,D,c)=(1009,7,463,259)$. It passes reflected-plane membership and fails the trace. For the other four factors work in $K=\mathbb Q[X]/L$. On each pivot take the gcd of $E$ with the earlier raw pivot equations. This covers each possible affine solution at its first nonzero pivot. Intersect this gcd separately with each forbidden node factor over $K$. At a simple place where the node polynomial retains full degree and becomes squarefree, remove the reductions of **only these exact gcds**. They are monic and the specialization is squarefree, so no additional node is lost. At every remaining residue node at least one scale polynomial retains its true leading coefficient. Their scale gcd is one, including when the true degrees drop on $L$. Deleting either leaves a nonzero geometric scale. Base degrees 3, 11 and 22 require only pivot 0 after the empty fibres are removed. Degree 25 requires pivots 0 and 1. The log gives the simple places and the node degrees checked. This excludes the whole line against any opposite state.

## Global sizes for the outstanding B–B systems

[P, X] The following bounds count **source points** after requiring the reflected trace, before imposing a particular opposite opening. They include arbitrary algebraic coordinates. They are upper bounds, with multiplicities allowed. A good plane gives at most two assignments of reflected eigenlines per source. None of the seven full pairs has an emptiness certificate, over characteristic zero or modulo a prime.

[P, X] The I-alpha source has function field $\mathbb Q(D,T)=\mathbb Q(D,c)$. Indeed its two irreducible plane models have bidegrees $(36,18)$ in $(D,T)$ and $(18,18)$ in $(D,c)$, both of degree 18 over $\mathbb Q(D)$, and $c$ is the rational cofactor function of [round three](round3.md). Thus the degrees of the functions $(D,T,c)$ on the normalization are $(18,36,18)$.

[P, X] In I-beta and II-alpha, the base curve $C(a,D)$ has bidegree $(90,54)$. The specialized full-degree scale gcd is linear at the earlier unit place, so the generic gcd on this curve is linear by the subresultant criterion. It has a root since the scale resultant vanishes and the leading coefficients are generically units. Thus $c\in\mathbb Q(a,D)$. Regroup the same scale polynomials by powers of $D$, and compute their fixed-degree $D$-resultant in $(a,c)$. In **both states** the resultant has bidegree $(219,54)$, just one mixed irreducible factor of bidegree $(72,54)$, and otherwise only factors in $a$. The unit place lies on the mixed factor alone. Its $c$-degree is the full degree 54 of the base field over $\mathbb Q(a)$, so $\mathbb Q(a,D)=\mathbb Q(a,c)$. The degrees of $(a,D,c)$ are $(54,90,72)$. On the surviving rank-three chart every admissible point lies on a curve of the two scale equations in three variables. Fibres over individual base points are finite since the first scale polynomial is nonzero there. Thus normalization covers possible singular points and additional scales at special nodes as well. [Projection and degree checks](bb/round4_degrees.py)

[P, X] For ordinary II-beta, each physical point of a rank-three pivot chart is on a curve of the three equations $E,P,Q$ in four variables. For this dimension argument take the chart with that pivot nonzero, allowing other nonzero pivots. The earlier-pivot-zero constraints used to enumerate without overlaps can be imposed afterwards. A curve over a fixed opening is impossible by the nonzero cubic, rank and nonzero scale polynomial. The [late-pivot calculation](bb/README.md) gives only finitely many local candidates on the first-pivot boundary. The [first-pivot proof](bb/first-pivot-proof.md) excludes all other generic opening divisors apart from the degree-612 curve. Over this curve the generic node and generic scale gcds have degree at most one by their unit place on $k=2X+3$ (full cubic and scale degrees). Any component with a physical point is therefore birational to the degree-612 opening curve. In particular the pullback of an opening-plane line has degree 612.

[P] In the groups (opening plane, $D,c$), the three first-pivot rows have respective multidegree bounds $(13,3,0),(18,3,6),(29,6,7)$. At generic fixed $D$ the multiprojective Bézout bound for isolated solutions in the other two groups is $13(18\cdot7+29\cdot6)=3900$. At generic fixed $c$ the analogous bound is $3\cdot18\cdot29+13\cdot3\cdot29+13\cdot18\cdot6=4101$. Thus $\deg D\le3900$ and $\deg c\le4101$ on the source normalization. Generic level sets of a nonconstant function on the admissible curve are isolated on the open chart. This use of Bézout bounds isolated zeros even if the cleared equations have extraneous components at the boundary. Constant coordinate functions have degree zero.

### An explicit trace divisor

[P] Write $v=D_z f$ and use the basis $(f,v)$ for the source plane. Adding $s f$ to its second basis vector does not change that plane, its annihilator, or the opposite operators. The reflected trace can be computed as a polynomial section in $(f,v)$. Form the four by six pairing matrix of $f,v,Jf,Jv$ against the six monomials. Fix any four-column minor $\Delta$ nonzero at the listed trace witness. Use its signed cofactors to produce two annihilator vectors with the complementary columns equal to $\Delta I_2$. Their entries have bidegree $(2,2)$ in $(f,v)$. Form $H,T_0$ on those vectors as in [the B–B equations](bb/README.md). Put $d=\det H$, $L_*=T_0\operatorname{adj}H$; both have bidegree $(5,5)$. To obtain the matrix $S_*$ of numerators for $S+I$, apply the opposite differential operator to the two vectors with $L=L_*/d$, add the vectors themselves, multiply by $d$ and take the two complementary coordinates. Then $S+I=S_*/(d\Delta)$, and the entries of $S_*$ have bidegree $(7,7)$.

[P] The following section has bidegree $(26,26)$:
$$
 \mathcal T=\Delta\det\!\left(\operatorname{tr}(L_* S_*) I_2-\operatorname{tr}(S_*)L_*\right).
$$
Every physical source annihilates it. If the chosen minor vanishes, the initial factor vanishes. Otherwise the admissible opposite pairing is invertible and the scalar identity gives the determinant zero. Columns 1 through 4 give a nonzero pivot at the displayed unit witness in each state. The verifier evaluates the cofactor formula directly and checks $\mathcal T=d^4\Delta^3$ times the independently computed rational trace determinant there. The original trace is nonzero there and all denominators are units. Thus $\mathcal T$ cuts the source properly over $\mathbb Q$, including all geometric conjugates. This supplies one finite divisor without computing or factoring its projected coefficients.

[P, X] The following are degrees of line bundles carrying homogeneous representatives of $f$ and $z$ on the source normalization. For I-alpha, clear $D^2T^2$ from $n_1,\ldots,n_6$ to obtain bidegree at most $(2,2)$. For I-beta and II-alpha, divide the six moments by their common content. Their bidegrees are at most $(8,3)$ and the primitive numerator and denominator of $T$ have bidegrees at most $(5,2)$ in $(a,D)$. For ordinary II-beta the moments have total opening degree at most seven and $T=t/u$ has bidegree at most $(11,2)$ in (opening plane, $D$). The first group of formulas follows directly from the [degree checks](bb/round4_degrees.py); the ordinary bounds come from the [raw cofactor degrees](bb/round3_components.py). In all states remove the common physical factor $c$ from the reconstruction of $f$, so the scale powers run from zero to five. Use $z=1-cT$. The homogeneous representative of $D_z f$ has degree at most $d_f+d_z$. Pulling back $\mathcal T$ gives the bound $26(2d_f+d_z)$ for its zero divisor.

| Source | $d_f$ | $d_z$ | Upper bound for source points passing the trace |
|---|---:|---:|---:|
| I-alpha | 198 | 54 | 11,700 |
| I-beta | 1,062 | 522 | 68,796 |
| II-alpha | 1,062 | 522 | 68,796 |
| Ordinary II-beta | 24,789 | 18,633 | 1,773,486 |

[P] The following systems use the two original openings with independent coordinates, up to exchanging the ends. Keep $C(D,T)=0$ and substitute the globally valid scale $c=U/V$ in I-alpha. In I-beta and II-alpha use $(a,D,c)$, the rational cofactor solution for $T,s,\beta$ and row two for $n_0$; keep the two scale polynomials. In ordinary II-beta use $(k,X,D,c)$, one of the four nonzero three-row pivots and row two. Keep its unused cubic $E$ and the two scale rows, including their actual degrees after specialization. Allow overlaps of the four pivots, which avoids extra zero conditions on later charts. At both ends retain the nonzero original opening and rank guards, $cDT\ne0$, distinct and admissible nodes, the nonzero derivatives, independent plane generators and disjoint physical spectra. In the backward charts require the moment line to be in the prescribed ordinary opening with its original guards. In II-alpha the low parameter equals the normalized $n_1$. In I-beta its coefficient in $n_1$ is $a^2(2a^2-6a+5)/60$, a unit after the opening and pure-direction guards. In I-alpha the two parameters are obtained directly from $n_1$ and $n_2=2(a+1)$. Thus the membership and nonzero tests in the [exact circuit](bb/systems.json) need no extra continuous variable. Use the six coefficient rows there to check the reconstructed local scalar identity.

[P] Across the two ends impose the eight $B$-moments with multipliers $1,t$ on the two plane bases and $B(Jf,g)=0$. These nine recover all twelve joint equations by [Section 9](README.md). The table counts the defining scalar equations after rational substitution, before the original guard and opening-membership checks. Explicitly check the four-row rank, the invertible reflected pairing, plane membership and the scalar trace when evaluating a candidate. There are at most two opposite eigenline assignments per source. Any survivor still needs the original RK tail and bridge checks. For an implementation using no rational substitutions, the two ordinary copies of the circuit have 14 variables, 12 local and 12 joint equations, together with its printed guards.

| B–B state pair | Variables | Equations | Pivot charts | Source-point bound from the indicated first end | Result in characteristic zero |
|---|---:|---:|---:|---:|---|
| I-alpha / II-beta | 6 | 13 | 4 | 11,700 | [P, X] Finite, open |
| I-beta / I-beta | 6 | 13 | 1 | 68,796 | [P, X] Finite, open |
| I-beta / II-alpha | 6 | 13 | 1 | 68,796 | [P, X] Finite, open |
| I-beta / II-beta | 7 | 14 | 4 | 68,796 | [P, X] Finite, open |
| II-alpha / II-alpha | 6 | 13 | 1 | 68,796 | [P, X] Finite, open |
| II-alpha / II-beta | 7 | 14 | 4 | 68,796 | [P, X] Finite, open |
| II-beta / II-beta | 8 | 15 | 16 | 1,773,486 | [P, X] Finite, open |

[P, X, Q] No point from the six fixed-scale tests or the ordinary II-beta line survives its designated scale or reflected-trace test. Away from these sections the table specifies the remaining finite systems; no complete projected factor list or subsequent opposite-opening test on every root was obtained. The earlier direct characteristic-zero I-alpha minor construction reached 821 MiB before its first full reflected-plane equation. The separate team's direct seven-pair computations reached 25.7 GB. The bounds above allow the candidate size to be estimated independently of either computation. [Round-three resource record](round3.md) · [Separate B–B resource record](../../realization/one_more/order14_24_branches/NOTES.md)

## Reproduction

[X, M] From this directory run `sh run_all.sh round4`. This rebuilds the integer cover, recomputes every endpoint order, reruns the old 65,537 calculation with separation, and checks the three modular gcds and the B–B certificates. The log collects the final outputs of all 75 cases, including the reruns with the endpoint coordinates and deletion control printed. The recorded case times sum to 394.9 seconds. The slowest case used 12.4 seconds and the peak sampled resident set was 259.6 MiB. Each modular block runs serially on at most 1,000 nodes. The fresh prime list is specified by its lower endpoint and length, the modular sample nodes are consecutive integers, and no random choices enter. The round-four computations use FLINT, SymPy, NumPy and C/C++ compilers. The log includes a SHA-256 digest of the reconstructed integer coefficient array. The earlier msolve runs used HEAD-f5216f9. [Recorded output and per-case resources](round4.log)
