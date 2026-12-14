# Order 14 on 24 stages for linear problems

**[P, X, Q] Ordinary II-beta / II-beta is excluded in characteristic zero.** [Round ten](bb/round10/README.md) gives $\deg\tau=3\cdot4883+108=14757$ by a pole count on the normalization. [Round seven](bb/round7/README.md) and [round eight](bb/round8/README.md) already exclude that many zeros with multiplicity. This closes the last ordinary B–B pair. [Q] Gamma P4 is now excluded exactly by FINDINGS 235. [P, X, Q] The [single-place Gb certificate](bb/gb/README.md) excludes the remaining gamma family. Together these give a proposed characteristic-zero proof under the quoted reductions. Round ten and the Gb certificate await independent review.

[Round-five certificate](round5.md) · [Round-five log](round5.log) · [Round-seven log](bb/round7/checks.log) · [Round-eight log](bb/round8/checks.log) · [Round-nine log](bb/round9/checks.log) · [Round-ten log](bb/round10/checks.log)

| Case up to reflection | Characteristic-zero status |
|---|---|
| A–B | [P, X] Excluded, Sections 2–4. |
| A1, nodes $\{0,1\}$ | [P, X] Excluded in Section 8. |
| A2, dependent central columns | [P, X] Excluded in Section 6. |
| Branch 1, A1 with endpoint | [Q, X] Excluded. The seven orbits of the degree-97 eliminant fail the opposite opening and the saturated eliminant membership is now exact. |
| Branch 2, A1 interior | [P, X] Excluded. All 1,728 simple projected triples fail the opposite prefix. Rank loss and boundary multiplicities exhaust the remaining divisor. |
| A2, common quartic / common quartic | [P, X] Excluded on the full eleven-generator outer chart, including the endpoint fibres. |
| A2, common quartic / regular | [P, X] Excluded. The rational same-point gcd is $w^{240}$ up to a scalar. Reflection gives the other orientation. |
| A2, regular / regular | [P, X] Excluded. The rational same-point gcd is $w^{833}(w-1)^{833}$ up to a scalar. |
| B–B, I-alpha / I-alpha, I-alpha / I-beta, I-alpha / II-alpha | [Q, X] Excluded by the [422-point orbit and both reflected assignments](../../realization/one_more/order14_24_ialpha_pairs/NOTES.md), FINDINGS 230. |
| B–B, I-alpha / II-beta | [P, X] Excluded over characteristic zero, including the small multiple fibres of the inverse trace. |
| B–B, I-beta / I-beta, I-beta / II-alpha, I-beta / II-beta | [Q, X] Excluded. 3,876 accepted exact I-beta fibres exceed both thresholds (3,031 here and 2,823 in round six). |
| B–B, II-alpha / II-alpha, II-alpha / II-beta | [Q, X] Excluded. 3,806 accepted exact II-alpha fibres exceed both thresholds (2,963 here and 2,755 in round six). |
| B–B, II-beta / II-beta | [P, X, Q] Excluded. The [pole count](bb/round10/README.md) equals 13,829 failed simple lifts plus 691 zero-scale and 237 infinite-scale orders. |
| Gamma P4 | [Q, X] Excluded exactly by [FINDINGS 235](../../realization/one_more/order14_gamma_p4/NOTES.md). |
| Gamma Gb | [P, X, Q] Excluded by the [single-place argument](bb/gb/README.md) using the necessary right-end tests. |

[Round-four proof, valuation table and remaining systems](round4.md) · [Round-four log](round4.log) · [Eleven-generator unit certificate](quartic-certificate.md) · [B–B first-pivot finiteness proof](bb/first-pivot-proof.md) · [Round-three proofs, finite systems and full scope](round3.md) · [Round-three log](round3.log) · [A1 and A2 proofs](interior/last_pair/README.md) · [A2 common-quartic systems](interior/last_pair/quartic-tensors.json) · [B–B proofs](bb/README.md) · [B–B systems](bb/systems.json) · [Earlier chart exclusions](interior/end_checks/README.md) · [Separate branch 1 note](../../realization/one_more/order14_24_branches/NOTES.md) · [Reproduction log](checks.log)

[P] denotes a hand proof, [X] exact arithmetic implying the conclusion over characteristic zero, [M] finite-field information only, [N] numerical evidence, [Q] a quoted result, and [H] a proposed direction. The computations use the linear order conditions only.

In Sections 1–4, $B(f,g)$ always denotes the polynomial pairing. The letters $a,b,c,d$ in (2) are its four expansion coefficients. Section 3 starts fresh: $c$ is an opening node and $d$ is a stage-seven moment parameter. In the II-beta calculation $p=cY$ is a product of nodes and $B$ without arguments is the scalar polynomial paired with $A$ in $A+cB$. Finite-field primes are stated explicitly; $d$ in the Macaulay calculation denotes the homogeneous degree.

## 1. The tight cuts

[Q] Work with a minimal generalized tableau with strictly lower triangular $A$, diagonal $C$, start column $\eta$, end row $b$, and $A\eta=C\eta$. The lower bound 24 applies to generalized tableaux. Thus a hypothetical explicit method on 24 stages permits this minimality argument, also after extending the field. Write $E_k$ for the columns of word combinations of length at most $k$, $F_k$ for the columns with zero polynomial, and $\widehat E_k,\widehat F_k$ for the corresponding row spaces. The polynomial operations of $A,C$ are $Jf(t)=\int_0^t f$ and multiplication by $t$. At the reflected end use the time $t'=1-t$. For columns and rows of total length at most 13 their pairing on polynomials is
$$
 B(f,g)=\int_0^1 f(t)g(1-t)\,dt,\qquad
 B(t^i,t^j)=i!j!/(i+j+1)! .
$$
All integrals are rational polynomial operations. The separation and end lemmas give uniqueness of the column polynomial through degree 7 and the value of a row at the end stage. For the sources of these facts see Section 11.

[Q] The cut count forces $h=bA-b(1-C)=0$, so reflection is available, and at both ends $d_5,d_6,d_7=5,7,9$. The dimensions of $E_5,E_6,E_7$ are $11,14,17$. Applying the same column count to the reflected tableau gives $\dim\widehat E_7=17$. The earlier opening classification gives $d_4=3$, states I-alpha, I-beta, II-alpha, II-beta and the respective pivot sets of $F_5,F_6,F_7$ equal to $2..6,2..8,2..10$. These last assertions use the exclusions of gamma and $d_4=4$. [Q, X] For gamma P4 the [exact exclusion](../../realization/one_more/order14_gamma_p4/NOTES.md) in FINDINGS 235 replaces the two-prime test. [P, X, Q] For Gb the [single-place calculation](bb/gb/README.md) uses the irreducible degree-66 projection and unit minors to justify the right-end tests in characteristic zero.

[P] Set $T_k(s)=\{x\in E_k:x_1=\cdots=x_s=0\}$; write $U_k(s)$ for its polynomial image. A prime on a space counts the stages from the reflected end. Since $17+7=24$, $E_7=\operatorname{Ann}(\widehat F_6)$. The dimensions give, for $1\le s\le23$,
$$
\begin{aligned}
 \dim T_7(s)&=17-s+\#\{i\in\operatorname{Piv} F'_6:i>24-s\},\\
 \dim T_6(s)&=14-s+\#\{i\in\operatorname{Piv} F'_7:i>24-s\}.
\end{aligned}
$$
Indeed the dimension of the orthogonal complement of a row space restricted to the last $24-s$ coordinates equals $24-s$ minus its rank there. For the second formula, $\operatorname{Ann}(E_6)\subset\widehat E_7=\operatorname{Ann}(F_6)$ has dimension 10. Any weight polynomial representing one of these rows is orthogonal to $P_6$, hence a multiple of the shifted Legendre polynomial of degree seven. That Legendre polynomial is nonzero at the endpoint. The argument may take any representative and only uses its pairing and endpoint value. The last coordinate is its endpoint value times $b_{24}\ne0$. Thus the rows of $\operatorname{Ann}(E_6)$ supported on $1..s$ are exactly the rows of $\widehat F_7$ with that support. This proves the second formula. The first formula has no correction through $s=16$, the second through $s=14$.

[P] In particular the pivots of $E_7$ are $1..16,24$, and those of $E_6$ are $1..14$. Upon reversal a column in $T_7(s)$ is an order-six row on the opposite prefix $1'..(24-s)'$. Discarding its first coordinate maps onto $R'_6(24-s)$ with kernel the end column. Indeed that coordinate is free since $F'_6$ vanishes at $1'$. For $T_6(s)$, discarding the endpoint maps isomorphically onto $R'_7(24-s)$. After the order-seven defect equations there is precisely one additional orthogonality equation, against the Legendre row just described, and its endpoint coefficient is nonzero. These are identities of row spaces before passing to polynomials.

[P, X] The end column of $E_7$ spans $T_7(16)$. Its polynomial is a nonzero multiple of
$$
 K=t-27t^2+225t^3-825t^4+1485t^5-1287t^6+429t^7 .
$$
Indeed it lies in $V_7=tP_6$, it pairs to zero against $V_6=tP_5$, and the six constraints on $V_7$ have rank six by the beta-integral matrix and nonsingularity of the Gram matrix for the weight $t(1-t)$. Its listed coefficients give these six zero pairings and $K'(0)=K(1)=1$. The separation lemma gives polynomial uniqueness; exhaustion of $F_7$ makes the polynomial map injective on this tail. For $s\ge10$, $T_7(s)$ and its polynomial image have equal dimension. For $s\ge8$ the same holds in degree six.

[Q, P] The space $V=T_5(9)$ has dimension two, $T_5(12)=0$, and an end has type A if $T_5(11)$ is a line and type B if it is zero. There are no other types. In the A case pick $0\ne x\in T_5(11)$ with polynomial $f\in V_5$; then $x_{12}\ne0$. This polynomial cannot be a monomial. Otherwise, for $f\propto t^m$, exhaustion of $F_6,F_7$ gives $Cx=(m+1)Ax$ and $C(Cx)=(m+2)A(Cx)$. The first nonzero entry of $Cx$ is at a nonzero node, contradicting the second identity and strict triangularity. Here $Cx\ne0$ by its polynomial. In these arguments a polynomial identity is promoted to a column identity only when the difference vanishes through the last pivot of its defect space.

## 2. The four middle stages of a mixed pair

[P] Put the A end on the left. Let $Z=A^2-CA+AC$. For $x_0\in T_5(9)$, $Zx_0\in F_7$ by $J^2=tJ-Jt$, and it vanishes through stage 10, so $Zx_0=0$. The same holds for the opposite rows in reflected $T'_5(9)$, since reflection transposes $Z$ with reversal. Type B on the right supplies two such rows with distinct last pivots 14 and 15: evaluation at those two stages is invertible by $T'_5(11)=0$. On stages 12 through 15 the entire consecutive submatrix of $Z$ is zero. In detail, $Zx=0$ at 13 first gives $Z_{13,12}=0$; use the row ending at 14 and then the row ending at 15 on columns $12,13,14$, in that order of rows.

[P] On this block write $A_0,C_0$ for the restrictions. Consecutiveness gives $[C_0,A_0]=A_0^2$, hence $[C_0,A_0^j]=jA_0^{j+1}$. If the largest nonzero power were $A_0^m$ for $m\ge2$, it would belong to both kernel and image of $[C_0,\cdot]$. That operator is diagonal on matrix units, a contradiction. Thus $A_0^2=[C_0,A_0]=0$. In particular all internal couplings between distinct nodes vanish, with no assumption on couplings at a repeated node.

[P] Now $A^2x\in T_7(15)$, which has dimension two, with basis polynomials $K,J^2f$ since $K'(0)=1$. The polynomial $J^2f$ thus gives the **stage-nine functional of the B end**. Indeed discarding the endpoint of $A^2x$ gives a row in $R'_6(9)$, which is one-dimensional by the pivots. This row is nonzero since $J^2f$ is independent of $K$. Its functional is nonzero: the annihilator of $V_6$ in $V_7$ is precisely the line of $K$. Its six moments, up to one common nonzero factor, are
$$
 n_j=B(J^2f,t^j)=\sum_{i=1}^5\frac{i!j!}{(i+j+3)!} f_i,\qquad 1\le j\le6,\quad f=\sum f_i t^i. \tag{1}
$$
In particular this identification uses the total length $7+6=13$. The discarded coordinate has reflected node zero, so contributes nothing to these six moments even when other nodes vanish too.

[P] On stages 12 to 14 the nodes cannot all coincide at $l$, since then $(C-l)x\in T_6(14)=0$. They cannot be pairwise distinct either, since that would put $Ax\in T_6(14)$. Thus one node $l$ occurs twice, one node $k\ne l$ once, and $Ax$ is supported there only at the repeated node. If stage 15 carries a third node then $(Ax)_{15}=0$: $x$ vanishes through 11, and $[C_0,A_0]=0$ forbids every incoming coupling from 12 through 14 to this new node. If stage 15 does not have node $k$ with $(Ax)_{15}\ne0$, then $(C-l)Ax\in T_7(15)$. Its polynomial is divisible by $t^2$, so $(t-l)Jf$ is proportional to $J^2f$. Comparing lowest terms forces $l=0$, and comparing coefficients forces $f$ to be a monomial. Hence the nodes on 12 through 15 are all in $\{l,k\}$. It follows that $(C-l)(C-k)x\in T_7(15)$. Its polynomial cannot be proportional to $J^2 f$, since the lowest degree would require both $l$ and $k$ to be zero. Consequently
$$
 K=(a+bt+ct^2)f+dJ^2f. \tag{2}
$$
In fact $a\ne0, c\ne0, f_1 f_5\ne0$ by the nonzero linear and seventh coefficients of $K$ and the leading coefficient of the quadratic. The quadratic has distinct roots. Only $f\ne0$ is needed by the rank certificates. The 21 maximal minors of the seven coefficient rows of $[f,tf,t^2f,J^2f,K]$ must vanish. Rank loss among the first four columns is included. Equations **1** and **2** are the middle conditions of the earlier mixed-pair argument, with the A-end parameters eliminated entirely.

## 3. Four necessary systems for the opposite functional

[Q] In units of the nonzero right opening node $c_4'=c_5'$, write $k=c_6'/c_4'$ in opening II. The order-five row at stage 7 acts as $F(h)=h'(1)+d h'(0)$ in I and $F(h)=h(k)-a h(1)$, $a=k^3(6k^2-15k+10)$, in II, up to scale. In alpha the stage-nine row $N$ satisfies $N(Jh)\propto F(h)$; in beta, $N((t-x)h)\propto F(h)$ and $N(J^2q)=0$. Here $x=c'_8/c'_4=c'_9/c'_4$, and $q=t^2(t-1)^2$ or $t(t-1)(t-1/2)(t-k)$ respectively. The proportionality in beta may be zero. Source details are in Section 11. Moments in physical coordinates gain a factor $(c'_4)^j$ in degree $j$, apart from common scale.

[P, X] **I-alpha.** For $j=3,4,5,6$, the four $n_j/[j(j-1)]$ form a geometric progression. Use all three minors of its two-row Hankel matrix. No ratios of these moments are used.

[P, X] **I-beta.** At unit scale the five normalized moments $v_2,\ldots,v_6$ satisfy $v_{j+1}=x v_j+j H$ for $j=2,\ldots,5$, including $H=0$. Integration of $q$ twice gives $2v_6-6v_5+5v_4=0$. Write $v_j=P_jv_2+D_jH$ by this recurrence and let $L$ denote the last linear equation. The univariate polynomials $L(P),L(D)$ have gcd one over $\mathbb Q$, as checked in the program. Thus every five-tuple is a scalar multiple of $P_jL(D)-D_jL(P)$, at every $x$. This argument includes the zero five-tuple.

[P, X] **II-alpha.** The normalized five-tuples have $v_j=j(k^{j-1}-a)$, $j=2,\ldots,6$, up to common scale. For this and the preceding system, take polynomial identities in $v_2,\ldots,v_6$ whose monomials have equal total degree and equal sum of moment indices. They remain identities at physical scale. The two identities used have degrees 3 and 4. With $a,b,c,d,e$ now denoting the five moments in their index order, the table gives their coefficients.

| Monomials in order | I-beta | II-alpha |
|---|---|---|
| $c^3,bcd,b^2e,ad^2,ace$ | $-20,44,-26,-27,29$ | $-675,1440,-800,-864,900$ |
| $c^2d^2,c^3e,bd^3,bcde,b^2e^2,ad^2e$ | $-87,125,116,-188,32,2$ | $-4725,7200,6480,-11160,2000,216$ |

[X] The code obtains these identities by expanding the univariate polynomials just derived and checking the rational coefficient matrices times the integer relation vectors are zero. Necessity suffices. No assertion about generators of an implicit ideal is needed.

[P] **II-beta.** Keep the physical node $X=c'_8$ as $(u:v)=(X:1)$ in $\mathbb P^1$, put $h_j=v n_{j+1}-u n_j$ for $1\le j\le5$, $c=c'_4$, $Y=c'_6$, $s=c+Y, p=cY$. The normalized shape of $h_j$ is a multiple of $k^j-a$, with the physical scale $c^j$. Thus $h_{j+2}=s h_{j+1}-p h_j$, and $6h_5-15c h_4+10c^2 h_3=0$. Substitution of $2h_1,3h_2,4h_3,5h_4,6h_5$ into the II-alpha quartic gives another identity. Directly integrating $t(t-c)(t-c/2)(t-Y)$ twice gives
$$
 4n_6-(9c+6Y)n_5+(5c^2+15cY)n_4-10c^2Y n_3=0 .
$$
Set $D=h_1h_3-h_2^2, S=h_1h_4-h_2h_3, P=h_2h_4-h_3^2$. The recurrence implies $S=sD, P=pD$, even at $D=0$. Put
$$
\begin{array}{ll}
 A=6D h_5-10P h_3,& B=-15D h_4+10S h_3,\\
 G=4D n_6-6S n_5+10P n_4,& E=-3D n_5+5S n_4-10P n_3 .
\end{array}
$$
Using $c^2=sc-p$ gives $A+cB=G+cE=0$. The four additional generators used are
$$
 D h_5-S h_4+P h_3,\qquad
 \text{the substituted quartic},\qquad AE-BG,\qquad
 D G^2+S GE+P E^2 .
$$
The last identity is $D(G+cE)(G+YE)=0$. Their bidegrees in $f,(u,v)$ are $(3,3),(4,4),(6,5),(8,6)$. These necessary equations include all exceptional linear recurrences, $u=0$, $D=0$, and every repeated node. No divisor involving nodes or moments appears.

## 4. Rational certificates and positive controls

[X] Clear rational denominators and take primitive integer coefficients in the common minors. For a homogeneous ideal, the matrix in degree $d$ has one column per monomial and one row for every product of a generator by a monomial of complementary degree. Use the same definition with two degrees for II-beta. The following are full-column-rank calculations at the prime 1009.

| B state | Degree | Matrix actually reduced | Rank | Rational target |
|---|---:|---:|---:|---|
| I-alpha | 5 | 210 by 126 | 126 | $f_1^5$ |
| I-beta | 9 | 2,982 by 715 | 715 | $f_1^9$ |
| II-alpha | 9 | 2,982 by 715 | 715 | $f_1^9$ |
| II-beta | (12,10) | 3,030 by 2,365 after quotient | 2,365 | $f_1^{12}v^{10}$ |

[P] Full rank modulo 1009 gives a nonzero maximal minor of the original integer Macaulay matrix over $\mathbb Q$. Consequently **every** monomial in the tested degree belongs to the rational ideal. Equivalently the full integer matrix has zero right kernel, with the empty list as an integral basis and the identity $M[\,]=[\,]$ over $\mathbb Z$. No rational null vectors need reconstruction. A projective solution over any characteristic-zero field contradicts this row-space identity. This argument does not use counts of rational points over a finite field.

[P, X] For II-beta the *uncompressed* matrix has $11\binom{16}{4}=20{,}020$ columns. To check its rank, first quotient by all monomial multiples of the common minors over the prime field. Here is the construction used by the verifier. If $B_d$ is the degree-$d$ quotient, start with $B_0$ of dimension one. Form $B_{d-1}^{\oplus5}$, representing an outer variable times a class of degree $d-1$. Impose $f_i(f_jb)=f_j(f_ib)$ on a basis of $B_{d-2}$, and in degree four also impose the original minors. These are a presentation of $B_d$: stripping the outer variable handles any previously imposed relation and the displayed differences generate all reorderings of a monomial. More formally this is the degree-$d$ free associative presentation by the commutators and the common generators, with a leftmost letter stripped off all relations imposed at earlier degrees; right multiples of a common generator can be moved to the left by commutation. Row reduction now gives the five multiplication maps and a basis in every degree. The quotient dimensions from degree zero through twelve are
$$
1,5,15,35,55,75,95,115,135,155,175,195,215.
$$
In bidegree $(12,10)$ multiply each of the four extra generators by the entire complementary quotient basis and all complementary binary monomials. Full rank $2365=215\cdot11$ exhausts the quotient. Therefore the *uncompressed* integer matrix is full rank after reduction. No assumption about lifting a quotient basis or preservation of its dimension is involved. The largest final dense matrix occupies approximately 55 MiB per copy.

[M] For each mixed system drop **only the coefficient of $t^7$ in (2)**, before passing to minors. Set $f_1=1$ and write the relaxed equation as $K=(1+ut+vt^2)f+wJ^2f$ through degree six. The verifier keeps the opposite state constraints, and requires two distinct quadratic roots in the prime field. These are actual zeros of the relaxed polynomial systems; they are controls on the equations, not tableaux. The final column is the right side minus the left side in degree seven.

| B state | Prime | $(f_1,\ldots,f_5)$ | $(u,v,w)$ | Missing coefficient residual |
|---|---:|---|---|---:|
| I-alpha | 41 | (1,35,13,20,24) | (20,9,11) | 10 |
| I-beta | 29 | (1,4,11,16,5) | (27,21,17) | 6 |
| II-alpha | 31 | (1,10,5,0,13) | (25,26,5) | 22 |
| II-beta | 19 | (1,2,4,17,15) | (9,2,9) | 10 |

[M] As a separate positive control the same four Macaulay rank routines are rerun with only the seventh coefficient of $K$ changed to the planted value, at the corresponding witness prime. All four planted matrices are rank deficient. In I-beta at 29 the true and the planted matrices both have rank 655 out of 715. The altered coefficient has a witness there, but this rank comparison cannot distinguish it. The full-rank certificate for the true matrix uses 1009.

## 5. A consequence for both same-type branches

[P] Fix the three-stage block $Q=10..12$ of one end. The image $W$ of $T_5(9)$ on $Q$ is a plane, since $T_5(12)=0$. If a common invariant line $L$ of the two restricted matrices is chosen as the last stage direction, then the new end is A precisely when $L\subset W$. Indeed the first two local coordinates then give $Q/L$, and the kernel of $W\to Q/L$ is exactly the image of $T_5(11)$. Every such choice is admissible in a generalized tableau. The invariant line has a $C$ eigenvector killed by the nilpotent $A$. The quotient inherits a common triangular flag by projecting the old descending coordinate flag and deleting repetitions. Choose $C$-eigenvector lifts adapted to it, possible since $C$ splits diagonally on each invariant subspace. The new local matrices are strictly lower triangular and diagonal respectively. Block-diagonal change of basis, with $\eta,b$ transformed too, preserves all word pairings and $A\eta=C\eta$. It preserves the opposite type because the first twelve coordinates from the other end are untouched. This is a change of basis within a consecutive block; it does not exchange two stages across a nonzero coupling.

[P] By the mixed exclusion, in A–A **every** admissible line lies in $W$; in B–B **none** does. The latter has an explicit consequence. On $Q$, two type-B tails have independent entries at 10 and 11, and are killed by $Z$. Triangular elimination gives $Z|_Q=0$, hence $A_Q^2=[C_Q,A_Q]=0$ by Section 2. The same holds on $S=13..15$ using the reflected end. Neither $A_Q$ nor $A_S$ vanishes. For example if $A_S=0$, $J U_6(12)\subset U_7(15)$; the two spaces have dimension two and the latter contains $K$ with $K'(0)=1$. Apply reflection for $Q$. Thus each three-stage nilpotent has rank one. If all its nodes coincided then $W$ would intersect its two-dimensional kernel along an admissible line, contrary to type B rigidity. So the nodes on each block consist of a double node carrying a length-two chain and one distinct simple node.

[P] Use bases $g,e,h$ on each block such that $Ag=e,\ Ae=Ah=0$, with $g,e$ at the double node and $h$ at the simple node. Write $\ell$ for a nonzero covector annihilating the plane $W$ on $Q$ and $u$ for a nonzero column annihilated by the corresponding plane of right rows on $S$. Then $\ell(e),\ell(h),g^*(u),h^*(u)$ are all nonzero (the last two use the dual block). On $Q\oplus S$ the only possible nonzero block of $Z$ is its block from $Q$ to $S$. Its kernel contains $W$ and its image lies in the line of $u$. It cannot be zero, since $Z=0$ on all six stages would imply $A^2=0$ there and $J^2 U_5(9)=U_7(15)$, again incompatible with $K$. Consequently that block is $\sigma u\ell$ with $\sigma\ne0$. These equalities use only tails supported from stage 10 and rows ending by stage 15.

[P] Let $H$ denote the block of $A$ from $Q$ to $S$. For $v=e,h$ in $Q$ and $\phi=g^*,h^*$ on $S$, with physical nodes $\lambda,\mu$ respectively,
$$
   (\lambda-\mu)\phi H v=\sigma\,\phi(u)\ell(v)\ne0.
$$
Indeed the off-diagonal block of $Z$ is $A_SH+HA_Q+HC_Q-C_SH$; the first two terms vanish under this test. Thus **the two spectra are disjoint**. All four pairwise node differences used across the cut are invertible. For each left-right eigenspace pair let $\Delta=\lambda-\mu$ and $\mathcal N(B)=A_S B+B A_Q$ on that pair. Since $\mathcal N^3=0$, the complete bridge is
$$
   H_{\mu\lambda}
    =(\Delta^{-1}-\Delta^{-2}\mathcal N+\Delta^{-3}\mathcal N^2)
       (\sigma u_\mu\ell_\lambda).
$$
One may normalize $\ell$ to $(0,1,-1)$ by adding a multiple of $e$ to $g$, scaling the chain and scaling $h$; dually normalize $u$ to $(1,0,-1)^T$. This leaves four nodes and the overall scalar. The argument permits a zero node in either spectrum. [X] A rational example including a zero node checks the inverse formula in the log. It shows that additional conditions beyond this local block are needed.

## 6. A–A with a coupled, repeated middle node

[P] On A–A take left and right quintics $f,g$ from the two lines. The central block is stages 12 and 13. The relation $Zx=0$ forces $(c_{13}-c_{12})a_{13,12}=0$. If the edge vanishes *and* both nodes equal $w$, both $Ax$ and $(C-w)x$ vanish through 13. Since $\dim T_6(13)=1$, $(t-w)f$ and $Jf$ are dependent, which forces a monomial by the lowest-coefficient argument. Thus A1 has two distinct nodes and zero edge. In A2 the node is $w$ on both stages and the edge is nonzero.

[P] Both branches have a useful nonzero scalar. In A1, exchange stages 12 and 13, which is permissible because their coupling vanishes. Neither $T_5(11)$ nor its reflected counterpart changes, and $T_5(12)=0$ in both orders at both ends. Hence the two tail entries on **each** end are nonzero. The four numbers $m_j=B(t^jf,g)$, $0\le j\le3$, are the moments of the two central nodes $l,k$ with two nonzero masses $R,S$. Thus $m_0m_2-m_1^2=RS(l-k)^2\ne0$ even if $m_0=0$. The elementary symmetric functions of the nodes are determined by $m_{j+2}=(l+k)m_{j+1}-lk\,m_j$, $j=0,1$. In A2, writing $y$ for the right tail as a row in physical coordinates, one has
$$
 B(Jf,g)=y_{13}a_{13,12}x_{12}\ne0,\qquad
 w=\frac{B(tJf,g)}{B(Jf,g)} .
$$
This nonvanishing distinguishes an actual coupled block from solutions of the eight homogeneous moment equations below.

[P] There is a similar rank distinction for A1 that is determined entirely by the two nodes. With $G=(t-l)(t-k)$, the four polynomials $Jf,tJf,J^2f,Gf$ are in $U_7(13)$ together with $K$. Indeed $Ax$ vanishes through both middle stages and $G(C)$ vanishes on both. The first three are independent: compare the lowest term to remove $Jf$, then $tJf$ and $J^2f$ are independent by nonmonomiality. If $lk\ne0$, $Gf$ starts a degree earlier than all three, hence the four span $U_7(13)$. If $lk=0$, all four are divisible by $t^2$ and independence would force $K$ to be divisible by $t^2$. Thus dependence at the left end is equivalent to a node at 0, and dependence at the right end to a node at 1. Away from both endpoints the two degree-seven identities have the form $K=eGf+(a+bt)Jf+dJ^2f$ at the left and its reflected version at the right. In particular both polynomials have degree five and nonzero linear coefficient. Normalizing $f_1=g_1=1$ gives $e=1/(lk)$ and the reflected $e'=1/[(1-l)(1-k)]$; the coefficient equations in ascending degree determine both quintics from the two symmetric functions of the nodes and three scalars per end. The final two coefficients at each end and the prefix and middle tests still have to hold.

[P] In A2 the four columns with polynomials
$$
 (t-w)f,\quad t(t-w)f,\quad (t-w)Jf,\quad J^2f
 \tag{3}
$$
vanish through stage 13. The first three assertions use the common node and the support of $x$. The fourth uses that a strictly lower triangular two-stage block has square zero. They belong to $T_7(13)$ of dimension four, together with $K$. If $f_1=0$, all four lie in $t^2P$ and therefore must be dependent. Apply this also on the right with node $1-w$.

[P] Write $m=\operatorname{ord}_0 f$ and $n=\deg f$, so $1\le m<n\le5$. In the dependent case with $w\ne0$, the coefficient of $(t-w)f$ in a relation is zero by the lowest degree. Comparing the next coefficient gives, up to scaling,
$$
 (t-w)(tf-(m+1)Jf)=D J^2f,\qquad D=(n-m)(n+2).
$$
The multiplier of $tf$ cannot be zero, since the other two terms would have different lowest degrees. The value of $D$ follows from the top coefficient. In units of $w$, write $f$ as a multiple of $\sum_{i=m}^n a_i(t/w)^i$, where $a_m=1$. Then
$$
 a_{i+1}=\frac{(i-m)(i+2)-D}{(i+1)(i+1-m)}a_i\qquad(m\le i<n).
$$
If $w=0$, first the possible $tf$ term in a relation is eliminated by the lowest degree. Each index $i$ in the support must then satisfy $b(i+1)(i+2)+d(i+2)+e=0$ for a nonzero triple. Hence $f$ is a multiple of $t^m+r t^n$ with $r\ne0$. These cases cover all dependence in (3), including degree below five.

[P] The central entries of $C-w$ and $A^2$ vanish as operators on the two-stage block. Pairing the two supported tails thus gives eight equations linear in the five coefficients of $g$. Their left arguments, in program order, are
$$
 (t-w)f,\ (t-w)tf,\ (t-w)Jf,\ (t-w)t^2f,\ (t-w)tJf,\
 J^2f,\ tJ^2f,\ J^3f .
$$
The total length never exceeds 13. For example, in the fifth test the block of $(C-w)CA$ is zero; the portions outside stages 12 and 13 drop out by triangularity and the row and column supports. The coefficient of $g_j$ in a test with argument $h$ is $B(h,t^j)$.

[X] For each of the ten pairs $(m,n)$ in each node case, the eight-by-five matrix is univariate. The gcd of its maximal minors after removing factors of the nonzero parameter is an exact necessary condition, and is sufficient just for a nonzero partner vector in these eight equations. The table gives the degree for a nonconstant gcd, “empty” for gcd one, and “all” for an identically rank-deficient matrix. The full rational polynomials are in the log.

| $(m,n)$ | Nonzero node, parameter $w$ | Zero node, parameter $r$ |
|---|---:|---|
| (1,2) | empty | all |
| (1,3) | 5 | empty |
| (1,4) | 10 | $r=-165$ |
| (1,5) | 15 | $r=-165$ |
| (2,3) | empty | all |
| (2,4) | 5 | empty |
| (2,5) | 10 | $r=-110$ |
| (3,4) | empty | all |
| (3,5) | 5 | empty |
| (4,5) | empty | all |

[P, X] Restoring the nonzero coupling cuts the list further. For each nonconstant gcd, factor over $\mathbb Q$ and work in $\mathbb Q[z]/(h)$ for each irreducible factor $h$. The eight-row matrix always has rank four there. Adjoining the row $B(Jf,t^j)$ increases the rank to five except at $w=1$ in the $(1,5)$ case, which is thereby excluded. Each surviving factor therefore has a unique projective $g$, with $B(Jf,g)\ne0$. The program checks both ranks exactly by Euclidean inversion of nonzero pivots in the corresponding number field. In the four “all” cases, $w=0$, $f=t^m+rt^{m+1}$, $r\ne0$. The tests $t^2f,tJf$ span $t^{m+2},t^{m+3}$, so both powers pair to zero with $g$. Using $tf$ also kills $t^{m+1}$. Consequently $B(Jf,g)=0$ and all four cases are excluded. Deleting the single equation $d B(Jf,g)=1$ (the auxiliary $d$ expresses nonvanishing) gives partners again in each of these cases and at the excluded factor $w-1$. This follows from the positive-dimensional kernel before adjoining the row, and the prime-17 witnesses below cover the four consecutive-power cases.

[X] The dependent branch is thus reduced to **ten algebraic orbits** with an end designated as the dependent one. At nonzero node the orbit degrees, in table order, are $1,4$ for $(1,3)$, $10$ for $(1,4)$, $12$ for $(1,5)$, $5$ for $(2,4)$, $10$ for $(2,5)$, and $5$ for $(3,5)$. At node zero there are three rational pairs. The total degree is 50; a pair here is a pair of polynomial lines, not a pair of admissible prefixes.

[M] For every nontrivial gcd test the program prints a nonzero partner modulo 17 after deleting just the first of the eight bilinear equations, and checks that the full matrix was injective at that parameter. For every “all” case it also exhibits a partner satisfying all eight equations. [X] In particular at $w=0$, $f=t+t^2$, the polynomial
$$
  g=(t-16t^2+72t^3-120t^4+66t^5)/66
$$
satisfies all eight equations over $\mathbb Q$. The ranks of the four columns (3), before and after adjoining $K$, are $(3,4)$ on the left and $(4,4)$ on the right. Thus even the two rank conditions involving $K$ and all eight paired moments admit this rational example. For this particular example $B(Jf,g)=0$. It shows that the coupling test is independent of the eight zero moments and the ranks involving $K$.

### Excluding the ten orbits by the openings

[P] At a fixed orbit let $v$ be the quintic of the end being tested, $u$ the partner, and $a$ this end's central node. Use physical coordinates on this end. Set $S_v=\langle v,tv,Jv\rangle$ in $V_6$. These three polynomials are independent since $v$ is nonmonomial. They all vanish through stage 11 as columns, so $S_v=U_6(11)$ by dimension. Write $\pi:V_6\to V_6/S_v$. The opening supplies one more polynomial $h\in U_5(9)$ as follows [Q, part 1, Section 4, “Levels”].
$$
\begin{array}{c|cc}
 &\mathrm I &\mathrm{II}\\ \hline
 q&t^2(t-c)^2&t(t-c)(t-c/2)(t-Y)
\end{array}
\qquad h=Jq\ \text{in alpha},\quad h=(t-X)q\ \text{in beta}.
$$
Here $c$ is the nonzero opening node, $Y$ the second double node in II and $X$ the beta node. The nonzero functional of $R_6(9)$ kills $v,tv,Jv$ and $h,th,Jh$, since all the associated columns vanish through stage 9. In beta it also kills $J^2q$ by the stage-nine identity in Section 3. Hence the vectors $\pi h,\pi(th),\pi(Jh)$ and, in beta, $\pi(J^2q)$ span at most two dimensions. Take their three-by-three minors.

[P] There are just two additional tests, called F4 and F2. If $a_{11,10}=0$, or all of $T_5(9)$ vanishes at 10, then $\pi(Jh)=0$ (F4). Otherwise $Z T_5(9)=0$ at stage 11 forces $c_{10}=c_{11}=G$. Thus $(t-G)h\in S_v$, so $\pi h,\pi(th)$ are dependent (F2). In F2, $J^2h$ vanishes through stage 11, whereas $(t'-(1-a))u$ vanishes through the opposite stage 13. Their physical supports are disjoint, giving the extra equation
$$
 B(J^2h,(t'-(1-a))u)=0 .
$$
Finally, in II the stage-seven functional kills $v$. Add the equation
$$
 \frac{c^5 v(Y)-Y^3(6Y^2-15Yc+10c^2)v(c)}{cY(Y-c)}=0 .
$$
The expression is a polynomial: $v(0)=0$, and the numerator vanishes at $Y=c$. All three denominator factors are nonzero in opening II. No further cancellation is made.

[X] For each of the ten orbits, one of the two ends fails **all eight** opening tests (I or II, alpha or beta, F2 or F4). The following specifies every specialization. The root is the parameter $w$ in the nonzero-node cases and $r$ in the zero-node cases. Left designates the end used to obtain the univariate gcd.

| Node | $(m,n)$ | Factor degree | Prime | Root | End excluded |
|---|---|---:|---:|---:|---|
| nonzero | (1,3) | 1 | 1009 | 505 | right |
| nonzero | (1,3) | 4 | 1009 | 403 | right |
| nonzero | (1,4) | 10 | 1013 | 614 | right |
| nonzero | (1,5) | 12 | 1009 | 500 | left |
| nonzero | (2,4) | 5 | 1009 | 152 | right |
| nonzero | (2,5) | 10 | 1009 | 287 | right |
| nonzero | (3,5) | 5 | 1009 | 577 | right |
| zero | (1,4) | 1 | 1009 | 844 | right |
| zero | (1,5) | 1 | 1009 | 844 | right |
| zero | (2,5) | 1 | 1009 | 899 | right |

[P, X] Here is the lifting argument for these 80 tests. An irreducible factor with a simple root modulo the indicated prime has a degree-one place there (lift the simple root in the local field). The polynomial column specializes integrally and nontrivially. The eight moment rows have rank four both over the number field and at the place, the latter checked by adjoining the coupling row and obtaining rank five while the original has a nonzero kernel vector. Thus the computed modular partner is the reduction of the unique projective partner. Three independent pivot columns in the matrix with rows $v,tv,Jv$ remain independent at the place. Using that very minor defines the quotient projection $\pi$ over the local ring. All fractions used for integration and pairing have unit denominators there.

[P, X] Each free node is a separate binary projective coordinate. In node order $c,Y,X$ (omit absent nodes), homogenize every coefficient of $h$ to multidegree $(2,1,1)$ and every coefficient of $q$ to $(2,1,0)$. The projected vectors inherit those degrees, as do their $t$- and $J$-images. Use the sums of these prescribed degrees for the minors, the degree of $h$ for the F2 pairing, and $(5,3,0)$ for the divided stage-seven equation. These are characteristic-zero degree bounds even if terms disappear after reduction. To verify the last bound, the numerator has degree at most seven in $c$ and five in $Y$; division removes two degrees in each. The code uses the *prescribed* degrees when constructing the Macaulay matrix. A zero equation in the special fibre adds no row. At the reported multidegree the retained generators span every monomial modulo the prime. The same maximal minor is nonzero over the number field. Therefore the equations have no projective zero over any extension of that field. Since the univariate factor is irreducible over $\mathbb Q$, one such place suffices for the whole orbit. In particular accidental degree drops, nodes at infinity in the special fibre and arbitrary characteristic-zero ground fields are covered.

[M] For every one of the 80 certificates the log gives the retained subset of the generators, a generator to delete, and a projective zero of the remaining subset at the stated prime. The retained subset itself has full rank. The program checks that the deleted generator is nonzero at the witness. Indices in this part are zero-based in the list of nonzero specialized generators, and “None” in a node tuple denotes infinity. These are controls on the homogeneous systems. The examples in Section 11 separately control the structural tests on genuine methods.

[P] It follows that in any surviving A2 pair the four columns (3) are independent **at both ends**, hence span $U_7(13)$ at the respective ends. They must generate $K$. In particular $w\ne0,1$, and both quintics have degree five with nonzero linear coefficient. With $f_1=1$, the left equality has the form
$$
 K=(a+bt)(t-w)f+d(t-w)Jf+eJ^2f,\qquad a=-1/w.
$$
For $j=2,\ldots,7$ the coefficient on the right is
$$
 f_j+(a-bw-dw/j)f_{j-1}
       +\bigl(b+d/(j-1)+e/[j(j-1)]\bigr)f_{j-2},
 \quad f_0=f_6=f_7=0 .
$$
The first four equations determine $f_2,\ldots,f_5$ without any additional division. The last two are constraints. At the opposite end use $1-w$ and three more scalars. Thus the two independent-column identities leave **seven scalar parameters** before imposing the opening conditions or the middle moments. This count concerns the parametrization, not the dimension of its solution set.

## 7. Rank of the second-level columns

[P] Every type-A quintic has degree exactly five. Put $V=U_5(9)$ and $S_f=\langle f,tf,Jf\rangle$. The distinguished member $h$ of $V$ in Section 6 has degree five for each of the four states. Either $Jh\in S_f$ (F4) or $(t-G)h\in S_f$ (F2). Each inclusion forces $\deg f\ge5$. The inclusions hold for every member of $V$. We call the case $a_{11,10}\ne0$ with a member of $V$ nonzero at 10 **genuine F2**. All other flags satisfy the F4 inclusion.

[P] In A1 put $L_i=B(t^i,g)$. An $f$ with exponents confined to $m,m+1,m+2$ is impossible, with any central nodes. Indeed the three equations $B(t^{3-d}J^df,g)=0$, $d=1,2,3$, give $L_{i+3}=0$ at each supported $i$. After multiplying the unknowns by $f_i/[(i+1)(i+2)(i+3)]$ the coefficient rows are a basis of quadratics in $i$. At level two the two rows similarly separate the at most two remaining unknowns $L_{i+2}$ (the highest is already zero if the width is two). At level one the remaining moment $L_{m+1}$ vanishes. For width two with the middle exponent absent, $L_{m+3}=0$ already at level three. Thus $B(tf,g)=B(t^2f,g)=0$, contrary to the nonzero moment determinant in Section 6. In particular the only possible valuations are $m=1,2$.

[P, X] Write
$$
 Q_2(f)=\langle f,tf,t^2f,Jf,tJf,J^2f\rangle .
$$
**Whenever the four central columns of Section 6 are independent at this end, $\dim Q_2(f)=6$.** Independence puts $K$ in $Q_2(f)$ and implies $f_1f_5\ne0$. Normalize $f_1=1$. Any dependence has zero coefficient of $f$. If its coefficient of $tf$ is zero, comparison in degree two removes $Jf$. At each supported $i$ the other terms give a quadratic in $i$ after multiplication by $(i+1)(i+2)$. This nonzero quadratic has at most two roots, so $f=t+v t^5$, $v\ne0$. Six-row minors of $[f,Jf,t^2f,tJf,tf,K]$ have gcd $v^2$ up to a constant. Since $t^2f,tJf$ span the contributions of the two exponents at shift two, $K\in Q_2(f)$ would kill these minors.

[P] Otherwise the coefficient of $Jf$ is minus twice the coefficient of $tf$. At shift two, after multiplying by $(i+1)(i+2)$, the coefficient is a quadratic with root 5. Thus $f_{i+1}/f_i$, wherever defined, is $(5-i)$ times an affine function of $i$ divided by $i(i+1)$. More precisely this is a recurrence for $f_{i+1}$ in terms of $f_i$ with nonzero integer denominator, so all five coefficients must be nonzero. Put $s=f_2$, $x=1/s$, and write $f(t)=F(st)/s$. Then $F_1=1$ and
$$
 F_{i+1}=\frac{(5-i)(1+(i-1)r)}{2i(i+1)}F_i,\qquad 1\le i<5.
$$
This allows a constant affine factor. In the scaled coordinate the required polynomial is $K(xt)/x$. The five columns $F,JF,t^2F,tJF,J^2F$ form a basis of $Q_2(F)$. The first two start in different degrees, and the last three are independent by the three quadratic moments in the preceding argument, using indices 1,2,3. In fact their first five coefficient rows are invertible for $r\ne-1$, with determinant $-(r+1)/5760$. The value $r=-1$ gives $F_3=0$, already excluded.

[X] Equate the two augmented minors obtained by adjoining, respectively, coefficient row 6 and row 7 to the first five. Their exact resultant and the gcds at its roots leave just $r=1/d$, $x=-1/(2d)$, $7\le d\le11$. The program checks the roots of every factor and discards only $x=0$ or a vanishing top coefficient. The following are the complete partner kernels for the six A1 moments and for the eight A2 moments away from $w=1$. Entries in the last two columns are the exponents of the spanning monomials.

| $d$ | $f_1,\ldots,f_5$ | A1 | A2 |
|---|---|---|---|
| 7 | $1,-14,56,-84,42$ | 1 | 1 |
| 8 | $1,-16,72,-120,66$ | 1,2 | 2 |
| 9 | $1,-18,90,-165,99$ | 2,3 | 3 |
| 10 | $1,-20,110,-220,143$ | 3,4 | 4 |
| 11 | $1,-22,132,-286,1001/5$ | 4,5 | 5 |

[X, P] For A1 the program reduces the rational moment matrix. For A2 it verifies the indicated column is identically zero and takes the gcd of the four-row minors in the remaining four columns over $\mathbb Q[w]$. These gcds are powers of $w-1$ up to constants. The dependent A2 analysis already excludes $w=1$. Each A1 kernel violates the width condition just proved, and each A2 kernel violates nonmonomiality. As positive controls, keeping the listed monomial while dropping the admissible-partner condition gives exact rational zeros of all the middle moment equations. These tests use only the pairing, the tight tails and $K$.

[P] At a rank-six end some $h\in V$ has nonzero stage 10. Otherwise choose $h$ independent of $f$. Both $Jh$ and $(t-G)h$ lie in $S_f$ with $G=c_{11}$. Write $Jh=a f+b tf+dJf$ and $(t-G)h=a'f+b'tf+d'Jf$. The identity $(t-G)Jh-J^2h=J((t-G)h)$ gives a dependence in $Q_2(f)$ whose coefficients on $t^2f,tf,f$ are $b,a-Gb,-Ga$. They cannot all vanish, since $Jh=dJf$ would make $h$ dependent on $f$. This also proves that at such an end F4 requires $a_{11,10}=0$.

## 8. The A1 case with a central endpoint

[P] Reflect if necessary and write the nodes as $0,k$, $k\ne0$. The arguments in Section 6 imply the column identity
$$
 t(t-k)f=(a+b t)Jf+dJ^2f .
$$
Here and below a formula in polynomials means its column analogue only when the tail argument proves it. Comparing lowest and highest terms gives $a=-k(m+1)$ and $d=7(6-b)$ since $\deg f=5$. In units of $k$, write $f$ up to scale as $F(t/k)$, where
$$
 F_m=1,\qquad
 F_{i+1}=\frac{(i-5)(i+8-b)}{(i+1)(i+1-m)}F_i,\qquad m\le i<5 .
$$
Every coefficient from $m$ to 5 is nonzero by this recurrence. The denominator never involves a node. The parameter $b$ is a scalar local to this formula.

[P, X] **The pair of nodes $\{0,1\}$ is impossible.** Both ends have the displayed shape with $k=1$. Apply the six middle zero moments to each of the three unordered valuation pairs $(1,1),(1,2),(2,2)$ with independent parameters $b,c$. Put $T=m_1(m_0-m_1)$ with $m_i=B(t^if,g)$. For these nodes $T$ is the product of the two nonzero masses. In each case `endpoint_pair.py` obtains six cofactors over $\mathbb Q[b,c]$ and checks after clearing all denominators that their dot product with the moment generators is the target times a nonzero integer, by direct equality in $\mathbb Z[b,c]$. Dropping the mass-product equation $uT=1$ leaves the respective rational zeros $(1,9),(0,10),(1,10)$ of the six moments. This proof covers zero total mass as well. A second exact ideal identity uses only three selected moment rows and the target $F_5G_5T$. For each valuation pair the log also drops one of these three rows at 17 while retaining two nonzero leading coefficients and two nonzero masses.

### The curve and the finite shape tests

[P, X] Henceforth $k\ne0,1$. Use the physical coefficient vector $f_i=k^{5-i}F_i$. The rows of the middle moment matrix for $(a,d)=(0,1),(1,1),(0,2),(1,2),(0,3)$ have entries
$$
 \sum_i f_i\frac{i!(i+d+a)!j!}{(i+d)!(i+d+a+j+1)!},\qquad 1\le j\le5.
$$
Their determinant factors over $\mathbb Q$. After removing $k$ and factors of $F_5$, one factor $P_m(b,k)$ remains. Its total degree and degree in $k$ are both 10 for $m=1$ and both 5 for $m=2$, and its leading coefficient in $k$ is a nonzero integer. `endpoint_opening.py` constructs it from the determinant. Only necessity is used. On the opposite end both reflected nodes are nonzero. Sections 6 and 7 give $g_1g_5\ne0$ and $\dim Q_2(g)=6$.

[P, X] Several left opening tests put $b$ in a finite set. For any monic multiple $H$ of the distinguished opening quintic the following tests are necessary. In I-beta, $H$ has a nonzero double root. In II-beta, $H$ has nonzero roots $c,c/2$. In II-alpha, $H'$ has such roots. They are tested by univariate resultants after dividing out only the known power of $t$ at 0. The program applies all three tests to $F$, and, when $m=1$, to $tF'-F$. It also tests a nonzero double root of $F'$. A zero of any of these necessary resultants is covered even if its two roots or other opening parameters specialize together. In I-alpha, $h$ starts at degree three, unlike $F$ or, when $m=1$, $tF'-F$.

[P, X] If $V=\langle F,v\rangle$ with $v=tF'$ and the left state is II-beta, its distinguished quintic is a linear combination vanishing at $c,c/2$. Thus $F(c/2)v(c)-F(c)v(c/2)=0$. Write $y=Y/c$, where $Y$ is the second nonzero opening node. For both $u=F,v$ one also has $u(yc)-y^3(6y^2-15y+10)u(c)=0$. Eliminate $y$ between the latter equations after dividing by $y^{\operatorname{ord}u}c^{\operatorname{ord}u}(y-1)$, and then eliminate $c$ against the first equation. Here $c,y,y-1$ are nonzero by the opening. All pure $b$ factors are retained unless they force $F_5=0$. The same test applies with $v=(t-1)F'$ for the flag described below.

[P] For $m=1$ in F4, differentiating $Jh\in S_f$ shows $V=\langle F,tF'\rangle$, since every member vanishes at zero and $F'(0)=1$. A distinguished member with zero linear coefficient is proportional to $tF'-F$. The preceding tests therefore exhaust F4 for $m=1$.

[P] In genuine F2, $G=c_{10}=c_{11}$ differs from **both** central nodes. Indeed put either chosen central stage last in the block $10,11,12$ using the A1 exchange. If its node equals $G$, then $Zh=0$ at stage 12 on a member with $h_{10}\ne0$ gives $a_{12,11}a_{11,10}=0$. Thus $e_{11}$ is a common invariant line outside the plane $W$, contrary to Section 5. In particular $G\ne0$. If $m=2$, the inclusion $(t-G)V\subset S_f$ would give $V\subset t^2P$.

[P, Q, X] Here is the valuation-two left-state analysis. It also handles flags where every member vanishes through stage 10. The stage functionals below are those of `realization/one_more/order14_proof/NOTES.md`, Section 4 (the paragraph “Levels”), and `realization/one_more/order14_proof5/NOTES.md`, Section 3.

- In I-alpha the functionals on $V$ include $F_7,\theta F_7,N_9$, where $(\theta F_7)(u)=F_7(tu')$. In opening units $F_7=u'(1)+d u'(0)$, $d\ne0$, and $N_9=u''(1)+d u''(0)+z u'(0)$ up to scale. Applied to $f$ these first force $f'(1)=f''(1)=0$, then $d f''(0)=0$, a contradiction.
- In I-beta and II-alpha, $h$ starts in $t^2P$. If $V$ is not contained in $t^2P$, then $h$ spans its intersection and is proportional to $F$. Otherwise in I-beta consider the restrictions of $F_7,N_9,N_9J$ to powers 2 through 5, at unit opening scale. Their rank must be at most two. The moments $n_2,\ldots,n_6$ of $N_9$ are proportional to the five polynomials of Section 3 (the recurrence with $x=c_8/c_4$). They cannot all vanish. If they did, $N_9$ would be proportional to $u'(0)$ and its representing row would have both products by $A,C$ zero by faithfulness of $R_5(8),R_5(9)$, contrary to minimality. The gcd of the three-row minors of $[j; n_j; n_{j+1}/(j+1)]_{j=2}^5$ is $x^2(x-1)^2$ up to constants. At $x=0$, $n_2\ne0$ and $n_3,\ldots,n_6=0$, contrary to $N_9(f)=0$. At $x=1$ the moments are proportional to $j(j-1)$, so $F'$ has a double nonzero root. In II-alpha write $a=y^3(6y^2-15y+10)$. For $a\ne0$, the restrictions to indices $j=2,3,4,5$ of the three state rows are $y^j-a,j(y^j-a),j(y^{j-1}-a)$. The last two have coefficient determinant $a(1/y-1)$ in $jy^j,j$. The rows therefore span the three sequences $y^j-a,jy^j,j$ (use $y\ne0,1$). They are independent by the invertible confluent Vandermonde matrix for the two distinct nonzero bases $1,y$, using four consecutive indices. This contradicts the two-dimensional kernel required on $t^2P_3$. If $a=0$, $F_7(f)=(\theta F_7)(f)=0$ gives a nonzero double root of $F$.
- In II-beta, $V\subset t^2P$ would force $X=c_8=c_9=0$ from $h=(t-X)q$, since $q$ has a simple root at 0. In this case $u'(0)$ belongs to the annihilator of $V$, which is exactly the image of $R_5(9)$ by its dimension three and faithfulness. The corresponding row $r$ has $rA,rC$ supported through stage 8 (for $rC$ use $c_9=0$). Both act as zero on $V_4$, so both vanish by faithfulness of $R_4(8)$. This contradicts the minimality lemma on a row in an eigenspace of $C$ that kills $A$. Thus $V$ has a member with nonzero linear term, and genuine F2 is impossible here.
- In the remaining II-beta case with $a_{11,10}\ne0$, every member must vanish through 10. Now $Jh,(t-c_{11})h\in S_f$ for every $h\in V$. For a member with linear term this implies $c_{11}=0$. Differentiation of the first inclusion gives $h\in\langle f,(A+Bt)f'\rangle$ for suitable scalars, and the other inclusion gives $t(A+Bt)f'\in S_f$. In units $k=1$, differentiating the displayed equation for $F$ shows $(t^2-t)F'\in S_F$. Also $tF'\notin S_F$: if $tF'=mF+v tF+wJF$, the top coefficient gives $w=-6v$ and the recurrence would be $(i-m)F_i=v(i-6)F_{i-1}/i$ for $i=3,4,5$. Comparing with the displayed recurrence for $F_i$ would require $v=i+7-b$ for all three indices. Consequently $V=\langle F,(t-1)F'\rangle$, already covered by the two-root elimination.
- For II-beta with $a_{11,10}=0$, the left order-six row at stage nine has moments $B(J^2g,t^j)$ with the arguments interpreted by reflection. Indeed $Jg$ vanishes through the opposite stage 13, and its next integral vanishes through 15 since the intervening coupling is $a_{11,10}=0$. The row is nonzero after deleting the endpoint since $J^2g$ is independent of $K$; it acts nontrivially by the six-moment test of Section 2. The exact computation for this case is below.


### The opposite stage-nine row

[P] Number the stages from the opposite, non-endpoint end and use its local coordinate $t'$. The row at stage 11 induced by $Jf$ is nonzero and belongs to $R'_7(11)$, after dropping its first coordinate. In F4 the stage-nine functional is $N=B(J^2f,\cdot)$ up to scale. In genuine F2 it is $N=B((t-z)Jf,\cdot)$, where $z=1-c'_{10}=1-c'_{11}$; this follows by multiplying the stage-11 row by $C'-c'_{11}$. In both assertions the functional is nonzero: the representing polynomial is a nonzero multiple of $t^2$ times a polynomial, so cannot span the line of $K$, the kernel on $V_6$. Coordinates at the reflected zero endpoint do not contribute. These are the only flags to consider here by the rank-six result. In genuine F2 one also has the rank condition
$$
 \operatorname{rank}\,[N,\ N(t'\,\cdot),\ N(J\,\cdot),\ B(J^3f,\cdot)]_{V_5}\le3 .
$$
The first three rows kill the right plane $U'_5(9)$. The last row kills it because $J^2U'_5(9)$ vanishes through stage 11 and $Jf$ through the opposite 13. The polynomial operations are adjoint under $B$ by the beta integral.

[X] For F4 and the first three states, substitute the moments of $N$ into the identities of Section 3. For each identity take the resultant in $k$ with $P_m$. The gcds in $b$ leave only integer boundary parameters listed in the log. For II-beta F4, use the four equations in the additional variable $X$ of Section 3. Resultants of pairs in $X$, followed by norms across $P_m$ in $k$, give two necessary univariate equations.

[P, X] In I-alpha F2 put $n_j=B((t-z)Jf,t'^j)$, $j=3,\ldots,6$. The differences of consecutive normalized moments $n_j/[j(j-1)]$ after scaling the preceding one by the opening node $c$ must vanish. They are linear in $z$; take the two-row minors of their coefficient matrix. The distinguished $h=J[t'^2(t'-c)^2]$ also gives $B(J^4 f,t'^2(t'-c)^2)=0$ from the fourth row of the rank condition. For I-beta and II-alpha F2 use instead the two state relations of degrees three and four, together with the four-row minors just proved. All are polynomial equations in $b,k,z$ (in I-alpha the final variable is $c$). Eliminate the final variable in pairs, and then $k$ against $P_m$. These tests exclude the first three opposite states in F2. All four opposite states in F4 are excluded.

[X] The integer norm verifier computes an exact resultant in the third variable with FLINT. For polynomials $P(b,k),R(b,k)$ of total degrees $d,e$, respectively, $\operatorname{Res}_k(P,R)$ has degree at most $de$ in $b$. This follows from the two homogeneities and the index weight in the Sylvester determinant, giving the bound $d\deg_k R+e\deg_k P-(\deg_k P)(\deg_k R)\le de$. It interpolates at $de+1$ distinct integers over $\mathbb Q$. If a specialized leading coefficient vanishes, it restores the fixed-degree Sylvester determinant, including its sign; if both leading coefficients vanish the determinant is zero. It then divides out integer factors $b-i$ separately over $\mathbb Z$ and takes a primitive part. For the two residual equations the modular gcd is 1 at 1009, with exact degree of the first residual retained modulo 1009. Gauss's lemma implies their gcd over $\mathbb Q$ is 1 as well. One cannot draw this conclusion from emptiness of a point search. Integer factors divided out in this calculation are either incompatible with $F_5\ne0$ or are sent to the finite orbit tests. The logs give multiplicities, degrees and deletion controls. The local coordinates in the univariate computations are finite at every admissible method.

[X] For the valuation-two II-beta F4 test at the left end, take the signed four-row cofactors of the first four chosen moment rows on $f$ to get the partner $g$. Strip the common polynomial factor. If the resulting vector is zero at a pair on $P_2$, then $b$ is in the gcd of the five coefficient norms against $P_2$; this gives one degree-14 factor besides integer factors. Include it before using the cofactor chart. On the chart substitute $B(J^2g,t^j)$ into the II-beta equations, take the first norm as above, and divide out the known factors exactly. The remaining primitive polynomial has degree 15 and its allowable irreducible factor has degree three. All these shapes are checked at the opposite end. This covers the last valuation-two case without assuming that an order-six row has nonzero weight at any particular node.

### Genuine F2 at the endpoint end, valuation one

[P] Take $F$ in units of the nonzero central node. If the distinguished quintic $h$ starts in $t^2P$, then $(t-G)h\in S_F$ is a combination of $tF,JF$. In I-alpha it starts at degree three and that combination must be proportional to $tF-2JF$. Its quotient by $t^3$ is cubic, with roots $G$ and the two roots $u,v$ of $6t^2-15ct+10c^2$. Thus $4(u+v)^2=15uv$. The resultant of the cubic and this equation expressed in its remaining root restricts $b$ to a cubic.

[P, X] In I-beta, $h=(t-X)t^2(t-c)^2$. If $F$ and $JF$ have a common nonzero root, the univariate resultant gives finitely many $b$, treated separately. Otherwise the unique combination of $tF,JF$ vanishing at $c$ is
$$
 L(t)= JF(c)\, tF(t)-cF(c)JF(t).
$$
The double root requires $L'(c)=0$, and $X$ is a root of the quotient of $L/t^2$ by $(t-c)^2$, including when $X=c$. To construct the polynomial test for $X$ subtract the value and first Taylor term before dividing. The stage-seven derivative coefficient equals $-F'(c)$ as $F_1=1$. Two sequences starting at degree one with values $1,0$, respectively, satisfy $u_{i+1}=Xu_i$ and $v_{i+1}=Xv_i+ic^{i-1}-[i=1]F'(c)$. The stage-nine moment row is a nonzero linear combination of these sequences by the beta recursion, also when $X=0$ or the proportionality to the stage-seven row is zero. It kills $F,JF,J^2q$. The minor on $F,JF$ gives no condition here. Take the minor on $F,J^2q$, eliminate $X$ with the quadratic quotient and eliminate $c$ with the double-root equation. The univariate residual contributes a factor of degree 15 after the earlier exceptions.

[P, X] In II-alpha, put $y=Y/c$, $a=y^3(6y^2-15y+10)$, and $E=(F(cy)-aF(c))/(cy(y-1))$. Both $E$ and $\partial_cE$ vanish, by the state-seven and Euler derivative rows. Hence the resultant in $y$ vanishes. With $h=J[t(t-c)(t-c/2)(t-cy)]$, the coefficient matrix of $h,th,tF,JF$ must have rank at most three. Use two of its minors, on degrees $2,3,4,5$ and $2,3,4,6$. Eliminate $y$ using $E$ for each minor and then $c$ with the first resultant. Their gcd gives the finite additional shapes checked in the log. Every pure $b$ factor and every possible degree drop in these eliminations is included unless it contradicts a previously proved nonzero factor.


[P, X] In II-beta F2, write the opening nodes $c,Y,X$ in units of the nonzero central node, and keep $G$ for the genuine F2 double node. The polynomial
$$
 (t-G)h=(t-G)(t-X)t(t-c)(t-c/2)(t-Y)
$$
belongs to $S_F$. Outside the finite shape tests, $F$ has only simple nonzero roots apart from its simple root at 0, $F$ and $JF$ have no common nonzero root, and $F(c),F(c/2)$ cannot both vanish. Evaluation at $c,c/2$ on the three generators of $S_F$ has rank two. If the two values of $F$ are nonzero, use the first two generators $F,tF$. If one vanishes, $JF$ is nonzero there and $F$ nonzero at the other node. Thus the coefficient vector of $(t-G)h$ is proportional to the cross product of the two evaluation rows. Divide its polynomial by the monic polynomial $t(t-c)(t-c/2)$. The result $D(t)$ is cubic at an admissible point and has roots $Y,X,G$, counted with multiplicity. The content removed from this cubic must be nonzero at a method because the original cross product gives a nonzero degree-six polynomial. The equation $F(Y)=aF(c)$, $a=(Y/c)^3(6(Y/c)^2-15Y/c+10)$, gives a second polynomial $E(Y)$ after dividing by $Yc(Y-c)$. Its coefficients have no common zero at an admissible point: with $F_1=1$, the un-divided equation has linear coefficient $c^5$. The resultant of $D,E$ in $Y$ has two factors, of degrees $(4,4)$ and $(21,21)$ in $(c,b)$. The quartic is proportional to $F(c)/c$.

[P, X] **The quartic component is excluded.** If $F(c)=0$, the coefficient of $JF$ in $(t-G)h$ vanishes. Since $F(c/2)\ne0$, $(t-G)h$ is proportional to $(t-c/2)F$. Therefore the four distinct nonzero roots of $F/t$ are $c,Y,X,G$. At these distinct nodes the beta moment recurrence gives the two possible functionals $u(X)$ and $(c-X)u(Y)-a(Y-X)u(c)$ up to span: their products by $t-X$ are zero and a nonzero multiple of $F_7$, respectively. The nonzero row $N_9$ kills $JF,J^2q$, $q=t(t-c)(t-c/2)(t-Y)$. Thus the determinant of these two functionals on those polynomials vanishes. To test all assignments at once, take scaled reciprocal roots $U,V,W$ for $c,Y,X$. The polynomial $H(U)=\sum_{i=1}^5 F_i L^{i-1}U^{5-i}$ is monic and integral for the common denominator $L$ used in the program. The ordered-root equations are $H(U)$, $H_3(V)=(H(V)-H(U))/(V-U)$, and $H_2(W)=(H_3(W)-H_3(V))/(W-V)$. All are monic in their indicated variables. Take the numerator of the determinant in $U,V,W$, cancel only nonzero root differences, and take successive resultants in $W,V,U$. Before each resultant reduce by the remaining monic equations; this preserves the norm because the resultant with a monic polynomial is the product of evaluations at its roots. The admissible irreducible factors of the resulting polynomial in $b$ have degrees $1,1,1,5,42$. The opposite prefix tests exclude them.

### Checking the finite orbits

[X] For every retained irreducible shape factor $a(b)$ take $\operatorname{Res}_b(a,P_m)$ and factor over $\mathbb Q$. The scalar $k$ is nonzero and $k=1$ was already excluded. For each remaining factor $H(k)$ the program checks its multiplicity is one or $a$ is linear. In the first case a root of $H$ has exactly one associated root of $a$, because the resultant is the product of $P_m(\beta,k)$ over the distinct roots of $a$, up to a nonzero constant. Therefore the compatible pair is one orbit. For a linear $a$ that conclusion holds without the multiplicity condition.

[P, X] Choose a prime and a simple root of $H$ at which $a$ has unit leading coefficient and a simple root $B$. The program checks $\gcd(a(b),P_m(b,k))$ at the reduced $k$ is linear in $b$ and that $B$ is the common root. Lifting the simple root of $H$ and using integrality of $b$ therefore gives this specialization of the compatible pair. At the place the six moment rows have rank four, and their kernel gives $g$. If the rank were higher in characteristic zero, there would already be no partner; otherwise a unit four-row minor makes the normalized kernel specialize correctly. The eight opening tests of Section 6 now apply to the opposite end. For F2 replace the extra row there by $B(J^2h,JF_{\rm phys})=0$ with the physical endpoint polynomial, since $JF_{\rm phys}$ vanishes through 13. The prespecified projective degree bounds, full-rank lifting and per-system one-equation deletion controls are as in Section 6. The run excludes **43 Galois orbits** in this step: 23 with $m=1$ (sum of degrees 1129) and 20 with $m=2$ (sum of degrees 242). The largest degree is 420. These are orbits of the finite shape tests, before the last open component. In particular, the finite-field step proves exclusions over every characteristic-zero extension. The 19-stage and 25-stage controls below use the actual cut dimensions of those tableaux.

### The finite system at one endpoint

[P, X] Here is the remaining system on the degree-$(21,21)$ component. Let $P_{21}(b,c)$ be the primitive irreducible factor just derived. Put
$$
 D_Y(X)=\frac{D(X)-D(Y)}{X-Y},\qquad q(t)=t(t-c)(t-c/2)(t-Y),\qquad v=J^2q .
$$
On polynomials $u$ vanishing at zero use the two functionals
$$
 A(u)=u(X)/X,\qquad
 H(u)=c^5\frac{u(Y)-u(X)}{Y-X}
       -c^5 a\frac{u(c)-u(X)}{c-X}.
$$
All three quotients are polynomial divided differences, including $X=0$, $X=Y$ and $X=c$. Multiplying their arguments by $t-X$ gives zero and $c^5F_7$, respectively, on $V_5$. By the beta recurrence these functionals span the allowed stage-nine moments through weight six: the free first moment is supplied by $A$, and the other five moments follow successively. Thus
$$
 D(Y)=E(Y)=D_Y(X)=0,\qquad
 \Delta=A(F)H(v)-A(v)H(F)=0.
$$
This uses $N_9(F)=N_9(J^2q)=0$. The divisibility of the cubic by $(t-Y)(t-X)$ ensures $D_Y(X)=0$ even at repeated roots. Let $R=\operatorname{Res}_Y(D(Y),\operatorname{Res}_X(D_Y(X),\Delta))$. The program clears only rational constants in these generators.

[X] **The admissible shape set is finite.** At $b=2,c=761$ modulo 1009, $P_{21}=0$ and $R\ne0$. The check evaluates the nested resultants by univariate polynomial operations. It retains the degrees three for $D$, two for $D_Y$ in $X$, and four for $\Delta$ in $X$. Any drop in the $Y$-degree of the inner resultant affects the outer Sylvester determinant only by a nonzero power of the cubic's leading coefficient. Thus the primitive $P_{21}$ does not divide $R$ over $\mathbb Q$, by Gauss's lemma. Irreducibility over $\mathbb Q$ suffices: a common absolute factor would give a common rational factor by taking its conjugates. Hence $\operatorname{Res}_c(P_{21},R)$ is nonzero.

[P, X] The polynomial $H(b)=\operatorname{Res}_c(P_{21},R)$ has **degree exactly 5418**. To verify the upper bound, give the variables integer weights, and take the maximum monomial weight of a polynomial. For elimination in variable $v$ of weight $w$, with degrees $m,n$ and weights $A,B$ of the two inputs, the resultant has weight at most $nA+mB-mnw$. This follows term by term from the Sylvester determinant. The program uses the exact supports of the four inputs. It obtains $\deg_Y\operatorname{Res}_X(D_Y,\Delta)\le18$, $\deg_c R\le228$ and $\max_{c^i b^j\in R}(j-i)\le30$. For an unspecified intermediate degree between 0 and 18 the program maximizes the bound over that interval. The maximum of $j-i$ is zero on $P_{21}$, of degree 21 in $c$. Giving $c$ weight $-1$ and $b$ weight 1 in the final resultant therefore bounds $\deg H$ by $21(30+228)$. At 65521 the degrees in the eliminated variables attain $(2,4)$, $(3,18)$ and $(21,228)$ successively. All three fixed-degree resultants consequently commute with reduction. The polynomial interpolated there has degree 5418, proving equality over $\mathbb Q$. The interpolation uses the separate degree bounds before evaluation and the fixed-degree leading-coefficient corrections at each sample.

[P, X] Four inadmissible values of $b$ already account for at least **2810** degrees. The following lower bounds for the exponents in $H$ are computed over $\mathbb Q$.

| $b$ | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|
| Exponent at least | 540 | 1258 | 746 | 266 |

[P] Here is a way to prove these divisibilities without expanding $H$. At $b=j+u$, compute the exact $u$-order of each nonzero coefficient of each input as a polynomial in $X,Y,c$. Replace the coefficient by an independent indeterminate times that power of $u$. In the universal Sylvester polynomial these monomial substitutions preserve every possible monomial in the indeterminates, so the generic $u$-order is a lower bound after restoring the original coefficients. In detail, collect the universal polynomial in distinct coefficient monomials first, with integer coefficients. Their minimum weighted degree cannot decrease when the coefficients are replaced by series of the prescribed orders.

[P] Compute this generic order by applying the product formula for the resultant three times. If the coefficient orders of $P(v)=\sum a_i v^i$ are $s_i$, its root valuations are the negative slopes of the lower convex hull of $(i,s_i)$ repeated according to horizontal length. This follows by factoring into linear terms over an algebraic closure of the valued field: the minimum of $s_i+i\lambda$ is additive under multiplication, since the products of the least-weight terms are nonzero in the associated graded ring. For $Q$ of fixed degree $n$, the order of $\operatorname{Res}_v(P,Q)$ is $n s_{\deg P}$ plus the sum of the orders of $Q$ at those roots. Apply this first to $P_{21}$ in $c$, then to $D$ in $Y$ at each $c$-valuation, then to the divided cubic in $X$ at each $(c,Y)$-valuation. At an $X$-valuation use the minimum term weight of $\Delta$. The indeterminates for the four inputs are disjoint. At each level the next polynomial thus has independent coefficient parameters, so terms attaining the same value do not cancel at a root of the preceding polynomial. The first three product-formula degrees are $228,18,4$. This argument also counts roots with negative valuation and charges the leading-coefficient factor each time. Each of the four listed integers forces $F_5=0$ by the recurrence. The remaining necessary equation in $b$ has degree **at most 2608**, before taking a squarefree part.

[M] At $(b,c,Y,X)=(2,761,843,960)$ modulo 1009, deleting only $\Delta$ leaves a zero of the four opening-shape equations, with $\Delta\ne0$. The squarefree layer of multiplicity one of $H$ modulo 65521 has degree 438. The other layers are in the log. These modular layers do not give the number of admissible roots over characteristic zero.

[P] For each candidate $b$, $P_1(b,k)=0$ leaves at most ten physical central nodes. There is at most one admissible projective $g$ for each $(b,k)$. Indeed $Q_2(f)$ has rank five by the five independent columns in Section 7 and the endpoint relation. If $K\in Q_2(f)$, the five rational shapes of Section 7 already exclude a partner. Otherwise its five rows on $V_6$ have full rank since the pairing kernel is exactly $\langle K\rangle$. The middle zero moments say that $Jg$ annihilates $Q_2(f)$ (move $J$ across $B$ and use $Jt=tJ-J^2$). This leaves a line for $Jg$, and $J$ is injective. In particular there are at most 26,080 candidate polynomial pairs over an algebraic closure, counted before imposing the two prefix tests. [Q, X] The [branch 1 certificate](../../realization/one_more/order14_24_branches/NOTES.md) subsequently excludes this finite set using saturated elimination and both prefix tests.


## 9. A boundary restriction for B–B

[P] Choose the order of the right three-stage block $S$ so its first two nodes are the double-chain input and the simple node (physical nodes $y,z$) and its last is the chain output at $y$. The only internal edge is the normalized edge $13\to15$. This ordering is allowed by Section 5. Then **$a_{16,15}\ne0$ and $c_{16}\ne y$**. Reflection gives the same condition at the other end. In particular the double node of a B block differs from the stage-nine node adjoining that block, without any condition on the opening parameters.

[P] Set $U=T_6(12)$ and use a basis whose two entries at stages 13,14 are the standard basis entries in order; this is possible since $T_6(14)=0$. Write $W$ for the two columns as a column of components, $D=\mathrm{diag}(y,z)$. The seven columns $K,W,CW,AW$ lie in $T_7(12)$ of dimension five; here $K$ denotes its end column. A relation is determined by its two coefficients on $CW$: if these vanish, stages 13,14 force the coefficients on $W$ to vanish, and no nonzero $J$-image of $U$ is a multiple of $K$ by the linear coefficient and polynomial uniqueness. Consequently there are identities
$$
 (C-D)W=M AW+vK,\qquad (C-D)AW=(I+M)A^2W .
$$
For the second, $ZW=0$: on $S$ this follows from $Z|_S=0$, and beyond 15 a defect of length 8 annihilates $\widehat E_5$. Its last nine coordinates then vanish since the reflected prefix rank at stage 9 is $11-2=9$. Now multiply the first identity by $A$ and use $AK=0$. At stage 15 the first component gives $M_{11}=0$.

[P] If $(y-c_{16})a_{16,15}=0$, then $ZAW$ vanishes through 16. Indeed $AW$ starts at 15 and $Z_{16,15}=(y-c_{16})a_{16,15}$. The defect of length 9 annihilates $\widehat E_4$, whose last eight columns have rank eight by $\dim E'_4=8$ and $T'_4(8)=0$ in a non-gamma opening. Thus $ZAW=0$ globally. Let $j$ be the first stage with $A^2W_j\ne0$. It exists: for nonzero $w\in U$ with polynomial $f$, $J^2f=t^3p$, $\deg p\le5$, has a nonzero pairing against $P_5$ by the nonsingular rational Gram matrix for weight $t^3$. These tests have total length 13. Before $j$ the second displayed identity puts every nonzero $AW_i$ on the coordinate line of its node $y$ or $z$. For any such $i<j$, the first identity gives $M_{dd}=0$ on that line, since $K_i=0$ there. At $j$, $ZAW=0$ and $A^3W_j=0$ imply the sum $A^2W_j=\sum_{i<j}a_{ji}AW_i$ is an eigenvector of $D$ at node $c_j$. Its nonzero coordinate must have occurred previously, so its diagonal entry of $M$ is zero. In that coordinate the second identity at $j$ reads $0=(A^2W_j)_d$, a contradiction. This establishes both nonvanishings. It is the chain argument of the order-16 proof with the two order-14 prefix ranks supplied explicitly.



### Both adjacent nodes and a scalar equation for the plane

[P] In fact $M_{21}\ne0$ and $c_{16}\notin\{y,z\}$. Write $W_y,W_z$ for the two components. Although $ZAW_y$ has a nonzero entry at 16, **$ZAW_z=0$ globally**. Indeed $AW_z$ vanishes through 15 since its entry at 13 before applying $A$ is zero, and $A|_S$ has only the internal edge $13\to15$. Hence $ZAW_z$ vanishes through 16 and the same opposite $E_4$ test kills its last eight entries.

[P] Suppose $M_{21}=0$. Let $j$ be the first nonzero entry of $A^2W_z$, which exists by the Gram argument above. The second component of the second identity gives $(C-z)AW_z=(1+M_{22})A^2W_z$. Before $j$ every nonzero entry of $AW_z$ is consequently at node $z$. There is at least one such entry since $A^2W_z$ is nonzero at $j$. There $K$ vanishes by support, and the first identity gives $M_{22}=0$. At $j$ the three terms of $ZAW_z=0$ give $0=(z-c_j)(A^2W_z)_j$, so $c_j=z$. The second identity at $j$ would give $1+M_{22}=0$, a contradiction. At stage 16 write $A^2W=(r,0)^T$ with $r\ne0$ by the preceding boundary lemma and the nonzero normalized edge. The two components of the second identity here are
$$
(c_{16}-y)(AW_y)_{16}=r,\qquad
(c_{16}-z)(AW_z)_{16}=M_{21}r .
$$
Both products are nonzero. At stage 15 the first identity also gives $(y-z)(W_z)_{15}=M_{21}(AW_y)_{15}\ne0$. All conclusions apply after reflection.

[P] Let $f$ be the polynomial of $W_z$. Its projective class is determined by the opposite stage-nine functional $N$ through $N(u)=B(Jf,u)$, up to a common normalization. Indeed $AW_z$ belongs to $T_7(15)$ and is nonzero at 16. Dropping its last physical coordinate gives the required nonzero row in $R'_6(9)$. The map $f\mapsto B(Jf,\cdot)|_{V_6}$ is invertible on $V_6$: the only kernel on $V_7$ is $\langle K\rangle$ and $Jf$ has zero linear coefficient. Its rational matrix has entries $i!j!/(i+j+2)!$ for $1\le i,j\le6$.

[P] The whole plane $U$ can now be written using this $f$ and three scalars $y,z,s$. Set $s=1-M_{22}$, normalize $K'(0)=1$, and put
$$
u=(t-z)f'+s f+z f'(0)K',\qquad P=(t-y)u+y u'(0)K .
$$
Then $U$ has polynomial image $\langle f,u\rangle$ with $f,u$ independent, and **$P$ is proportional to $Jf$**, allowing $P=0$. To see this, differentiate the second component of the first identity. Its coefficient of $K$ before differentiation is $-zf'(0)$ by its linear term. Thus $u=M_{21}f_y$, where $f_y$ is the polynomial of $W_y$. The first component, using $M_{11}=0$, gives $(t-y)u=M_{21}M_{12}Jf+M_{21}v_yK$ with $M_{21}v_y=-y u'(0)$ by its linear term. Independence follows from $M_{21}\ne0$ and exhaustion of $F_6$ before the cut. Equating the two-by-two minors of the coefficient columns of $P,Jf$ in degrees 2 through 7 expresses this condition with no division by $y,z$, any moment, or any coefficient of $f$.

[P] In each of the seven B–B pairs, form these two planes from the two state rows, one in each local time. For $a$ in the displayed basis of the first plane and $d$ in that of the second, all twelve equations $B(a,d)=B(ta,d)=B(Ja,d)=0$ must hold. The two tails have disjoint physical supports, applying $C$ or $A$ to the column preserves its support on stages 13 through 24, and the total lengths are at most 13. This gives equations for a simultaneous test involving just the two stage-nine functionals and three scalars per end. Neither independence nor the disjointness of the two spectra may be dropped in interpreting a zero as a possible pair. These are necessary conditions. Their compatibility for the seven pairs is open. The finiteness and component tests appear in the [B–B supplement](bb/README.md).

[P] There is a smaller form for the two-end calculation. Put
$$
D_z f=(t-z)f'+z f'(0)K'.
$$
The plane is already $\langle f,D_z f\rangle$. Thus only the **simple node** $z$ enters its pairing with the opposite plane. Write $v=D_zf$. The six coefficient rows, in degrees 2 through 7, of
$$
 tv+y\bigl(v'(0)K-v\bigr)+s\,tf+ys\bigl(f'(0)K-f\bigr)-\beta Jf=0
$$
are the full scalar condition from this end. Their unknown vector is $(1,y,s,ys,\beta)$. It remains valid at zero nodes and when the matrix drops rank. Writing $g,w$ for the corresponding polynomial and simple node at the other end, just **nine** of the twelve mutual equations suffice. Keep the eight moments with multipliers $1,t$ on the two bases and the single moment $B(Jf,g)$. In fact $JD_z f=(t-z)f-Jf+zf'(0)K$, and $K$ kills $V_6$. Use this identity on either side, and $B(Ja,d)=B(a,Jd)$, to recover the three omitted moments. Each of the nine retained equations is linear in $(1,z,w,zw)$. The file `boundary_pencil.py` builds the two coefficient matrices directly from $f,g$.

[P] The four different physical bridge nodes give more information before solving either matrix. All polynomials here vanish at zero. Integration by parts gives $B(f',g)=B(f,g')$ and $B(K',g)=\kappa g'(0)$, where $\kappa=B(K,1)=1/56$. The second equality uses $g'-g'(0)\in V_5$. Set
$$
E=B(f',g),\quad F=B(tf',g),\quad h=\kappa f'(0)g'(0),\quad H=E-h .
$$
Since $B(f,g)=0$, the equations $B(D_zf,g)=B(f,D_w g)=0$ are exactly $F=zH$, $E-F=wH$. Disjointness of the spectra gives $1-z-w\ne0$, hence $(1-z-w)H=-h$. If $h\ne0$ both simple nodes are fixed by the two state rows:
$$ z=F/H,\qquad w=(E-F)/H . $$
If $h=0$, the equations instead force $E=F=0$. They also force $B(t^2 f',g)=0$ from $B(tD_zf,g)=0$, since $B(tK',g)=B(K,(1-t)g'-g)=\kappa g'(0)$. This treats the singular case without a division. More generally, with $u=D_z f+s f$, the local scalar identity differentiated gives $D_y u=\beta f-u$. Both $D_z f$ and $D_y u$ therefore belong to the plane. Choosing either basis element $a$ with its node $\lambda\in\{z,y\}$ and either opposite basis element $d$ with its node $\mu$, the same integration by parts gives the four entries
$$
 (1-\lambda-\mu)\bigl(B(a',d)-\kappa a'(0)d'(0)\bigr)=-\kappa a'(0)d'(0).
$$
All four factors on the left multiplying the parentheses are nonzero by the six-stage bridge argument. These identities give direct tests even when an individual derivative at zero vanishes.

[P] **All four of the endpoint derivatives in this last matrix are nonzero.** First observe that $U$ is exactly the annihilator in $V_6$ of $U'+JU'$ under $B$. Indeed the four columns of $U',JU'$ are independent modulo $K$: the two entries at the uncoupled input and simple stages force the coefficients on $U'$ to vanish, and no nonzero element of $JU'$ has polynomial proportional to $K$ since $K'(0)=1$. Polynomial identification on this tail is injective. The four resulting functionals on $V_6$ are independent by the kernel computation in Section 1. Their common kernel has dimension two and contains $U$ by the mutual moments.

[P] Suppose one of the node basis elements $a$ at the left has $a'(0)=0$. The four-entry formula and spectral disjointness imply $B(a',d)=0$ for each opposite basis element $d$. Also $B(a',Jd)=B(a,d)=0$. Since $a'\in V_6$, the preceding annihilator identity puts $a'$ in $U$. The elements $a,a'$ are independent by their degrees, so they span $U$. Now $D_\lambda a\in U$ gives $ta'\in U$. In $ta'=A a+B a'$ the lowest power forces $B=0$; coefficient comparison in characteristic zero then forces $a$ to be a monomial. Thus $U$ contains both $t^{m-1}$ and $t^m$ with $2\le m\le6$.

[P] These two monomials cannot occur together. Let $x,v\in T_6(12)$ represent them with the listed normalizations. Since $F_7$ is exhausted at 10, $Cx=v$ and $Cv=(m+1)Av$ as stage columns. At the first nonzero entry of $v$, the first identity gives a nonzero node and the second gives node zero. This contradiction applies to either basis element and, by reflection, to the other end. In particular $h,H\ne0$ in the formulas recovering the two simple nodes.

[P] **The two projective stage-nine rows determine all four bridge nodes and both planes.** Compute $f,g$ by the six-moment inverse; compute $z,w$ from $E,F,H$. In the resulting plane bases $(f,D_z f)$ and $(g,D_w g)$ form the two-by-two matrices
$$
\mathcal H_{ij}=B(a_i',d_j)-\kappa a_i'(0)d_j'(0),\qquad
\mathcal T_{ij}=B(ta_i',d_j).
$$
In the node bases the four-entry formula expresses $\mathcal H$ as an invertibly row- and column-scaled matrix with entries $1/(1-\lambda_i-\mu_j)$. Its determinant is nonzero: putting it over its common denominator leaves, up to sign, $(\lambda_1-\lambda_2)(\mu_1-\mu_2)$. Hence $\mathcal H$ is invertible also in the computed bases. In node bases $\mathcal T=\operatorname{diag}(z,y)\mathcal H$ because $B(D_\lambda a,d)=0$. Thus $L=\mathcal T\mathcal H^{-1}$, in the computed bases, has first row $(z,0)$ and second row $(\ell,y)$. The second node is $y=L_{22}$ and its eigenvector in the plane is $u=D_z f+s f$ with $s=\ell/(y-z)$. Interchanging the ends recovers the other double node and eigenvector. Independent rescalings of $N,N'$ only rescale the corresponding plane bases. Every denominator used here has just been proved nonzero for a method.

[P] This reduces the seven B–B tests to equations in the state rows alone. Use the state equations of Section 3 at both ends, the nine mutual equations, the five-column coefficient equations above with the reconstructed $y,z,s$, and require the recovered rows, nodes and planes to satisfy the established nonvanishings. The remaining scalar $\beta$ can be removed by taking minors against $Jf\ne0$. These conditions are necessary; no dimension or emptiness assertion for their common zeros is made here. In particular, vanishing derivatives do not require a separate unresolved system.

[P] **A one-end parametrization is smaller still.** Start with a single admissible stage-nine functional, recover $f$, and vary $z$. For $v=D_zf$ the opposite plane is exactly the kernel in $V_6$ of the four moment rows
$$
 B(f,\cdot),\quad B(tf,\cdot),\quad B(Jf,\cdot),\quad B(v,\cdot).
$$
Indeed $U'=\operatorname{Ann}_{V_6}(U+JU)$, proved above with the roles exchanged, and $Jv=(t-z)f-Jf+zf'(0)K$. This changes one row by a unit coefficient and terms in the other rows or the pairing kernel. In any basis of this two-dimensional kernel, compute $\mathcal H,\mathcal T$ in opposite order to recover the opposite node operator. Its two different eigenvalues give just **two choices** for the opposite simple node; its eigenline determines the opposite $g$ and hence the other stage-nine functional by the six-moment matrix. No normalization of a particular coefficient is required. The same computation in the original order gives the double node $y$ and the scalar $s$. A rank failure in the displayed four rows or a singular $\mathcal H$ excludes the parameters by the preceding proofs. The local condition itself requires each five-row minor of its six-by-five matrix to vanish; for fixed $f$ these are at most quadratic in $z$ since only the first two columns depend on $z$. Identically vanishing minors can be handled by retaining $z$ and the full equality.

[P, Q] Thus for each of the seven remaining state pairs one may vary at most **four continuous parameters** and use a quadratic eigenvalue equation. The [normalized bridge analysis](bb/README.md) proves finiteness for six pairs. The [first-pivot certificate](bb/first-pivot-proof.md) proves it for the seventh. For the preliminary parameter count use the stage identities of Section 3. In alpha, fixing the scale and the stage-seven shape fixes $N(J\cdot)$ up to scale, leaving at most a projective line for $N$ on $V_6$. In beta there are at most three node or shape parameters, including $X$. For fixed parameters the recurrence $N((t-X)\cdot)\propto F_7$ leaves at most a projective line. The additional equation $N(J^2q)=0$ cuts it to a point unless both coefficients vanish. On the homogeneous moment sequence $n_j=X^{j-1}$ its coefficient is $(J^2q)(X)/X$, interpreted polynomially also at zero. For each fixed opening this is a nonzero polynomial of degree five in $X$, since $q$ is monic quartic. There are only finitely many exceptional $X$ there, even when a whole projective line remains. This proves the three-parameter bound for the state row including those exceptions. The fourth parameter is $z$. The two kernel and matrix routines are in `boundary_pencil.py`.

[P] The opposite scalar identity admits a test before adjoining any eigenvalue. Write $L'$ for the intrinsic operator on the recovered opposite plane acting by its node on each eigenline. On that plane form the linear operator
$$ S'd=t d'-(L'd)'+(L'd)'(0)K'. $$
In any admissible case its image lies in the plane, because on a node eigenvector it acts as $D_\mu$. Thus failure of membership also excludes the input. Put $T'=S'+I$. In the simple and double node eigenlines write $A,B$ for the diagonal entries of $T'$. The integrated scalar identity at the double eigenline is exactly $B=0$: its derivative requires that $D_{\mu_{\rm double}}d+d$ lie on the simple eigenline, and the integration constant is fixed at zero using $d(0)=K(0)=0$. Therefore the opposite simple eigenvalue must obey
$$
 \operatorname{tr}(L'T')=\mu_{\rm simple}\operatorname{tr}(T').
$$
The determinant $\det(\operatorname{tr}(L'T')I-\operatorname{tr}(T')L')$ is a necessary equation in the original four parameters. A nonzero $\operatorname{tr}(T')$ identifies the only possible simple eigenvalue rationally. If both traces vanish, distinctness of the nodes gives $A=B=0$ and both assignments must still be tested against the opposite opening. This calculation uses neither reality nor an ordering of the two eigenvalues.

[X] As a control on the scalar identity, take $z=s=0$, and any root $y$ of $K/t$. Set $u=K/(t-y)$ and $f=J(u/t)$. Then $u=tf'$, $P=0$, and $f,u$ are independent since $u$ has nonzero coefficients in degrees five and six. The program verifies all identities modulo $K(y)/y$, including these two nonvanishings, and independently inverts the six-moment matrix. This is a rational algebraic control on the boundary equations with a zero node.

[M] At 17 take the simple root $y=13$ in this control. The four-row kernel and the two displacement matrices recover the original nodes 0 and 13 and give the two reflected eigenvalues 6 and 9. Each assignment of the latter eigenlines passes all nine cross moments. Each fails the opposite scalar identity even with its proportionality factor free. Thus that identity supplies a separate test after the plane and node reconstruction. This control does not prescribe an opening state.

## 10. Remaining cases

[P, X, Q] The status of the four branches, up to reflection, is as follows.

1. **A1, exactly one endpoint.** [Q] The separate [branch 1 report](../../realization/one_more/order14_24_branches/NOTES.md) treats the orbits of its degree-97 eliminant. That report now certifies completeness in characteristic zero by two exact checks of saturated ideal membership.
2. **A1, neither endpoint.** Excluded over characteristic zero. The [divisor count](interior/last_pair/README.md) closes the final ordinary II-beta F2 pair.
3. **A2.** Both ends lie on the regular or the common-quartic component of ordinary II-beta F2. The double-common-quartic combination is excluded by the [unit certificate](quartic-certificate.md). The [same-point norm certificates](round4.md) exclude the regular/regular and regular/common-quartic combinations over characteristic zero.
4. **B–B.** The six-stage bridge has the four distinct nodes of Section 5 and satisfies Section 9 at both boundaries. [Q, X] The [I-alpha orbit calculation](../../realization/one_more/order14_24_ialpha_pairs/NOTES.md) excludes I-alpha paired with I-alpha, I-beta or II-alpha. The [round-five certificate](round5.md) also excludes I-alpha/II-beta over characteristic zero. The six remaining unordered pairs are I-beta/I-beta, I-beta/II-alpha, I-beta/II-beta, II-alpha/II-alpha, II-alpha/II-beta and II-beta/II-beta. Each has finitely many physical candidates by the [B–B proofs](bb/README.md). [Round six](bb/round6/README.md) reduces the first five to the two exact identity counts, now met [Q, X] by FINDINGS 229. The [first-pivot proof](bb/first-pivot-proof.md) excludes a dominating curve in ordinary II-beta/II-beta. Any surviving algebraic zero would still need the original tail and bridge conditions.

### 10.2. A1 with neither endpoint

[P, X, Q] The variables at one end are two opening parameters, the position of the quintic in the opening plane, and the nonzero physical opening scale. A signed normal to the six columns of $Q_2(f)$ gives a polynomial of degree at most six in the scale. The opposite line is generated by $Jg$, whose linear coefficient is zero, so the scale must be a repeated root. This cuts the possible shapes to a finite set on all ten opening charts and both prefix flags. The join uses the six vanishing central moments and the nodal quadratic at both ends. The moment determinant, the node discriminant and the quadratic’s values at 0 and 1 are nonzero. The files specify the common rank and opening nonvanishings as well. [Proof and divisors](interior/README.md) · [Opening charts](interior/openings.json) · [Branch 2 equations](interior/branch2.json).

### 10.3. A2 with independent central columns

[P, X, Q] The [one-end checklist](bb/round7/a2.md) indexes the 19 chart exclusions and the remaining joined chart.

[P, X, Q] Add the physical repeated node to the four variables above. Its normalized value solves a quadratic with nonzero constant term and a linear equation. Both equations are retained even when the linear coefficient vanishes. Their resultant with the scale condition, together with the opening tests, leaves finite candidates on every chart. Dividing the opposite tail by the monic linear factor at the reflected node either rejects the candidate or recovers its only possible partner. The join requires the central coupling moment to be nonzero. The current opposite-end exclusions and remaining charts are listed in the [certificate table](interior/end_checks/README.md). [Proof and divisors](interior/README.md) · [Branch 3 equations](interior/branch3.json) · [Checks](interior/checks.log).

The top-level runner calls `./interior/run_all.sh`, which includes the [ordinary A1 and A2 tests](interior/last_pair/README.md) and the [seven B–B systems](bb/README.md).

## 11. Dependencies, controls on methods and reproduction

[Q] The sources of the mathematical inputs are as follows. Paths are relative to the repository root.

- *writeup/proof/short_proofs.tex*, generalized tableaux, separation, end, reflection, opening, growth, two-step growth and the cut inequalities. These supply minimality, polynomial uniqueness, endpoint values, the pairing and the underlying dimension bounds.
- *realization/order12/NOTES.md*, Section 2, and *realization/one_more/order14_proof/NOTES.md*, Sections 2–5. The first supplies the dimension penalty for $h\ne0$. The second gives the order-14 equality case, all cuts, the opening formulas, the state identities and the first tail dimensions.
- *realization/one_more/order14_proof5/NOTES.md*, Sections 2–8, including its dependencies for $d_4=4$ and gamma. In particular it uses part 2, Section 6a, and *realization/one_more/order14_enum/NOTES.md*, Section 6, on the exceptional D opening. For the P4 and Gb exclusions see Section 1. *realization/checks/order16_end/CHECK.md*, Section 3, also gives the prefix pivots for the non-gamma states.
- *realization/one_more/order14_proof2/NOTES.md*, Sections 1, 2, 4, 5, and *realization/one_more/order14_proof6/NOTES.md*, Sections 1 and 6, contain the mixed-pair polynomial relation, the opposite functional, and the B-block normal form before the distinct-spectra refinement. Sections 1–3 and 5 above give the derivations used here. Parts 5, 7, 9, 10 and 12, specifically part 5 Sections 9–10a, part 7 Sections 1–3 and part 12 Section 0 with its references, are used only to locate earlier exclusions in the remaining-case list. In particular, the withdrawn norms in part 9 are not used.
- *realization/one_more/order16_29b/NOTES.md*, Section 2.2, and *realization/one_more/order17_32/NOTES.md*, Section 2.5, give the analogues of the two tail identifications. The Macaulay comparison is with the latter proof and *realization/one_more/order18_35b/NOTES.md*, Section 2. The argument here has zero Macaulay kernel.
- The stage-nine descriptions used again in Sections 7–9 are the alpha and beta identities in *realization/one_more/order14_proof/NOTES.md*, Section 4, and the faithfulness argument in *realization/one_more/order14_proof5/NOTES.md*, Section 3. The latter uses the minimality observation (K) for a row on stages $2,\ldots,m$ that kills $A$ and is a $C$-eigenrow. The chain comparison in Section 9 is with Lemma 8 in *realization/one_more/order16_29b/NOTES.md*, Section 6.
- [M, Q] The 12-stage-half enumeration and its 19-stage comparison are in *realization/one_more/order14_enum/NOTES.md*, Sections 1, 4, 5 and 7. Their finite-field counts are independent evidence.

[M, N] The tableau control reconstructs the 19-stage method at $(104,66,17)$ modulo 127, checks all 4,095 linear word conditions through order 12 and finds failures at order 13. Both ends have $(d_4,d_5,d_6)=(3,5,7)$. With $q=6$ it verifies both cut formulas at every interior cut and the pairing against all $t^j$, $1\le j\le q-1$, on a basis of $E_q$. The same tests pass for the stored numerical 19-stage tableau. Its tight cuts concern $E_6$ and $F'_5$; they do not identify a degree-seven $J^2f$ with an order-six row across four middle stages.

[N] On **each** of the three stored 25-stage order-14 tableaux, the left dimensions $(d_5,d_6,d_7)$ are $(5,8,10)$ and the right dimensions are $(5,7,9)$. Both cut equalities still hold with their actual dimensions. In particular $\dim T_7(15)=3$ on the left, in place of the two-dimensional space required in Section 2. The code tests the cut formulas at both ends for every interior cut and checks the pairing on both entire bases. It also reconstructs the right stage-nine row from $F'_6$, and tests its actual moments with the same three I-alpha minor equations used in the exclusion. From the echelon tails it checks the one-sided F2 hypotheses $h\in U_5(9)$, $(t-G)h\in S_f$ and $J^2h\in U_7(11)$ on each stored right end. The decimal control uses 100-digit arithmetic and an absolute elimination threshold of $10^{-34}$.

**Reproduce.** From this folder, run the following command with Python 3, SymPy 1.13 or later (tested with 1.14.0), NumPy, mpmath, a C compiler and FLINT 3 accessible via pkg-config. SymPy 1.12 gives incorrect modular interpolation in the curves check, and the boundary pencil uses Matrix.to_DM. The FLINT calculations and the numerical controls use one thread. Build products and temporary matrix input stay inside this directory and are removed at exit. The Python modules used to build the 19-stage control are in the repository.

~~~sh
./run_all.sh > checks.log
~~~

[X, M, N] The log records the integer certificates, exact norms and modular degree checks, the finite-orbit prefix certificates, and the separate tests on known methods. The order-14 stage bounds remain 24 and 25.
