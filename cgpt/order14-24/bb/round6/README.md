# Five B–B pairs excluded given the quoted inputs

**[Q, X] FINDINGS 229 reports 3,876 and 3,806 accepted rational fibres.** The two counts exceed both the 2,823 and 2,755 bounds below and the more conservative 3,031 and 2,963 thresholds from the earlier argument. Thus the Iβ/Iβ, Iβ/IIα, Iβ/IIβ, IIα/IIα and IIα/IIβ pairs are excluded in characteristic zero under the stated hypotheses. Ordinary IIβ/IIβ remains open. [Round seven](../round7/README.md) treats that pair.

The input identities are the [workstation reconstructions](../../../../realization/one_more/order14_24_round5_runs/NOTES.md). Their complete uncompressed SHA-256 digests agree with the run notes. The final range reports supersede the partial counts in the earlier logs. Neither irreducibility of a modular model of the source nor an exact description of the support of the inverse is needed.

## A smaller global pole bound

Use [Section 9](../../README.md) and the [round-four degrees](../../round4.md). Write $a=X$ or $k$, $D$ for the normalized double node, $c$ for scale, $T$ for the normalized simple node and $z=1-cT$. On the smooth projective normalization of $C(a,D)=0$ these three coordinate functions $a,D,c$ have degrees $54,90,72$. The irreducible rational equation $C$ has bidegree $(90,54)$. On its generic point write
$$
 v=D_z f,\quad W=\langle f,v\rangle,\quad W'=\mathrm{Ann}_{V_6}(W+JW).
$$
Write $\mathcal H(g,h)=B(g',h)-g'(0)h'(0)/56$ and $\mathcal T(g,h)=B(tg',h)$ on $W'\times W$. In row coordinates put
$$
 L=\mathcal T\mathcal H^{-1},\qquad
 Sg=tg'-(Lg)' + (Lg)'(0)K'+g,\qquad
 x=\mathrm{tr}(S),\quad b=\mathrm{tr}(LS),\quad \tau=\det(bI-xL).
$$
The source witnesses in the [B–B reduction](../README.md) ensure generic rank four and invertibility. Every physical pair requires these ranks and $\tau=0$.

Membership $Sg\in W'$ follows already from the local equations. Indeed $tW\subset W+JW+\langle K\rangle$ by $Jv=(t-z)f-Jf+zf'(0)K$ and $(t-y)(v+s f)=\beta Jf-y(v+s f)'(0)K$. The vector $Sg$ vanishes at zero and kills $W$ by the definition of $L$. For $h\in W$,
$$
 B(tg',Jh)=B(g,(1-t)h-Jh)=0,\quad
 B((Lg)',Jh)=B(Lg,h)=0,\quad B(K',Jh)=B(K,h)=0 .
$$
These identities follow by integration by parts. This also explains why the trace obtained by taking complementary coordinates is independent of the four-column pivot.

Extend the two generic planes to Grassmannian maps on the normalization. This amounts locally to choosing bases in the ambient free module with unit maximal minors. The degree $p_0$ of the Plücker coordinates of $W$ is at most $2d_f+d_z$, with common zeros removed. For $W'$ the complementary minors of the four rows of $f,v,Jf,Jv$ are quadratic in the Plücker coordinates of $W$. Hence its degree is at most $2p_0$. The determinant of $\mathcal H$ is a nonzero section of $(\det W)^*\otimes(\det W')^*$ and has zero divisor of degree at most $3p_0$.

At a point where this determinant has order $r$, entries of $L$, its adjugate and its determinant have poles of order at most $r$. For the determinant use $\det L=\det\mathcal T/\det\mathcal H$. A regular local projection onto $W'$ writes $S=E-LF$ for regular matrices $E,F$. Thus $x$ has pole order at most $r$ and $b$ at most $2r$. Crucially,
$$
 b-\mathrm{tr}(L)x=-\mathrm{tr}(\mathrm{adj}(L)S)
 =-\mathrm{tr}(\mathrm{adj}(L)E-\det(L)F)
$$
has pole order at most $r$. Consequently $\tau=b(b-\mathrm{tr}(L)x)+\det(L)x^2$ has pole order at most $3r$. **The total pole degree of the trace determinant is at most $9p_0$.** This gives $9(2\cdot1062+522)=23,814$ here and $9(2\cdot24789+18633)=613,899$ for ordinary IIβ with the previous degree bounds.

A second estimate in [degrees.md](degrees.md) uses the projective lines of the two generators and gives **12,600** for each of Iβ and IIα, and **91,350** for ordinary IIβ. The weaker estimate above works independently and suffices with 3,031 and 2,963 accepted fibres respectively.

The integer proposal is $\tau U=H(a)C_D$, where $C_D=\partial C/\partial D$ and $\deg_D U\le53$. Use the same pole divisors for both terms. The residual has pole degree at most
$$
 12600+54\max(\deg_a U,\deg H+90)+90\cdot53.
$$

| Source | $\deg H$ | $\deg_a U$ at most | Residual bound | Sufficient accepted fibres | Zeros |
|---|---:|---:|---:|---:|---:|
| Iβ | 2409 | 2501 | 152424 | 2823 | 152442 |
| IIα | 2341 | 2433 | 148752 | 2755 | 148770 |

The [exact verifier](../round5/exact.cpp) uses reduced fractions without repetition, accepts only full degree squarefree specializations, checks the unit denominators and compares all 54 coordinates over the rationals. Thus each accepted fibre gives 54 distinct zeros. Rational irreducibility suffices since any geometric components are conjugate. More zeros than poles proves the identity.

## Why every physical source has $C_D\ne0$

Use the [backward chart](../backward.py) after the rank-loss, zero-node and restored vertical exclusions in the [earlier proof](../README.md). The excluded base factors are $a(a-1)(2a^2-6a+5)(2a-5)$ or $a(a-1)(6a^2-15a+10)(a-2)$ respectively. The scale polynomials $P,Q$ have prescribed degrees 6 and 7. Their resultant equals $C$ times a unit off the excluded factors and $Dtu=0$, with $T=t/u$. The removed contents are checked too.

Compute the primitive part of $\mathrm{Res}_D(C,C_D)$ at the prescribed degrees 54 and 53. Its degree is 9305 in each case. The code [discriminant.cpp](discriminant.cpp) interpolates the determinant at roots of unity modulo primes, with a degree bound of $107\cdot90=9630$. The Sylvester determinant expansion bounds each coefficient by $\|C\|_1^{53}\|C_D\|_1^{54}$, using the sums of absolute values of all coefficients. The prime product exceeds twice that bound, so the centered reconstruction is exact. [validate.cpp](validate.cpp) independently checks the resulting polynomial up to content at another prime. [split.cpp](split.cpp) checks exact division, factors the remainder and multiplies back. [orbits.py](orbits.py) gives independent degree certificates for the large factors.

For each irreducible base factor $A$ use $K_0=\mathbb Q[a]/A$. The following arguments justify [critical.py](critical.py). A simple residue place of $A$ lifts, and we may extend that place to any algebraic candidate over $K_0$. A unit leading coefficient forces every root to be integral. Rank can only decrease on reduction, so a computed gcd degree at full degree gives an upper bound upstairs.

* At the degree-70 factor the leading coefficient vanishes exactly modulo $A$, and the degree-53 reduction is squarefree.
* For the other small factors outside the excluded openings, construct a squarefree monic $G$ in $K_0[D]$ and verify $G^m\mid C$ exactly. The residue gcd degree is $(m-1)\deg G$. Thus $G$ accounts for all repeated roots. Either $G$ divides $D$ or $t$, or $G$ divides the first $m$ coefficients of both scale rows. In the last case remove $c^m$ exactly. The reduced first row retains degree $6-m$ and the two reduced rows are coprime at every possible residue node. Only zero scale was removed.
* For each large factor the full degree reduction has a single repeated node. The first scale row has unit leading coefficient and nonzero constant. Check the reflected determinant at every common residue scale, including all roots of the quadratic when there are two. All necessary pivots are units and $\tau$ is a unit.

| Source | $\deg A$ | Multiplicity | $(p,a,D)$ | Common residue scales counted |
|---|---:|---:|---|---:|
| Iβ | 1089 | 1 | $(1009,326,270)$ | 1 |
| Iβ | 1033 | 2 | $(1009,176,401)$ | 2 |
| IIα | 1081 | 1 | $(1013,403,289)$ | 1 |
| IIα | 1041 | 2 | $(1009,464,890)$ | 2 |

At any remaining physical point the scale resultant has nonzero $D$ derivative. The homogeneous Sylvester matrix therefore has corank one, since corank at least two would kill every cofactor. There is a unique common projective root and it is finite at this point. The 11 rows of multiples of $P,Q$ through degree 11 are independent. Indeed the minimal homogeneous syzygy after removal of the common linear factor first occurs in degree $6+7-1=12$. Their kernel is generated by $(1,c,\ldots,c^{11})$. Thus the denominator cofactor used by [export.py](../round5/export.py) is nonzero, also after common-content cancellation. The identity applies at the physical point with any regular pivot. Since $C_D\ne0$, it forces $H(a)=0$.

## Eliminating the actual headers

The archived gzip files contain just the first lines of the respective identities. Let $R_d$ denote the unique irreducible degree-$d$ factor of $\mathrm{Res}_D(P(0),Q(0))$ for that state, where the zero denotes scale. [collect.py](collect.py) checks exact integer divisions using the two .small files. [modular.py](modular.py) checks the identification of the factors and proves the residual factor irreducible. Up to constant multiples the results are
$$
 H_{\mathrm{I}\beta}=(a-1)^2 R_{30}^2 R_{12} F_{2335},
 \qquad H_{\mathrm{II}\alpha}=(a-1)^4(6a^2-15a+10)^3 R_9^2 R_{12} F_{2301}.
$$
For each $F$ the possible rational factor degrees must belong to the subset sums of the modular factor degrees at every full degree squarefree reduction. Their intersection is exactly $\{0,\deg F\}$.

For each $R_d$, compute the linear $G=\gcd_D(P(0),Q(0))$ in the base field and verify $G\mid C$. For $d=12$ check also $G^2\mid C$ and that $G$ divides the two linear scale coefficients. Thus the node of $G$ has a forced zero scale of multiplicity at least $e$, with $e=2$ for $d=12$ and $e=1$ otherwise. At a simple place the first scale row retains degree six and the full common scale gcd there is $c^e$. This excludes a nonzero common scale upstairs by exact removal. The remaining $54-e$ nodes reduce to a squarefree polynomial coprime to $G$. On the entire remaining algebra the scale gcd is linear and $\tau$ is a unit.

For each $F$ take $p=1000033$. [fibre.py](fibre.py) checks all 54 nodes simultaneously in the squarefree residue algebra. The first scale row retains full degree everywhere, the gcd is linear and all rank and pairing denominators are units. The gcd with the trace numerator has degree one.

| Source | $a$ | Only possible $D$ | Only possible $c$ |
|---|---:|---:|---:|
| Iβ | 717269 | 923649 | 499181 |
| IIα | 180004 | 48245 | 388280 |

At these residues both eigenvalues remain distinct. The [eigenline check](../round5/eigenlines.py) reconstructs both assignments and verifies the twelve mutual moments. One assignment even passes the opposite scalar equations. On **both**, the two necessary Iβ and IIα cubics are nonzero, and the IIβ recurrence has degree three and is coprime to the compatibility minor. Its leading coefficient is a unit, so the opposite opening variable cannot escape to infinity. This excludes any lift to any further extension. Irreducibility transports this contradiction to all possible roots of each base factor. No assertion about the number of characteristic-zero trace zeros is required.

## Reproduction

Use Python 3 with NumPy and SymPy, FLINT 3, GMP, pkg-config and C++17. Run here with assertions enabled. Commands with the second argument build, critical or main can be run separately after building. The full computation includes the two exact resultant reconstructions.

~~~sh
sh check.sh /tmp/rk-round6
python3 controls.py
python3 collect.py --headers .
python3 collect.py ~/rk_o14_round5_runs
~~~

The last command checks the actual complete inputs and aggregates disjoint completed range logs. It needs only Python and the two .small files. A log summary presupposes genuine output of the exact verifier on those inputs. It cannot replace rerunning that verifier if the logs are untrusted. Use --counts on a folder with verify/ or combined verify_Ib*.txt and verify_IIa*.txt files. Partial and overlapping outputs are rejected.
