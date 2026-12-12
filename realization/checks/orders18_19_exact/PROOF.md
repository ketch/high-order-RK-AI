# Existence proofs for order 18 with 39 stages and order 19 with 43 stages

Written by ChatGPT (2026-12-08). This is its note `cgpt/certify-18-19/README.md`, copied without changes except for the title, the links and the name of the directory. The programs are in that folder; they need a small library: `cc -shared -fPIC -O2 cgpt/order21/field.c $(pkg-config --cflags --libs flint) -o field.so`, and the variable `RK21_FIELD` set to the full path of `field.so`.
Checked in [CHECK.md](CHECK.md), where Section 6 supplies the steps that are not written down here. Not peer reviewed.

Both explicit tableaux have nearby real algebraic tableaux of the stated classical order for general nonlinear systems. The comparison includes every strictly lower-triangular entry and every output weight. For a stored decimal $a_0$ we bound $|a-a_0|/\max(1,|a_0|)$.

| Order | Stages | Stored tableau | Number compared | Maximum scaled error below | Next bush $(p+1)b^Tc^p-1$ (approx.) |
|---:|---:|---|---:|---:|---:|
| 18 | 39 | [search/solutions/s39_p18_realization_first.txt](../../../search/solutions/s39_p18_realization_first.txt) | 780 | $1.26\times10^{-107}$ | $-3.79\times10^{-8}$ |
| 19 | 43 | [search/solutions/s43_p19_realization_first.txt](../../../search/solutions/s43_p19_realization_first.txt) | 946 | $6.96\times10^{-98}$ | $-1.75\times10^{-5}$ |

Run the following commands from the directory `cgpt/certify-18-19`, with Python assertions enabled. The complete runs are in [verify18.log](../../../cgpt/certify-18-19/verify18.log) and [verify19.log](../../../cgpt/certify-18-19/verify19.log).

```sh
python3 -B certify.py 18
python3 -B certify.py 19
```

## The two root certificates

We use the left and reflected stage constructions of [the 39-stage note, §§2–4 and 6](../../moderate/explicit18two/NOTES.md) and [the 43-stage note, §3](../../moderate/explicit19two/NOTES.md). Write $J$ for integration from zero, $t$ for the forward polynomial variable, $y_i$ for the middle nodes, and $x_i$ for the nonzero live left nodes in physical units. The pairing is $B(g,f)=\int_0^1g(1-t)f(t)\,dt$. It is evaluated on monomials by the exact beta integral. We fix free parameters to rational values from the headers of the stored tableaux. All root inclusions use outward-rounded dyadic arithmetic and interval automatic differentiation on a fixed choice of minors. All divisions and real square roots in the reconstruction are checked. The isolated regular roots of these rational systems and subsequent square roots and arithmetic operations specify algebraic coefficients.

**Order 18.** The opening equations first isolate $k,x_1/d,x_2/d,x_8$ in opening units (here $x_8$ denotes the eighth opening stage). For the join we fix the reflected scale $c$, the shape parameter $D$ and $y_1$. The six variables are $d,x_3,x_4,y_2,y_3,y_4$. Set $p_4=t\prod(t-x_i)$, $p_{i-1}=(t-y_i)p_i$ and $\phi(f)=B(\omega(\cdot/c),f)$ for the opening polynomial $\omega$. Four equations are
$$
\phi J^2p_1=\phi J^3p_1=\phi J^2(tp_1)=\phi J^3p_2=0.
$$
Use these to eliminate the integration coefficients in the flag as in §4 of the 39-stage note. The five polynomials to be annihilated on the reflected side are $p_0$ and $Jp_i-\sum_{j<i}a_{ij}p_j$. A third reflected kernel element has functional $f\mapsto\phi((t^2+bt+a)f)+k_3\phi(Jf)$. Three rows determine $a,b,k_3$, a fourth supplies equation five, and its value on the last polynomial fixes $a_{43}$. Equation six makes the five-by-five moment determinant vanish for a fourth reflected kernel element. The verifier evaluates it by a Schur complement with an invertible four-by-four minor. The quadratic $t^2+bt+a$ has separated real roots. The six-dimensional box has radius $10^{-155}$ and contraction bound below $4.3\times10^{-119}$. [Equations and construction of the flag](../../../cgpt/certify-18-19/visible18.py)

**Order 19.** Fix $k,x_3/d,x_4/d,x_5/d,y_1$. Isolate the opening roots and the quartic node $y_5/d$. The quartic is implemented by its undivided numerator at this nonzero node, separated from all $x_i$. Write $p=t\prod(t-x_i)$, and interpolate the live defect values $s_i$ by $T(0)=0$, $T(x_i)=s_i$, $\deg T\le5$. The degree-nine kernel on the left is $L=p\mathcal P_3+\langle T\rangle$. The evaluation row $\nu_{22}$ from the quartic kills $JL$ and $(t-y_5)L$. Its kernel on $L$ is the four-dimensional space $L_a$.

For clarity, the four join equations can be evaluated without orthonormalization. On $L_a$ take $l_1$ in the common kernel of $\alpha=\phi J^2,\gamma=\phi J^3,\tau(f)=\phi J^2(tf)$ and choose lifts $a,g,h$ dual to those three coordinates. Set $l_2=a+y_2 h$. For a polynomial $f$ add a multiple of $l_1$ and of $tl_1$ so that $\phi J$ and $\phi Jt$ vanish on the result $\hat f$. Let $E(f)$ be the five moments of $\hat f$ under $\phi,\phi t,\phi t^2,\psi,\psi t$, where $\psi$ uses the other opening polynomial $v_0$. Put $S=\langle E(Jl_1),E(Jl_2),E((t-y_2)l_2)\rangle$.

1. The projection of $S$ onto its first three coordinates has determinant zero. Its quadratic kernel polynomial gives the two real reflected nodes.
2. In the two-dimensional quotient by $S$, $E(Jg-l_2)$ and $E(Jh)$ are dependent. This determines $H$ for $l_3=g+Hh$.
3. In the same quotient $E(tl_3-Hl_2)$ and $E(l_3)$ are dependent. This determines $y_3$.
4. There $E(Jh)$ and $E(l_3)$ are dependent. This determines $a_{43}$. Two linear equations give $y_4$ and its remaining flag coefficient, with $l_4=h$.

These four equations isolate $d,c,D,y_2$ in a box of radius $10^{-130}$ with contraction bound below $1.4\times10^{-86}$. The corrected integration and multiplication polynomials of the flag lie in the same space $M$ of dimension five in $t\mathcal P_9$. Indeed they are killed by $\nu_{22}$, $\alpha$, and $R(f)=X'\phi(Jf)-\phi(J(tf))$, and their $E$ values belong to $S$. These are five independent linear conditions, checked by a minor. Subtracting $R(f)l_1/R(l_1)$ enforces the $R$ condition wherever needed. The first five flag polynomials in the reconstruction span $M$, also checked by a minor. Thus the dependencies in the two-dimensional quotient give actual predecessor rows. [Equations, kernel and rank checks](../../../cgpt/certify-18-19/visible19.py)

## Why the join gives the word conditions

Here are some details about the overdetermined moment equations in the numerical builds. Reverse the reflected stage numbering. Write $Y$ for the diagonal of physical stage nodes and $A_2$ for the transposed, reversed, scaled reflected matrix. A polynomial $f$ represented by a reflected row $q(f)$ has functional $g\mapsto B(g,f)$. In particular $A_2q(f)$ and $Yq(f)$ represent $Jf$ and $tf$ one grade lower. At order 18 the nine reflected rows of grade at least eight give the unique representation through degree eight. The four flagged polynomials $p_i$ have rows of grade nine, so $q(Jp_i)=A_2q(p_i)$ and $q(tp_i)=Yq(p_i)$ exactly.

At order 19 use the direct sum $t\mathcal P_9=M\oplus L$. Its invertibility is checked in the join. Represent $M$ by the five reflected rows of the opening of grade at least eight and $L$ by the five grade-nine rows with polynomials $l_1,\ldots,l_4,p$. For each successive flag element $l$, both $Jl$ and $(t-y)l$ belong to $M$ plus the preceding elements. For the last element this follows because $M+L_a=\ker\nu_{22}$ there. The first nine reflected rows have independent functionals through degree eight. Applying integration or multiplication to the grade-nine row for $l$ therefore gives the unique earlier row representing the indicated predecessor. This proves $q(Jf)=A_2q(f)$ and $q(tf)=Yq(f)$ on all of $L$.

In either construction, $q(t^k p)=Y^k q(p)$ for all admissible powers ($p=p_4$ at order 18). Hence coordinate $i$ of $q(f)$ has the form $\eta_i f(y_i)+\rho_i f(x)$, with $\rho_i$ a row on the live left nodes (the origin is included in the order-18 interpolation). Divide a polynomial by the nodal polynomial to see this. Similarly $q(Jf)-A_2q(f)=\lambda f(x)$ because that difference vanishes on the nodal ideal in the required degree range. At order 19 the two identities for $T$ additionally give $\lambda s=0$ and $(\rho C_L-Y\rho)s=0$, where $C_L$ is the left node diagonal and $s$ is extended by zero outside the five nonzero live nodes.

For a word column $v$ use coordinates $(v_L,\eta v_R+\rho v_L)$, with $\eta$ acting diagonally. The reconstructed tableau has lower-right operators $A_2,Y$ and lower-left operators $\lambda,\rho C_L-Y\rho$ in these coordinates. Starting with $c=Ae$, a suffix of length at most nine (order 18) or ten (order 19) has right coordinate $q(f)$, where $f$ is its polynomial. This follows by induction from the two identities just proved. The lower-left rows annihilate left defects through degree eight or nine respectively. At order 19 the sole live defect direction through degree nine is $s$. At order 18 all live values are evaluations through degree eight.

Up to eight more letters can precede this suffix. The output in the new coordinates is summation on the right, up to a left row supported at the origin. For order 18 this follows by testing the output correction on polynomials at the interpolation nodes; for order 19 it follows directly from the definition of $b$. Propagating a prefix preserves this property: testing its new left contribution on positive monomials gives zero by the grade-eight reflected pairings and the same integration and multiplication identities. Those monomials span the values at all nonzero live left nodes. An origin correction vanishes on every nonempty suffix. This proves the word conditions through lengths 17 and 18 respectively.

## Nonlinear order and a closed-form correction

Let $F_j$ denote the space of word defects through degree $j$. Both openings have $F_2=\langle e_2\rangle$, and $F_3,F_4$ are supported on $X=\{2,3,4,6\}$. Indeed stage 5 evaluates at the endpoint through degree four. The multiplication predecessors for stages 7 and 8 only use that endpoint, and subsequent stages use earlier rows of grade at least five. In particular all left rows of grade at least five vanish on $X$. Their independent last pivots and the certified lower bound $\dim F_5\ge5$ on the left give $K^X\subset F_5$. The graph formula above lifts these supported vectors with zero right entries.

At order 18 let $Z=\{2,\ldots,14\}$. The four pure evaluations of grade eight and the origin imply $F_8\subseteq K^Z$. The verified rank 13 gives equality. At order 19 take $Z=\{2,\ldots,16\}$. Stage 17 is an evaluation of grade eight, and stages 18 through 21 have grade-nine rows $e_j-s_j e_{17}$. Thus $F_8\subseteq K^Z$ and $F_9$ lies in $K^Z$ plus a single graph-lifted profile. Rank 16 gives equality. Both rank tests use only intervals excluding zero as pivots.

Induct on forest size. Integration of a defect raises its grade by one, as does multiplication by $c$. For a product of two defects, a degree-two factor gives a multiple of $e_2$. If the smaller grade is three or four the product is supported on $X$. In the remaining cases of total degree at most 17 (at most 18 for the second method), a factor of grade at most eight puts the product on $Z$, where it is absorbed at its new grade. At order 19 the only additional pair is $(9,9)$, at the output. It therefore suffices that the weighted square of the one live profile vanish.

This last condition has an exact rational solution. Before mixing reflected stages $4',5'$, let their weights be $w_0,w_1$, their weight-times-profile values $h_0,h_1$, and let $S$ be the contribution from all other stages. Put $U=\theta/(1-\theta)$. The mixed Gram condition is
$$
S+\frac{(h_0-Uh_1)^2}{w_0-Uw_1}+(1+U)\frac{h_1^2}{w_1}=0.
$$
The quadratic terms cancel on clearing $w_0-Uw_1$. Writing $E=S+h_1^2/w_1$ gives
$$
U=-\frac{Ew_0+h_0^2}{w_0 h_1^2/w_1-w_1E-2h_0h_1},\qquad \theta=\frac{U}{1+U}.
$$
The verifier excludes zero from every denominator and encloses the resulting $\theta$ within $1.8\times10^{-100}$ of its stored value. The mixing preserves the word conditions since the abscissas are equal. This completes the nonlinear order argument. The nonzero next bush shown in the table proves that each method has exactly the indicated order. [Reconstruction and coefficient comparison](../../../cgpt/certify-18-19/certify.py)
