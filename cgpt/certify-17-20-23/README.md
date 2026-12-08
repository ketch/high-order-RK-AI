# Exact certificates for the stored 35-, 47- and 60-stage methods

The following explicit real algebraic methods have the indicated classical order for general nonlinear systems. The error column bounds the maximum of $|a-\widehat a|/\max(1,|\widehat a|)$ over the entire strictly lower triangle and the output weights, where the hat denotes the previously stored decimal. The last column gives the approximate value of the rigorously nonzero next-order bush defect $(p+1)b^Tc^p-1$.

| Order | Stages | Stored solution | Coefficient error below | Next bush |
|---:|---:|---|---:|---:|
| 17 | 35 | first | $3.1\,10^{-87}$ | $2.48\,10^{-7}$ |
| 17 | 35 | a | $6.6\,10^{-85}$ | $2.40\,10^{-7}$ |
| 17 | 35 | b | $2.2\,10^{-82}$ | $-7.97\,10^{-7}$ |
| 17 | 35 | c | $6.4\,10^{-90}$ | $-4.61\,10^{-7}$ |
| 20 | 47 | s20_47_a | $4.8\,10^{-80}$ | $4.27\,10^{-9}$ |
| 23 | 60 | erk23_60_a | $6.9\,10^{-59}$ | $-1.04\,10^{-10}$ |

The existence proof uses the project’s stage-extension and word-join lemmas, and its dense-predictor endpoint theorem at orders 20 and 23. All interval operations in the root tests use outward-rounded integer endpoints. Each square system has a strictly interior Krawczyk image and a contraction bound smaller than one. Free coordinates are fixed to rational numbers from the stored branch. The triangular sequence of regular isolated roots of rational equations, including the positive square roots explicitly selected in the construction, gives real algebraic coefficients. The coefficient comparisons identify the solutions independently of the choice of coordinates for the reduced equations.

## Order 17

[Original 35-stage construction](../../realization/one_more/order17c/NOTES.md) · [opening of type (9,1), Section 3](../../realization/one_more/order16/NOTES.md) · [visible equations](visible17.py) · [hidden equations and rank minor](products17.py) · [tableau reconstruction](table17.py)

On the left, use the 14-stage opening and append four stages with functionals $E_{n_j}-\sum_{l=1}^4P_{jl}E_{n_l}$, fixing one of the four coefficients to zero throughout. Here $E_x$ is evaluation at $x$. On its degree-seven kernel the multiplication predecessor requires $\sum_l P_{jl}(n_l-n_j)t_l=0$. The integration predecessor imposes the values of $Jf$ on that kernel. Solving for the available coefficients successively leaves three scalar equations. The degree-eight kernel has the four interpolants $P_i$, each zero at the origin and taking the corresponding column of the eight-by-four matrix $P$ at the eight left nodes (the first four rows are the identity). Use the nine word-join equations from the 35-stage construction: two functionals must vanish on all four interpolants and the four-by-four moment determinant must vanish. The twelve equations determine twelve of the thirteen visible coordinates after one is fixed. The interval construction checks the rank-three minor and the positive discriminant used to construct the four order-eight reflected rows. Both sides have full polynomial row rank in degree seven. Thus degree eight against eight is the only join cut of total length sixteen with a kernel on both sides, and the four order-eight functionals realize its required pairings. This gives order seventeen for words.

For the nonlinear step write $F_j$ for the zero-polynomial word columns through degree $j$. Write $Z_0=\{2,3,4,5,6,7,8,10,11\}$ and $Z=Z_0\cup\{\text{dead anchor}\}$ in one-based forward-stage numbering. The grade-seven reflected word columns span all 17 coordinates (9 defect directions and 8 polynomial directions). Consequently each joined defect through degree nine is a graph over its left coordinates. In the notation of the join, its right entries are $-\rho_i v/\eta_i$, with $\eta_i=b_i$ on the right. This follows by testing against the spanning reflected words, since $7+9=16$. The left grade-seven word columns likewise span all 18 coordinates. Applying the word identities to $bA-b(1-C)$ and using right consistency gives $bA=b(1-C)$ on the entire tableau.

Here are details for the extra degree-nine orthogonality required at order seventeen. Let $y_i$ be the forward abscissa of a reflected stage. Write $U(f)$ for the unique grade-seven reflected row with functional $g\mapsto\int_0^1 g(1-t)f(t)\,dt$, with the corresponding scale in the reflected variable. The polynomial and defect ranks above give existence and uniqueness. For each $P_i$ this row has grade eight by the join. Hence $yU(P_i)$ has grade seven with functional represented by $tP_i$; multiplication by $y$ is entrywise. For any polynomial $f$ of degree at most eight, the graph lift of its values at the nine selected left nodes is
$$
v_i=f(y_i)-U(f)_i/\eta_i
$$
on the right. This is the interpolation identity used to define the joining rows $\rho_i$. Values on $Z_0$ drop out. The dead-anchor polynomial is a multiple of the product vanishing on the eight remaining nodes. Applying the identity to this polynomial and the multiplication-row identity to $tP_{\rm dead}$ gives $\rho_{i,\rm dead}=0$ (equivalently, use the Vandermonde formula for that column). The same polynomial and the output quadrature identity give $b_{\rm dead}=0$. In particular its defect profile vanishes on every live stage.

On the live stages $F_7$ is spanned by one profile $t$ and $F_8$ by the three nondead profiles $v_j$ with interpolation polynomials $P_j$. This follows from their evaluation rows and the graph identity. In particular $Ct\in F_8$. The hidden system imposes the six Gram entries $\langle b,v_jv_k\rangle=0$, $t(1')=0$, and the reflected degree-two condition for $bCA\,t^2$. For clarity, the latter uses the interpolant $T$ of the degree-seven profile on the eight nondead nodes. Reducing the degree-eight interpolant modulo the live nodal polynomial gives $\deg T\le7$. The row $bCA-b(1-C^2)/2$ annihilates word columns through degree fourteen, by the integral counterpart of $CA$. On the right its entries are a common nonzero multiple of $\eta_i$ times the reflected defect $A'c'-(c')^2/2$. Subtracting $2Tt-T^2$ under that row leaves $(t-T)^2$, which vanishes on the live left nodes. The dead left units are word defects through degree eight and the row kills them. The resulting scalar equation is exactly the last equation in products17.py. The Gram equations kill $b(1-C^2)t^2$.

For each of the four interpolants, including the dead one, the preceding identities imply
$$
\langle U(P_j),t_R\rangle=\langle y U(P_j),t_R\rangle=0.
$$
Indeed the two terms involving $b\,tP_j(c)$ and $b\,t cP_j(c)$ vanish by the word conditions since $7+8+1\le16$. The terms involving the graph profile are Gram entries for $t,v_j$ and $Ct,v_j$. The dead profile contributes zero. The endpoint condition supplies one further row, evaluation at the first reflected stage. **These nine rows span the entire grade-seven reflected row space.** The verifier exhibits an invertible eight-by-eight minor by evaluating their functionals on $1,s,\ldots,s^7$. On the first solution the minor is approximately $2.67\,10^{-15}$, with radius below $4.6\,10^{-242}$. Thus $U(f)t_R=0$ for every $f\in\mathcal P_7$. Interpolate the live left values of any $v\in F_9$ at the eight nondead nodes by such an $f$. Its value at the dead anchor is immaterial. The graph identity now gives $b(t v)=0$. This proves the implication previously supported only by numerical tests.

To see that these checks cover classical trees, the ranks of $F_6,F_7,F_8$ on the left are at least $7,10,13$, respectively. The stage rows give the matching upper bounds, $F_6\subseteq K^{Z_0}$, $K^{Z_0}\subset F_7$, and $K^Z\subset F_8$. On $Z_0$, membership in $F_6$ amounts to annihilation by the two independent grade-six rows ending at 10 and 11. Independence there follows from the nonzero diagonal entries. The midpoint opening has $F_2=\langle e_2\rangle$, $F_3=\langle e_2,Ae_2\rangle$. The two left pair mixings are solved exactly to put $(Ae_2)^2$ in $F_6$. In the forest induction products involving a defect of degree at most six are therefore absorbed at their grade, using coordinate support. The first new live product is $t^2$ in degree fourteen. Through degree sixteen the remaining pairings are $bF_8F_8$, $btF_9$, and words of length at most two acting on $t^2$ (also the one-letter images of $tF_8$). The Gram and spanning arguments kill them using $bA=b(1-C)$, except for $bCA\,t^2$, which has its own equation above. This is the degree-sixteen extension of the [forest induction for order 16](../../realization/one_more/order16_31/NOTES.md). The reconstruction checks all divisors and compares all 630 coefficients of each stored method.

## Order 20

[Original construction](../../realization/moderate/explicit20b/NOTES.md) · [joint moment certificate](visible20.py) · [13-stage seed parametrization](seed20.py) · [three quadratic conditions](front20.py) · [full comparison](export20.log)

The dense predictor and the degree-nine adjoint share three marks. The first part of the proof isolates them jointly. With $Jf(x)=\int_0^x f(t)\,dt$, let $U_j$ denote the degree-$j$ polynomials killed by endpoint evaluations and by the first $9-j$ moments. Choose $q\in U_6$ up to scale. On $U_8$ choose $T$ killing $(t-s)U_7$ and $J^2q$. The three desired marked integrals (allowing addition of earlier evaluations) span a three-dimensional space $M$. The first three residuals say $T\in M$ on $U_8$. On $F=\ker(T,TJ)|_{U_7}$, the restrictions of $M$ give a plane of values. Both $J$ and multiplication by $t$ take values in this plane modulo $\ker M$, since $TJ$ and $T(t-s)$ kill $F$. Call the induced two-by-two matrices $j,m$. The other three equations are $\operatorname{tr}j=\det j=\operatorname{tr}(jm)=0$. The recovered $j$ has rank one, with $m$ preserving its image (write $j$ in nilpotent Jordan form). The associated flag gives the two order-eight preparation rows and their nodes. At the repeated node $s$ the multiplication predecessor of $T$ can omit its earlier occurrence because $T((t-s)U_7)=0$. These six equations and the seven degree-nine adjoint equations have a regular joint solution on the chosen thirteen-coordinate slice. The adjoint uses [the opening-5 flag and chain proof](../priority-work/README.md), here with five links and three normalized interior marks.

### An exact parametrization for the moving seed

Write $D=\{2,3,4\}$, $r=1-c$, $q=Ac-c^2/2$, and $t=Ac^3-c^4/4$. All powers here are componentwise. The seed has thirteen stages. Its first seven rows and its last six reflected rows determine the off-diagonal block by a six-by-six linear solve.

* On the first four stages require $Aq$ and $Ac^2-c^3/3$ to lie in $\langle q,Cq\rangle$. Both equations are scalar since both sides vanish at the origin. Specify the live rows by their actions on $1,c,c^2,q,Cq-\ell c^3$. The target values are respectively $c,c^2/2,c^3/3,0,-\ell c^4/4$. The fifth row determines $\ell$. The sixth is determined and the seventh has one free entry.
* On the reflected end start with an ordinary scaled classical four-stage RK opening and its endpoint. Mix the equal nodes $4',5'$. Define the profile $u=r^2/2-\widehat A r$. Through grade three all word defects are in $\langle u,ru\rangle$ and through grade four they are in $\langle u,ru,r^2u\rangle$. Before mixing, the latter follows from support on stages $2',3',4'$; the former follows from classical quadrature on these stages and its nonzero weights there. Mixing commutes with the abscissa matrix. In particular the actions on $1,r,r^2,r^3,u,ru$ are $r,r^2/2-u,r^3/3+uP_1(r),r^4/4+uP_2(r),uL_1(r),uL_2(r)$ with the subscripts giving degree bounds. Interpolate those polynomials from the opening. Require the same six relations at stage $6'$; eliminating $u_{6'}$ leaves five independent linear equations for its five entries.
* Impose $b=0$ on $D$. The live quadrature has nine distinct nodes including both endpoints, so degree-eight exactness fixes every combined weight. The repeated-node split is free. Set $d_i=b_i u_i$ on the suffix and $d_i=0$ on $D$. Impose $dc^j=0$ for $0\le j\le6$, using four equations to determine four left entries and the remaining three as residuals.
* Extend the six backward actions to the full tableau as row identities, after multiplying by $b$. Their input rows are $b,br,br^2,br^3,d,dr$; their target rows are given by the six formulas above with $bu$ replaced by $d$. All vanish on $D$. These rows restrict to an invertible six-by-six matrix on the suffix and hence determine the six-by-seven joining block uniquely.

The five prescribed forward actions then hold on the suffix as well. Indeed, for each input $f$ and target $g$, pair $Af-g$ with the six backward rows. For $f=1,c,c^2$ each pairing vanishes by quadrature, the adjoint integration identity and $d c^j=0$. For $f=q$ both sides vanish on the live support. For $f=Cq-\ell c^3$ the same computation reduces to the monomial $c^3$. The remaining discrepancy is supported on the suffix, where the six rows have full rank.

To verify all seed order conditions, consider words of length at most eight, split into pieces of length at most four. Through degree three the forward defects are supported on $D$. In degree four their live restrictions are multiples of $t$, by $A(Cq)=\ell t$ and the two early equations. The backward defects through degree four are spanned by $d,dr,dr^2$. Polynomial pairings follow from quadrature and the seven vanishing moments of $d$. The only extra pairings needed to kill $t$ are $b r^4 t=0$ and $d r^2 t=0$: the pairings with $br^j$ for $j\le3$ or $dr^j$ for $j\le1$ already follow by substituting $t=Ac^3-c^4/4$ into the backward actions. This proves the word conditions. In the forest induction a product of two defects first occurs in degree four. Through degree eight a product of two defects is supported on $D$ if either has degree below four. All backward words of length at most four kill every such vector. The remaining case, two degree-four defects, has live part proportional to $t^2$. Its sole additional condition is $bt^2=0$. Equivalently one may propagate the $D$-supported degree-four errors by $A,C$ up to four times; any further product before degree nine again contains a degree-at-most-four factor and satisfies the same support rule. This establishes classical order nine.

This gives eight scalar seed equations: two early equations, three remaining $d$ moments and three final pairings. The nonlinear predictor adds the three equations $R(t^2)=0$ on its three grade-eight rows. Its multiplication predecessors avoid $D$ and on the live stages all degree-four errors share the single profile. Thus the first missing quadratic term in the stage-extension lemma is precisely this square. A new stage with multipliers $m$ and normalization $z$ has profile $mt/z$. The endpoint and the three subsequent evaluations give dense order nine and five marks including the origin. See the [one-profile stage argument](../priority-work/order22-and-IIbeta.md). All eleven equations pass one interval inclusion, uniformly over the jointly enclosed visible root. A 22-stage predictor and a 25-stage adjoint therefore give classical order $9+9+2=20$ by [Theorem E](../../realization/nonlinear/build/NOTES.md).

## Order 23

[Original seven-equation construction, §2](../../realization/moderate/explicit9/NOTES.md) · [dense predictor](predictor23.py) · [adjoint equations](adjoint23.py) · [stage reconstruction](build23.py) · [full comparison](export23.log)

Use the second predictor root in the source data with the small-coefficient order-12 seed. The fourteen predictor equations isolate four normalized interior marks near 0.381082, 0.855205, 0.591340 and 0.154296. The Krawczyk box has radius $10^{-115}$ and contraction bound $1.01\times10^{-82}$. An independent evaluation encloses the prescribed values on all 3,047 trees through dense order eleven for the eleven dense rows and the five noninitial marks.

In opening coordinates let $s$ denote the polynomial variable, $J$ integration from zero, $x_1,\ldots,x_6$ the chain nodes and $d$ the scale. Form the monic nodal polynomial $\pi$ of the six physical marks $0,a,am_1,\ldots,am_4$. Up to a common nonzero scale the chain functionals are
$$
\psi_j(f)=\int_0^{1/d}\pi(1-ds)\prod_{\ell=j+1}^6(s-x_\ell) f(s)\,ds.
$$
Set $T_k=\langle\psi_0,\ldots,\psi_{k-1},\psi_1J,\ldots,\psi_kJ\rangle$. The exact opening has null-polynomial spaces of dimensions 2, 5 and 8 in degrees 7, 8 and 9. Write $u,v$ for its degree-seven basis, $F=\langle Ju,Jv\rangle$ and $G=JF+F+\langle sJu\rangle$. The opening identity puts $sJv$ in $G$. The verifier uses monomial coordinates and invertible minors for each of the following operations.

1. On the two-dimensional kernel of $T_4$ in $s\mathcal P_9$, require dependence of $\psi_4$ and $\psi_5J$.
2. Choose $W_3\in T_3$ annihilating $JG$. In the plane of rows in $T_2$ annihilating $J^2F$, impose a zero determinant on $J((s-y_2)F)$. This selects $W_2$ and ensures it kills $(s-y_2)JF$, since $sJf=J(sf)+J^2f$.
3. Choose $g\in JF\cap\ker W_2$. Impose $\psi_1 J^2g=0$.
4. In the opening degree-nine kernel choose $h$ modulo $g$ so that both $W_2$ and $W_3$ kill $h,sh,Jh$. Impose $\psi_1J^2h=0$.
5. Require dependence of $\psi_1J$ and $f\mapsto\psi_1J(sf)$ on $\langle g,h\rangle$.
6. In $T_4$ choose $n'$ independent of $W_3$ annihilating $JG$ and $Jh$. The last two equations are $n'(h)=n'(sh)=0$.

With $x_1,x_2$ fixed at the stored decimal values, these are seven rational equations in $d,a,x_3,\ldots,x_6,y_2$. The interval test gives an image radius below $4.18\times10^{-133}$ in a box of radius $10^{-85}$, uniformly over the predictor marks.

For reconstruction the first triple uses two functionals $n,n_z$ annihilating $G+\langle h\rangle$ and satisfying $n(sf)=n_z(f)$ on the degree-eight opening kernel. These equations have rank three in the four remaining coordinates (the relations on $J\langle u,v\rangle$ already hold). For the second triple set $n=n'+tW_3$, $n_z=r n+(k-rt)W_3$. Determine $t,r,k-rt$ by three linear equations on $G$ modulo $JF$, using $n_z=r n'+kW_3$. On $JF$ the relations follow by the integration identity, and on $h$ by the final two equations. For each triple the three nodes $\alpha,\beta,\gamma$ satisfy
$$
n_z(s^2 f)-(\alpha+\beta+\gamma)n(s^2 f)
 +(\alpha\beta+\alpha\gamma+\beta\gamma)n(sf)-\alpha\beta\gamma n(f)=0
$$
on its lower plane ($\langle u,v\rangle$ or $F$). Fix $\alpha$ from the stored tableau, solve linearly for $\beta+\gamma,\beta\gamma$, and separate the roots by a positive discriminant. The three successive functionals are $f\mapsto(n_z-\gamma n)((s-\beta)f)$, $n_z-\gamma n$, and $n_z-rn$. The first triple allows any $r\ne\gamma$; the second uses the solved $r$. These identities give the multiplication and integration predecessors for each triple. Adding earlier rows of the same grade recovers the stored choices of coefficients.

The $W_2$ stage leaves $\langle g,h\rangle$. Condition 5 determines the node of $W_1=\psi_1J$; its kernel leaves one line on which the node of $W_0=\psi_0$ is determined. Conditions 3 and 4 supply the integration predecessors (use the same integration identity for $W_0$). Each of the six chain stages has the preceding chain row as multiplication predecessor. The first four integration predecessors follow successively from $T_k$, the fifth from condition 1, and the sixth from full rank on $\mathcal P_{10}$ after the first five links. The reconstruction checks that rank, every node separation needed for division, and the support condition of Theorem E. The chain recurrence supplies its row conditions (H1) and (H2) for $I=6$. The predictor and reflected system have 30 stages apiece, with all six marks already available. Theorem E with $n=11,e=10$ yields order 23.

## Reproducing the certificates

Run the following from this directory, in the project Python environment, with assertions enabled. The intermediate JSON files contain dyadic endpoints. The text tableaux are rounded exports. The algebraic methods are specified by the isolated roots and reconstruction formulas. The tree audits serve as independent checks of the predictor blocks.

```sh
tmpdir=$(mktemp -d)
for branch in first a b c; do python3 -B table17.py "$branch" || exit 1; done
python3 -B build20.py "$tmpdir/order20.json"
python3 -B audit20.py "$tmpdir/order20.json"
python3 -B export20.py "$tmpdir/order20.json"
python3 -B predictor23.py "$tmpdir/predictor23.json"
python3 -B build23.py "$tmpdir/predictor23.json" "$tmpdir/order23.json"
python3 -B export23.py "$tmpdir/order23.json"
```
