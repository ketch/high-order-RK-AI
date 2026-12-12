# Order 31 for nonlinear explicit Runge–Kutta methods

There is a **116-stage real algebraic method of classical order exactly 31**. A separate **113-stage numerical tableau** passes the nonlinear order tests through order 31. The lower bound is 67. The smallest earlier constructed count I found was 118, checked in a prime field. Relative to that benchmark, the two constructions save two and five stages, respectively. The earlier projections of 108 and 109 stages at this order remain below both tableaux.

| Stages | Predictor | Adjoint | Coefficients | Verification |
|---:|---:|---:|---|---|
| 116 | 60 | 56 | [decimal enclosure centres](s116-p31-exact.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md), [exact specification](exact.py) | [certificate](certificate.log), [forest test](forest116.log), [nonlinear series](series116.log) |
| 113 | 57 | 56 | [decimal tableau](s113-p31.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md), [constructor](construct.py) | [forest test](forest113.log), [nonlinear series](series113.log) |

The [finite-field comparison](../lower-bound-slack-constructions.md), [lower bound](../../realization/nonlinear/build/table.log), and [projected counts](../../realization/moderate/explicit4/NOTES.md) give the benchmarks.

## Nine quadrature nodes on three intervals

The certified construction uses the [28-stage order-15 seed](../../realization/checks/order15_28/CHECK.md). Write \(E_x f=f(x)\), \(I_x f=\int_0^x f(t)\,dt\), and \(Jf(x)=I_x f\). A derivative row of degree \(j\) reproduces its functional on the exact derivative series through the term of order \(h^{j+1}\).

Set \(y_0=0\), \((y_1,y_2,y_3)=(1/4,1/2,3/4)\). Define a monic degree-nine polynomial \(Q\) by
\[
 \int_{y_{j-1}}^{y_j}
 t(t-1)Q(t)\prod_{i=1}^{j-1}(t-y_i)t^k\,dt=0,
 \qquad 0\le k<m_j,\qquad (m_1,m_2,m_3)=(4,3,2).
\]
These are nine linear equations over the rationals. On the interior of each interval the weight multiplying \(Q(t)t^k\) has constant strict sign. Orthogonality requires at least \(m_j\) sign changes there, as follows by testing against the polynomial with the sign-change points as roots. Applied to the homogeneous problem of degree at most eight, this proves uniqueness and hence existence of the monic solution. Applied to \(Q\), it gives nine simple real roots distributed as \(4+3+2\). The constructor computes the rational polynomial and isolates every root.

Suppose degree-14 evaluation rows are available at 0, 1 and the nine roots. To evaluate at \(y_1\) one degree higher, interpolate an arbitrary \(f\in\mathcal P_{14}\) at those eleven nodes. The remainder is \(t(t-1)Q(t)\) times a cubic, whose integral over the first interval is zero. Thus \(I_{y_1}\) is represented at degree 14 and a single explicit stage gives \(E_{y_1}\) at degree 15. On the second interval use the enlarged node set including \(y_1\). The quotient now has degree at most two. On the third, include \(y_2\) as well and the quotient has degree at most one. Adding the already represented preceding interval integrals gives \(I_{y_2}\) and \(I_{y_3}\) successively.

There are now fourteen distinct evaluation nodes. Their degree-fourteen nodal polynomial has zero integral on the first three intervals by precisely the same orthogonality conditions. It has constant strict sign on \((3/4,1)\), so its integral on \([0,1]\) is nonzero. The seed weight row represents that last functional on \(\mathcal P_{14}\) by classical order 15. It supplies the fifteenth independent row and gives dense order 15. Four more degree-15 evaluations at \((2,5,8,11)/13\) give the remaining interpolation marks.

This quadrature argument works at other degrees. With a prescribed starting node polynomial and successively appended interval endpoints, choose the free node polynomial by imposing orthogonality on each interval through the degree of the corresponding interpolation quotient. Each appended endpoint reduces the next required degree by one. Disjoint intervals and constant-sign weights give a real-root certificate whenever the numbers of constraints sum to the chosen degree.

## Constructing the initial evaluation rows

Append the endpoint evaluation to the order-15 seed, then ten rows of degrees \(9,10,10,11,11,11,12,12,12,12\). At this point the common kernel \(U\) of available degree-twelve functionals has dimension four. Let \(z_1,\ldots,z_5\) be the first five roots of \(Q\) in increasing order. In descending order of \(k=5,\ldots,1\), construct a degree-thirteen row in
\[
 I_{z_k}+\operatorname{span}\{ I_{z_i}, E_{z_i}:i<k\}.
\]
For its abscissa \(x\), impose vanishing on \(JU+(t-x)U\). This makes both predecessor rows available in Lemma A of the [nonlinear construction](../../realization/nonlinear/build/NOTES.md). The program solves a square minor with certified nonzero pivots and checks that each of the first four rows cuts the kernel dimension by one. The seed certificate makes all stage errors through degree six vanish on the support of its weighted rows. Thus every signed row used here, of degree at most thirteen, meets the quadratic-error threshold \(2v\ge14\). Ascending through the five roots makes each integral available in turn. Their five evaluations complete the degree-thirteen dual. The next four roots can therefore be evaluated directly at degree fourteen. All higher stages in this predictor are evaluations.

The predictor count is \(28+1+10+5+9+3+4=60\). Its nine marks are the origin, the seed endpoint and the seven degree-fifteen evaluations, scaled by \(a=17/19\). The exact arithmetic checks all required ranks and stage normalizations. When a target belongs to a rectangular moment system by the predecessor or quadrature argument, the program solves an invertible minor of its established rank.

## The 56-stage adjoint

Reflect and transpose the [certified 25-stage order-14 seed](../../realization/checks/order14_nonlinear/CHECK.md) and append its endpoint. The seed identity \(b^TA=b^T(I-C)\) gives consistency after reflection, and the reflected output row is all ones. The [order-27 construction](../order27/README.md) gives the word-order argument for reflection.

Take \(n=15\), \(e=14\), \(I=n+1-9=7\), \(d=23/25\) in Theorem E. For the monic polynomial \(\pi\) on the physical marks put
\[
 \psi_7(f)=d^{-1}\int_0^1 \pi(1-s)f(s/d)\,ds,\qquad
 \psi_{i-1}(f)=\psi_i((t-x_i)f),
 \qquad (x_i)=(3,5,8,12,15,18,21)/23 .
\]
Add fifteen generic rows of degrees 9 through 13 with multiplicities 1 through 5. Write \(F_0=\psi_0\), \(F_i=\psi_i\circ J\) for \(i>0\). For \(k=7,\ldots,1\) prepare a degree-fourteen row in the span of \(F_0,\ldots,F_k,\psi_1,\ldots,\psi_{k-1}\) with nonzero coefficient on \(F_k\), imposing the two predecessor constraints. One more row realizes the sum of the prepared functionals and \(F_0\), making \(F_0\) available by subtraction. The seven successive degree-fifteen rows for \(\psi_i\) now have their integration predecessors. Choosing the previous chain row as multiplication predecessor gives \(r_i(C-x_i)=r_{i-1}\). Thus the last row multiplied by \(C^j\) has degree fifteen for \(j<7\) and degree fourteen for \(j=7\). The constructor checks the full degree-fourteen dual, full support of the last row, and separation of all reversed nodes from the marks. The count is \(25+1+15+8+7=56\).

Theorem E gives classical order \(15+14+2=31\) for general nonlinear systems. The exact-real construction bounds \(32b^Tc^{31}-1\) strictly between \(-8.5\times10^{-11}\) and \(-8.3\times10^{-11}\), proving the order is exactly 31. All powers of \(c\) are componentwise.

## A shared quadratic correction for the 113-stage tableau

The [32-stage order-16 seed](../../realization/one_more/order16/NOTES.md) has one observed leading error profile on its live stages. Write these errors as \(e_i=h^7t_i T+O(h^8)\) for a common vector \(T\). The profile propagates to the signed stages by the linear stage-error recurrence. At degree fourteen the extra condition for a nominal row \(r\) to reproduce its functional on the nonlinear derivative is \(r(t^2)=0\). A tall-tree defect supplies the scalar coordinates \(t_i\) up to an irrelevant common factor.

Stages 28 and 29 have the same abscissa and different leading errors. Evaluate once at the arithmetic mean of their stage states. With \(m\) the index of this additional stage, the row
\[
 D=\delta_{28}+\delta_{29}-2\delta_m
\]
has zero polynomial moments and zero linear stage-error moments, since the three abscissae coincide and their stage states satisfy the same affine identity. But \(D(t^2)=(t_{28}-t_{29})^2/2\ne0\). For every nominal degree-fourteen row use
\[
 \widehat r=r-\frac{r(t^2)}{D(t^2)}D .
\]
One extra evaluation supplies the quadratic correction for every such row. The predictor uses the seed and its endpoint, that midpoint, ten generic rows, six prepared rows, and seven marked evaluations, giving 57 stages. An adjoint of the same 56-stage design produces the 113-stage tableau. The two constructions have different marks and coefficients. The order-16 seed and its profile have numerical verification; an existence certificate for that seed would be needed in a proof using this route.

## Reproduction

From the repository root, with Python, SymPy and mpmath, these commands rebuild both tableaux in a new directory and compare them with the saved files.

```sh
out=$(mktemp -d)
python3 -B cgpt/order31/exact.py "$out"
python3 -B cgpt/order31/construct.py "$out"
cmp "$out/s116-p31-exact.txt" cgpt/order31/s116-p31-exact.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
cmp "$out/s113-p31.txt" cgpt/order31/s113-p31.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
python3 -B realization/checks/tools/forest_random.py "$out/s113-p31.txt" 113 31 7 155
python3 -B realization/moderate/explicit2/series_test.py "$out/s113-p31.txt" 113 31
```
