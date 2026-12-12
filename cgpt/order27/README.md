# An 88-stage explicit Runge–Kutta method of order 27

For general nonlinear systems the construction gives
\[
57\le s_{\min}(27)\le 88 .
\]
The previous constructed count in the project's [table](../../realization/nonlinear/build/table.log) was 93, tested in a prime field. This closes five of the 36 stages between that count and the lower bound. The [higher-order search](../../realization/moderate/explicit3/NOTES.md) also projects 86 at order 27. Its count is marked heuristic.

The exact tableau is specified by [construct.py](construct.py) and the joining formula in [Theorem E](../../realization/nonlinear/build/NOTES.md), using two previously certified real algebraic seeds. [s88-p27.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)](s88-p27.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) is its decimal approximation with one-based indices. The polynomial moment problems below have rational data. Interval arithmetic is used to verify strict inequalities involving the seed coefficients and to enclose the final tableau.

## The 47-stage predictor

Use the [28-stage order-15 seed](../../realization/checks/order15_28/CHECK.md) and append its endpoint evaluation. Write \(E_y(f)=f(y)\), \(I_y(f)=\int_0^yf(t)\,dt\), and \(Jf(t)=I_t(f)\). The initial rows are the origin and endpoint evaluations and the weights \(b^TC^j\), representing \(f\mapsto\int_0^1 t^j f(t)\,dt\) through degree \(14-j\). The moment identities come from grafting leaves at the root in the classical order conditions. The same conditions, with one nontrivial branch at the root, give the weighted stage-error cancellations (R2) of Theorem E's construction. The seed proof, Sections 5–6, puts every stage-tree defect through degree six on stages 2–8 and 11, all of weight zero. Thus every stage used by these weight rows has error valuation at least seven. This is sufficient for all signed predictor rows used here, whose degree is at most twelve.

For a current set of rows let \(U_j\subseteq\mathcal P_j\) be the common kernel of the functionals available at degree \(j\). A row with target \(\nu\) at abscissa \(x\) can be added at degree \(j+1\) if \(\nu\) kills both \(JU_j\) and \((t-x)U_j\). This makes the integration and multiplication predecessor equations solvable. Lemma A gives the stage and preserves the valuation bound. For an evaluation at its own node the multiplication predecessor is zero, so it suffices to have the integration predecessor.

First add six stages of degrees \(9,10,10,11,11,11\). Then fix
\[
 (y_1,y_2,y_3,y_4)=(1,3,6,9)/11 .
\]
In descending order \(k=4,3,2,1\), add one degree-twelve row in the span of \(I_{y_1},\dots,I_{y_k},E_{y_1},\dots,E_{y_{k-1}}\). Rational elimination imposes the two predecessor conditions and checks the coefficient of \(I_{y_k}\) is nonzero. Append the four evaluations in ascending order. At each step the earlier evaluations and integrals make the next integral available. The degree-twelve rows now span \(\mathcal P_{12}^*\), giving dense order thirteen by Lemma B. Four further evaluations at \((2,4,7,10)/11\) supply the remaining marks. Including zero and the endpoint, there are ten marks, scaled in physical time by \(a=2/3\). The stage count is \(28+1+6+4+4+4=47\).

## The 41-stage adjoint

A time reflection avoids a separate search for a seed with nonzero weights. Let \((A,b,c)\) be the [certified 19-stage order-12 tableau](../../realization/checks/one_more_order12_nonlinear/CHECK.md) and let \(P\) reverse stage order. Its generalized linear reflection has
\[
 A_* = P A^T P,\qquad C_* = I-PCP,\qquad z_* = P b,\qquad \beta_*^T=\mathbf1^T .
\]
Here \(C=\operatorname{diag}(c)\). The seed identity \(b^T A=b^T(I-C)\) gives \(A_*z_*=C_*z_*\). For a word in integration and multiplication, transpose reverses its letters. Under the pairing \(\int_0^1 f(t)g(1-t)\,dt\), integration is self-adjoint and multiplication by \(t\) is adjoint to multiplication by \(1-t\). Thus the reflected system has the seed's linear word order, and every entry of its output row is one. Its first abscissa is zero, with nonzero input, so a rescaled first coordinate gives exact evaluation at zero. Append the endpoint at one. The zero weights of the original seed are allowed as inputs of this generalized linear system.

Apply Theorem E with \(n=13\), \(e=12\), and \(I=n+1-10=4\). Let \(\pi\) be monic on the ten physical marks and \(d=3/7\). In unscaled adjoint time the top functional is
\[
 \psi_4(f)=d^{-1}\int_0^1\pi(1-s)f(s/d)\,ds .
\]
Take \((x_1,x_2,x_3,x_4)=(3,9,14,18)/17\), define \(\psi_{j-1}(f)=\psi_j((t-x_j)f)\), and set \(F_0=\psi_0\), \(F_j=\psi_j\circ J\) for \(j\ge1\).

After the 20-stage starting block, add twelve rows of degrees \(8,9,9,10,10,10,11,11,11,11,12,12\). In descending order \(k=4,3,2,1\), prepare a degree-twelve row \(G_k\) in the span of \(F_0,\ldots,F_k,\psi_1,\ldots,\psi_{k-1}\), with nonzero coefficient on \(F_k\). A fifth degree-twelve row realizes \(F_0+\sum_k G_k\). Subtraction gives \(r_0\) for \(F_0\). In ascending order add four degree-thirteen rows \(r_j\) for \(\psi_j\) using \(F_j\) as integration predecessor and \(r_{j-1}\) as multiplication predecessor. Consequently
\[
 r_j(C_*-x_j I)=r_{j-1}
\]
in the extended coordinates. The actual signs in the construction follow by taking \(m_i=-(r_{j-1})_i/(c_i-x_j)\) and \(r_j=(-m,1)\). The row \(r_4 C_*^i\) has degree thirteen for \(i<4\) and degree twelve for \(i=4\). These identities give (H1) and (H2) after scaling. The degree-twelve coefficient rows span the full dual. Every entry of \(r_4\) is nonzero and all reflected abscissae avoid the ten marks, giving (H3). These last two assertions are strict interval tests. The adjoint count is \(20+12+5+4=41\).

Theorem E gives classical order \(13+12+2=27\). The normalized order-28 bush condition has defect \(28 b^T c^{27}-1\) strictly between 0.00227 and 0.00228, so the order is exactly 27. The power of \(c\) is componentwise.

## Reproduction and independent tests

From the repository root, run

```sh
python3 -B cgpt/order27/construct.py
python3 -B realization/checks/tools/forest_random.py cgpt/order27/s88-p27.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 88 27 7 145
python3 -B realization/moderate/explicit2/series_test.py cgpt/order27/s88-p27.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 88 27
```

The constructor checks each rational row representation, each predictor normalization, and each adjoint support inequality. Generalized predictor rows are normalized by diagonal similarity before joining, which gives the ordinary explicit tableau. The export propagates the certified seed enclosures through the join. Its scaled coefficient error is bounded by \(1.6\times 10^{-65}\), where the scale is the larger of one and the absolute coefficient. The independent randomized forest-span test and the three nonlinear series tests read only the decimal tableau. See [certificate.log](certificate.log), [forest.log](forest.log), and [series.log](series.log).
