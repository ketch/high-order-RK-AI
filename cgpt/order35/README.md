# An explicit Runge–Kutta method of classical order 35 with 158 stages

The construction uses a 102-stage predictor of dense order 19 and a 56-stage reflected adjoint of degree 14. The coefficients are real algebraic. Each stored decimal has certified error below \(10^{-149}\max(1,|x|)\) for its exact coefficient \(x\). [Tableau](../../search/solutions/s158_p35_dense19_1.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) · [Constructor](method35.py) · [Verification log](verify.log)

## The predictor

Start with the first 77 stages of the [order-34 predictor](../order34/README.md). Its dense order-18 formula is supported entirely on these stages, as the constructor checks. Evaluations at zero and one are available at degree 18, the latter from the endpoint of the 39-stage order-18 seed. Evaluating the dense output at any new node gives a stage with state error \(O(h^{19})\), hence a stage increment representing point evaluation through degree 18.

Set \(y_i=i/5\) for \(0\le i\le4\), and put
\[
W_i(t)=t(t-1)\prod_{j=1}^{i-1}(t-y_j).
\]
Choose the monic degree-13 polynomial \(Q\) satisfying
\[
\int_{y_{i-1}}^{y_i} W_i(t)Q(t)t^k\,dt=0,
\qquad 0\le k<m_i,\qquad (m_1,m_2,m_3,m_4)=(7,3,2,1).
\]
The script solves the square rational system exactly and isolates thirteen distinct simple real roots in \((0,1)\). Append evaluations of the order-18 predictor at these roots. The three surplus moment equations on the first interval fix the remaining degrees of freedom.

**Why the next four stages attain degree 19.** Append evaluations successively at \(y_1,\ldots,y_4\). At step \(i\), interpolate the derivative using the two endpoints, the thirteen roots of \(Q\), and the preceding \(i-1\) evaluations. For a polynomial of degree at most 18, the interpolation remainder is \(W_i Qr\) with \(\deg r\le4-i\). Its integral from zero to \(y_i\) vanishes. Indeed, on subinterval \(h\le i\), the multiplier \((W_i/W_h)r\) has degree at most \(4-h<m_h\), so the defining orthogonality applies there. Integrating the interpolant therefore reproduces the exact integral on all of \(\mathcal P_{18}\). The available stage increments agree with the exact derivative through the term of order \(h^{19}\) in the step size, yielding stage state error \(O(h^{20})\).

There are now nineteen distinct evaluation rows on \(\mathcal P_{18}\). Integrating their Lagrange interpolant up to any argument supplies dense order 19. Append eight more degree-19 evaluations at \((1,3,5,7,9,11,13,15)/17\). The count is \(77+13+4+8=102\). The twelve new degree-19 evaluations and the origin supply the thirteen marks.

## Join and reproduction

Scale the predictor by \(17/19\) and rebuild the [order-33 adjoint](../order33/README.md) at scale \(23/25\) using the new polynomial on the thirteen physical marks. Its required chain length is \(19+1-13=7\). The verifier checks the predecessor minors, full degree-14 rank, nonzero terminal weights, and separation from the marks. [Theorem E](../../realization/nonlinear/build/NOTES.md) gives classical order at least \(19+14+2=35\). The certified bounds \(6.6935229831\times10^{-12}<36 b^T c^{35}-1<6.6935229833\times10^{-12}\), with componentwise powers, exclude order 36.

Run `sh cgpt/order35/run.sh` from the repository root with Python, SymPy and mpmath. The script rebuilds both seed enclosures, checks the construction, compares the exported tableau byte for byte, and evaluates three nonlinear Taylor-series problems at 185 decimal digits.
