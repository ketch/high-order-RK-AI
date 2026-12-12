# A 209-stage explicit Runge–Kutta method of classical order 38

The tableau has real algebraic coefficients. Its construction combines a 153-stage predictor of dense order 22 with a 56-stage adjoint of degree 14. [Tableau](../../search/solutions/s209_p38_dense22_1.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) · [Exact specification](method38.py) · [Verification log](verify.log)

## Predictor

Retain the first 125 stages of the [order-37 predictor](../order37/README.md). The script verifies that all rows of the dense order-21 formula vanish on the ten discarded stages. At zero and the four nodes \(x_i=(200i-2)/1000\), the retained stages have state error \(O(h^{22})\). Evaluate the dense formula at thirteen additional nodes. The scaled derivatives at these eighteen nodes agree with those of the exact solution through order 22 in the step size.

Let \(y_0=0\), \(y_i=(200i-3)/1000\) for \(1\le i\le4\), and
\[
 W_i(t)=t\prod_{j=1}^4(t-x_j)\prod_{j=1}^{i-1}(t-y_j).
\]
The thirteen additional nodes are the roots of the monic degree-13 polynomial \(Q\) determined by
\[
 \int_{y_{i-1}}^{y_i} W_i(t)Q(t)t^k\,dt=0,
 \qquad 0\le k<m_i,\qquad(m_1,m_2,m_3,m_4)=(7,3,2,1).
\]
The script solves the rational moment system exactly and isolates thirteen distinct simple real roots in \((0,1)\). Interval division checks separation of every pair of nodes used together in a Lagrange basis.

Append an evaluation at each \(y_i\) in ascending order by integrating the interpolant on the \(17+i\) available nodes. For a polynomial of degree at most 21 the remainder is \(W_i Qr\), where \(\deg r\le4-i\). On subinterval \(j\le i\), the multiplier \((W_i/W_j)r\) has degree at most \(4-j<m_j\). The defining moments therefore make the integral of the remainder vanish on each subinterval and hence on \([0,y_i]\). This yields state error \(O(h^{23})\) at the new stage. After the fourth evaluation, twenty-two distinct nodes determine every derivative polynomial through degree 21. Integrating its interpolant to an arbitrary point gives dense order 22.

Append eleven evaluations at \(1/29,3/29,\ldots,21/29\). The predictor count is \(125+13+4+11=153\).

## Join and verification

The origin and fifteen new degree-22 stages give sixteen marks after scaling by \(17/19\). Rebuild the [degree-14 adjoint](../order33/README.md) at scale \(23/25\) for the node polynomial of these marks. The chain length is \(22+1-16=7\). The triangular preparation identities give the predecessors, and the verifier checks the required rank, terminal support and separation of physical marks from reflected nodes. [Theorem E](../../realization/nonlinear/build/NOTES.md) gives classical order at least \(22+14+2=38\) on general nonlinear systems. With componentwise powers and \(c=A\mathbf1\), the certificate places \(39b^Tc^{38}-1\) strictly between \(-2.060\times10^{-8}\) and \(-2.059\times10^{-8}\). This excludes order 39. Each printed coefficient has certified error below \(10^{-148}\max(1,|x|)\) for its exact value \(x\).

Run `sh cgpt/order38/run.sh` in the repository root with Python, SymPy and mpmath installed. It rebuilds the seed enclosures, verifies the tableau and the order-39 bush defect, compares the regenerated coefficient file byte for byte, and tests the printed coefficients on three nonlinear Taylor-series systems at 185 decimal digits.
