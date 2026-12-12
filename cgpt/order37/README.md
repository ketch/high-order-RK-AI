# A 191-stage explicit Runge–Kutta method of classical order 37

The tableau joins a 135-stage predictor of dense order 21 to a 56-stage adjoint of degree 14. The coefficients are real algebraic. The certified error of each printed coefficient is less than \(10^{-149}\max(1,|x|)\) for its exact value \(x\). [Tableau](../../search/solutions/s191_p37_dense21_1.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) · [Exact specification](method37.py) · [Verification log](verify.log)

## Dense predictor

Keep the first 109 stages of the [order-36 predictor](../order36/README.md). The constructor verifies that every degree-20 dense-output row vanishes on the nine discarded stages. At five nodes, namely zero and \(x_i=(200i-1)/1000\) for \(1\le i\le4\), this prefix already has evaluations of state error \(O(h^{21})\). Evaluate the dense formula at twelve additional nodes to the same accuracy. After multiplication by the step size, these stage derivatives agree with the exact scaled derivative through order 21.

Set \(y_0=0\), \(y_i=(200i-2)/1000\) for \(1\le i\le4\), and define
\[
W_i(t)=t\prod_{j=1}^4(t-x_j)\prod_{j=1}^{i-1}(t-y_j).
\]
The twelve additional nodes are the roots of the monic degree-12 polynomial \(Q\) satisfying
\[
\int_{y_{i-1}}^{y_i}W_i(t)Q(t)t^k\,dt=0,
\qquad 0\le k<m_i,\qquad (m_1,m_2,m_3,m_4)=(6,3,2,1).
\]
The constructor inverts this rational moment matrix exactly and isolates twelve simple real roots in \((0,1)\). Interval division checks every node separation used in interpolation.

Append four evaluations at \(y_1,\ldots,y_4\) in that order. At step \(i\), integrate the derivative interpolant on the \(16+i\) available nodes from zero to \(y_i\). For a polynomial of degree at most 20, the interpolation remainder factors as \(W_iQr\), with \(\deg r\le4-i\). On the subinterval indexed by \(j\le i\), the multiplier \((W_i/W_j)r\) has degree at most \(4-j<m_j\). Thus the remainder integrates to zero on every contributing subinterval. The integration row is exact through polynomial degree 20, giving state error \(O(h^{22})\) at the new stage.

After these four stages, 21 distinct evaluation nodes determine the entire derivative interpolant on polynomials of degree at most 20. Integrating it to an arbitrary argument gives dense order 21. Append ten evaluations at \(1/23,3/23,\ldots,19/23\). This gives \(109+12+4+10=135\) stages.

## Join and check

The origin and fourteen new degree-21 evaluations give fifteen physical marks after scaling by \(17/19\). Rebuild the [degree-14 adjoint](../order33/README.md) with the polynomial on these marks and adjoint scale \(23/25\). The chain length is \(21+1-15=7\). The earlier triangular preparation argument gives the required predecessor identities. The program verifies the ranks, nonzero terminal weights and separation of reflected nodes from every mark for the new data. [Theorem E](../../realization/nonlinear/build/NOTES.md) gives classical order at least \(21+14+2=37\) for general nonlinear systems. The certified inequality \(6.031901679641\times10^{-10}<38b^Tc^{37}-1<6.031901679643\times10^{-10}\), with \(c=A\mathbf1\) and componentwise powers, proves failure at order 38.

Run `sh cgpt/order37/run.sh` in the repository root with Python, SymPy and mpmath. The script reconstructs both certified seeds, verifies the new tableau, compares the decimal coefficients byte for byte with the stored file, and runs three independent nonlinear Taylor-series tests at 185 decimal digits.
