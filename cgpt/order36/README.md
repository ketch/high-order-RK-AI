# An explicit Runge–Kutta method of classical order 36

The real algebraic tableau has 174 stages, with a 118-stage predictor of dense order 20 and a 56-stage adjoint of degree 14. [Tableau](../../search/solutions/s174_p36_dense20_1.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) · [Exact construction](method36.py) · [Verification](verify.log)

## Dense order 20

Retain the first 94 stages of the [order-35 predictor](../order35/README.md). Its dense order-19 formula has zero coefficients on the eight discarded stages, as the constructor checks. The five retained evaluations at \(T=\{0,1/5,2/5,3/5,4/5\}\) already have state error \(O(h^{20})\). At eleven further nodes, evaluation of the dense polynomial achieves the same accuracy. Multiplying the corresponding stage derivatives by \(h\) therefore gives point evaluations accurate through order 20 in the increment.

The eleven nodes are the roots of a monic polynomial \(Q\) of degree eleven. Set \(y_0=0\), \(y_i=(200i-1)/1000\) for \(1\le i\le4\), and
\[
W_i(t)=\prod_{s\in T}(t-s)\prod_{j=1}^{i-1}(t-y_j).
\]
Determine \(Q\) by the eleven rational equations
\[
\int_{y_{i-1}}^{y_i}W_i(t)Q(t)t^k\,dt=0,
\qquad 0\le k<m_i,\qquad (m_1,m_2,m_3,m_4)=(5,3,2,1).
\]
Exact rational elimination certifies uniqueness. Real-root isolation gives eleven distinct simple roots in \((0,1)\); interval division in the interpolation checks separation from the nodes used alongside them.

At each of the four nodes \(y_i\), integrate the interpolant on the available nodes and append the resulting evaluation stage. At step \(i\) there are \(15+i\) available nodes. For any polynomial in \(\mathcal P_{19}\), the interpolation remainder has the form \(W_i Qr\) with \(\deg r\le4-i\). Its integral on \([0,y_i]\) vanishes. Indeed, on each subinterval indexed by \(j\le i\), the multiplier \((W_i/W_j)r\) has degree at most \(4-j<m_j\). This proves exact integration of every term of the scaled exact derivative through order 20. Each appended stage consequently has state error \(O(h^{21})\).

After four such stages, the twenty evaluation rows span the dual of \(\mathcal P_{19}\). Integration of their Lagrange interpolant gives dense order 20. Append nine further evaluations at \(1/19,3/19,\ldots,17/19\). The count is \(94+11+4+9=118\).

## Classical order and verification

The origin and the thirteen degree-20 evaluation stages supply fourteen marks, scaled by \(17/19\). Rebuild the [certified degree-14 adjoint](../order33/README.md) at scale \(23/25\) with the polynomial on these new marks. The chain length is \(20+1-14=7\). The same preparation identities give the integration and multiplication predecessors. The script verifies the ranks, nonzero terminal weights and separation of reflected nodes from all marks. [Theorem E](../../realization/nonlinear/build/NOTES.md) gives classical order at least \(20+14+2=36\) for general nonlinear systems. With componentwise powers and \(c=A\mathbf1\), the certified bound \(-1.003\times10^{-8}<37b^Tc^{36}-1<-1.002\times10^{-8}\) proves failure at order 37. The tableau file gives rational interval endpoints and 150-significant-digit decimal coefficients, each with error below \(10^{-149}\max(1,|x|)\) for its exact value \(x\).

Run `sh cgpt/order36/run.sh` in the project root with SymPy and mpmath installed. It regenerates both seed enclosures, reconstructs the tableau, checks strict explicitness and the normalized order-37 bush defect, compares the decimal export byte for byte, and tests the exported coefficients on three nonlinear Taylor-series problems at 185 decimal digits.
