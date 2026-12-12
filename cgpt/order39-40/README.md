# Explicit Runge–Kutta methods of classical orders 39 and 40

[P, I] There is a strictly explicit, real algebraic RK method with 172 stages of classical order 39 and one with 180 stages of classical order 40. The order holds for general smooth nonlinear systems. Both stage counts include the marked evaluations. The last column is the normalized bush defect at the first failed order, with componentwise powers and `c = A1`.

| Order | Full tableau | Predictor + correction | Dense order | Adjoint degree | Marks + chain length | Approximate next bush |
|---:|---|---:|---:|---:|---:|---:|
| 39 | [172 stages](../../search/solutions/s172_p39_exact_1.txt) | 87 + 85 | 19 | 18 | 12 + 8 | −6.7073107325e−11 |
| 40 | [180 stages](../../search/solutions/s180_p40_exact_1.txt) | 86 + 94 | 19 | 19 | 11 + 9 | +2.7843015048e−8 |

The exact coefficients are specified recursively by the certified 47-stage seed, rational operations and the unique real pencil roots in the intervals below. Each tableau gives one-based indices and up to 225 significant digits. Every exact coefficient differs from its printed value \(v\) by less than \(10^{-200}\max(1,|v|)\). The largest stage coefficients have magnitude about \(1.49\times10^{54}\) and \(5.20\times10^{89}\), respectively. These are existence results. The project’s heuristic enumeration suggests counts as low as 166 and 174. Attaining those counts is open in this construction. [Recipe enumeration, §9.3](../../realization/recipe_enum/NOTES.md)

## The seed in both orientations

[P, I] Take the 47-stage order-20 seed in its original orientation for the predictor. Its exact specification is the order-20 verifier’s isolated root, opening and join. Its weights vanish on the 17 unmarked stages of its 22-stage predictor. The remaining five marked stages and the 25 correction stages have stage error of valuation at least ten. The replay regenerates the seed and checks an absolute enclosure of radius \(10^{-290}\) per coefficient. [Order-20 certificate](../../realization/checks/orders20_23_exact/CHECK.md) · [Proof of seed support](../exact33-34/README.md)

[P, I] To use this same seed in reverse, let \(C=\mathrm{diag}(A\mathbf1)\). For a word \(w(A,C)\) of length at most 18 put \(u=w(J,t)1\), where \(J\) integrates from zero. Order 20 identifies \(b^TAw\mathbf1\) with \(\int_0^1 Ju\), and \(b^T(I-C)w\mathbf1\) with \(\int_0^1(1-t)u(t)\,dt\). Integration by parts gives equality. The verifier exhibits 47 independent such columns and bounds every elimination pivot away from zero. Consequently \(b^TA=b^T(I-C)\). The last column and the certified nonzero last weight imply \(c_{47}=1\). For the stage reversal matrix \(P\), the generalized seed now has \(A_*=PA^TP\), \(C_*=I-PCP\), \(z_*=Pb\) and output row \(\mathbf1^T\). It satisfies \(A_*z_*=C_*z_*\). Its word conditions follow by reversing products under the pairing \(\int_0^1 f(t)g(1-t)\,dt\), where \(J^*=J\) and multiplication by \(t\) has adjoint multiplication by \(1-t\). [Word minor and verifier](seed.py) · [Reflection proof](../reduced33-38/README.md)

## Dense order 19 in 87 or 86 stages

[P, I] Append the seed endpoint. The available polynomial functionals include evaluations at 0 and 1 and the rows \(b^TC^j\) through degree \(19-j\), obtained by grafting leaves in the seed order conditions. For a stage with desired degree \(k\), functional \(f\), and abscissa \(x\), its two predecessors must represent \(fJ\) and \(f((t-x)\,\cdot)\) through degree \(k-1\). If \(U\) is the common kernel of the available functionals at that degree, these requirements say exactly that \(f\) vanishes on \(JU\) and \((t-x)U\). A basis computed by an invertible minor enforces these as exact linear identities. The selected row and column indices, including those fixing the free choices in any overcomplete representation, are archived for replay. [Constructor](build.py) · [Order-39 indices](chart39.json) · [Order-40 indices](chart40.json)

[P, I] Append 1, 2, 3, 4, 5 and 6 such stages at degrees 12 through 17. For \(c_* =10\) or 9 interior marks, set \(y_i=(2i-1)/(2c_*+1)\), \(1\le i\le c_*\). Write \(E_yu=u(y)\) and \(I_yu=Ju(y)\). At degree 18 prepare eight rows in descending order of \(m\), each in the span of \(I_{y_1},\ldots,I_{y_m},E_{y_1},\ldots,E_{y_{m-1}}\) with coefficient one on \(I_{y_m}\). Then append the evaluations in ascending order. Triangular substitution recovers each required integral through the eighth evaluation. The verifier checks full degree-18 rank before the remaining evaluations. A pure evaluation uses the zero multiplication predecessor and hence has stage error \(O(h^{20})\). The seed endpoint and origin also meet that bound.

[P] In generalized coordinates the new signed row is \(\delta_s-m\) with \(m_i=v_i/(x-c_i)\) for the represented multiplication predecessor \(v\), and zeros off its support. The stage has input \(z_s=f(1)+mz\) and row \(g+mA\), where \(g\) represents the integration predecessor and \(f(1)\) denotes the functional on the constant polynomial. Normalizing the predictor by its nonzero inputs gives ordinary RK stages. The verifier checks every signed multiplication predecessor vanishes on the 17 unmarked seed coordinates. On the other coordinates the seed valuation is at least ten. Lemma A propagates that bound since all signed degrees here are between 12 and 18 and \(2\cdot10\ge19\). The rank at degree 18 supplies every coefficient functional of the derivative, so its integral gives dense order 19 by Lemma B. Including origin and endpoint, the two predictors supply 12 and 11 marks. [Lemmas A and B](../../realization/nonlinear/build/NOTES.md)

## Adjoint and join

[P, I] Set \(n=19\), \(e=p-n-2\), and take the physical marks \(0,a,ay_i\) with \(a=17/19\). Let \(\pi\) be their monic node polynomial, \(d=23/25\), and \(I=n+1-\deg\pi\). For the first \(I\) nodes of \((3,5,8,12,15,18,21,10,16)/23\), set
\[
 \psi_I(t^j)=d^{-j}\int_0^1\pi(1-s)s^j\,ds,\qquad
 \psi_{i-1}(u)=\psi_i((t-x_i)u).
\]
This normalizes the terminal moment for the physical matrices \(dA_*,dC_*\). Write \(F_0=\psi_0\) and \(F_i=\psi_iJ\) for \(i>0\).

| Order | Seed + endpoint | Ordinary stages by successive degrees from 12 | Variable-node preparations | Base row | Chain |
|---:|---:|---|---:|---:|---:|
| 39 | 48 | 1, 2, 3, 4, 5, 6 | 7 | 1 | 8 |
| 40 | 48 | 1, 2, 3, 4, 5, 6, 7 | 8 | 1 | 9 |

[P, I] At each preparation \(m\), descending from 7 or 8, there are \(2m\) options \(F_0,\ldots,F_m,\psi_1,\ldots,\psi_{m-1}\) restricted to degree \(e\). Imposing the integration conditions leaves a basis of \(m\) combinations \(f_j\). For a basis \(u_i\) of the previous common kernel set \(L_{ij}=f_j(tu_i)\), \(T_{ij}=f_j(u_i)\). Select the unique real root of \(\det(L-xT)=0\) within \(10^{-19}\) of the corresponding rational decimal in `CENTERS`. The verifier bounds the derivative away from zero throughout that interval and proves existence by a strict scalar interval Newton inclusion in a smaller box. A nonsingular complementary minor constructs the nullvector there. Its coefficient on \(F_m\) is certified nonzero, so the normalized combination \(G_m\) has coefficient one on \(F_m\). All of these checks include the uncertainties of prior roots. Allowing the preparation nodes to vary saves one stage per method against the same construction with fixed rational preparation nodes. [Root centers and interval verifier](pencil.py)

[P, I] At full degree-\((e-1)\) rank append the row for \(F_0+\sum G_m\), giving \(F_0\) by subtraction. Append the chain rows for \(\psi_i\) in ascending order. Their integration predecessors follow by triangular substitution in the \(G_i\), or by the certified full degree-\(e\) rank when \(i\) exceeds the preparation count. Their multiplication predecessors are the previous rows, so \(r_i(C_*-x_i)=r_{i-1}\). Thus multiplying \(r_I\) by the successive monic suffix products of the chain gives rows of degree \(e+1\) through product degree \(I-1\), and degree \(e\) at \(I\). These polynomials give a triangular basis for monomials, establishing H1 and H2 of Theorem E after scaling. The coefficient-row solve verifies admissibility at \(e\). Each component of \(r_I\) is nonzero and all reflected abscissae \(1-dc_s\) are separated from the marks, establishing H3.

[P, I] Theorem E gives classical order at least \(n+e+2\), with all marks already present and the block lengths in the first table. The assembler checks strict explicitness. The interval for \((p+1)b^T(A\mathbf1)^p-1\) excludes zero in both cases, proving the orders are exactly 39 and 40. [Theorem E and hypotheses](../../realization/nonlinear/build/NOTES.md) · [Verification log](verify.log)

## Replay

From the project root, run the following with Python, NumPy, SciPy, SymPy, mpmath, a C compiler, and FLINT discoverable via pkg-config. An optional argument selects order 39 or 40.

```sh
sh cgpt/order39-40/run.sh
```

The replay rebuilds the original seed, verifies the word minor, constructs the new tableaux and checks every byte against the archives. A separate integer interval calculation using the printed coefficients and their export-error bound encloses every bush residual through the advertised order and separates the next one from zero. Each subprocess runs single-threaded with the project resource limit. [Replay script](run.sh) · [Independent decimal audit](audit.py)

[N] On three coupled quadratic vector fields (seeds 17, 43 and 101) the audit compares Taylor coefficients of the printed tableaux at 275 decimal digits to independently generated exact rational solution coefficients. The largest component error, scaled by the larger of one and the exact coefficient magnitude, was \(9.24\times10^{-92}\) or less through order 39 and \(8.50\times10^{-84}\) or less through order 40. Each system also detects the first failed order. The largest sampled resident set in this replay was 108 MiB. [Verification log](verify.log)

[P] denotes a deduction, [I] a rigorous interval computation, and [N] a numerical test.
