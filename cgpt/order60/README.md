# Classical order 60 in 348 explicit stages

**[P, X, I] An explicit Runge–Kutta method with rational coefficients has classical order exactly 60 for general smooth nonlinear systems.** With the project’s lower bound, this gives \(178\le S(60)\le348\) in characteristic zero. A previous construction attained 348 in finite fields with a different split, 186 predictor stages and 162 correction stages. The construction here uses 181 and 167, respectively. The minimum remains open. [Complete tableau](../../search/solutions/s348_p60_rational_1.txt) · [Lower bound](../../figures/lower_bounds.txt) · [Earlier stage counts](../../realization/nonlinear/build/results.jsonl) · [Scope of the earlier computation](../../realization/nonlinear/build/NOTES.md)

| Construction step | New stages | Cumulative stages |
|---|---:|---:|
| Dense order 14, with reusable evaluations at \(0,1/31,2/31,3/31,4/31\) | 49 | 49 |
| Extend to dense order 29, with reusable evaluations at \(0,1/37,\ldots,7/37\) | 117 | 166 |
| Evaluate the predictor at the other 15 marks | 15 | 181 |
| Add the reflected correction | 167 | **348** |

## How to check classical order

[P] Write \(Jp(t)=\int_0^t p(s)\,ds\). A signed row with target functional \(f\) of degree \(k\) at node \(x\) requires two predecessor rows on \(\mathcal P_{k-1}\), representing \(p\mapsto f(Jp)\) and \(p\mapsto f((t-x)p)\). For nonlinear use, the support of the multiplication predecessor must have stage-error valuation at least \(v\), with \(2v\ge k+1\) and \(v\le k+1\). Lemmas 0, A and B give good derivative rows, stage-error valuations, and dense output from a full set of coefficient functionals. On the linear side the analogous two identities give the required word moments by induction. [Lemmas and Theorem E](../../realization/nonlinear/build/NOTES.md)

[X, I] The starting 15 rows are specified by small rational abscissae and moments. They include an 11-stage dense-order-6 opening. Their order is certified along with the subsequent stages by directly multiplying out both sparse predecessor identities on every monomial. At stage 41 the method begins four integral preparations and four marked evaluations. The resulting degree-13 moment minor has rank 14. For the extension from dense order 14, the 14 dense derivative coefficient rows are available for integration and the five marked evaluations have valuation at least 15. The code represents the derivative rows in 14 slots of the first block and expands them on the original stages. This costs no new stages. The upper extension uses six further layers, a sequence of integrated functionals, seven integral preparations beginning after stage 152, and seven evaluations. Its degree-28 moment minor has rank 29. The replay verifies support restrictions, all coincident-node divisions, and nonzero predictor normalizations. [Rational seed](open6.json) · [Predictor construction and checks](method.py) · [Shared moment recurrences](../order50/moments.py)

### Rational certificate for the preparations

[P, X, I] For a prescribed list of trial functionals \(T_0,\ldots,T_{q-1}\), prepare a row for \(f=T_0+\sum_{j>0}a_jT_j\). Let \(L\) contain selected degree-\(k-1\) predecessor moment rows. Choose columns \(D\) for which \(L_D\) is square and invertible. For each trial, let \(G_j=T_jJ\) and \(M_j=T_j((t-x)\,\cdot)\). For either target row \(V\), the only possible representation on those pivot columns has weights \(w=V_D L_D^{-1}\). It suffices to annul the residual \(V-wL\) on the complementary columns.

The verifier stacks **every** complementary residual for both targets in a matrix \(C\), with one column for each trial. It selects columns \(D'\) from the trials other than \(T_0\), verifies that \(C_{D'}\) is square and invertible, and defines the nonzero-index coefficients on these columns by \(-C_{D'}^{-1}C_0\). All other free coefficients are set to zero. Thus both predecessor identities hold over \(\mathbb Q\) by construction. A modular computation at \(p=1000000007\) selects nonsingular minors. Every inverse is checked modulo that prime and enclosed over the reals at 6144-bit precision. When there are no complementary columns, the distinguished trial itself suffices. [Implementation of both solves](preparations.py)

[P] For the predictor the trials are integrals \(I_j(p)=(Jp)(y_j)\) and evaluations \(E_j(p)=p(y_j)\). The preparation for \(I_j\) uses coefficient one on that integral and may use earlier integrals and evaluations. Preparing in descending order and evaluating in ascending order then supplies every requested integration predecessor by triangular substitution. Pure evaluation stages have zero multiplication predecessor. This gives the seven new reusable degree-29 evaluations within the 166 predictor stages. [Predictor preparations](preparations.py)

### Endpoint correction

[P, X, I] Use \(n=e=29\), \(I=7\), and \(d=23/25\). There are \(n+1-I=23\) marks. Let \(\pi\) be their monic vanishing polynomial. The terminal functional before scaling has moments
\[
 \eta(t^j)=d^{-j}\int_0^1\pi(1-s)s^j\,ds,\qquad 0\le j\le36.
\]
For seven chain nodes \(x_i=(3(i-1)+7)/89\), put \(\psi_7=\eta\) and \(\psi_{i-1}(p)=\psi_i((t-x_i)p)\). The linear prefix has 152 stages and its available degree-28 rows have codimension six. Seven descending preparations provide \(\psi_iJ\) modulo earlier prerequisites. A base stage realizes \(\psi_0\) at degree 29. Each of the seven subsequent chain stages realizes \(\psi_i\) at degree 30, using the preceding stage as its multiplication predecessor. The full degree-29 minor has rank 30. The successive monic suffix products of degrees 0 through 6 form a basis of \(\mathcal P_6\); adjoining the product of degree 7 gives a basis of \(\mathcal P_7\). This proves H1 and H2 of Theorem E after scaling. [Correction and triangular substitution](method.py)

[I, X] The terminal signed row has exactly two zero entries, stages **2 and 159** in unreversed one-based numbering, at nodes \(3/55\) and \(8/113\). Both have singleton-zero enclosures. Every other entry is separated from zero. The code checks H3 at every stage by testing whether \(\pi(1-dc_i)\) is exactly zero and comparing with the terminal weight. Theorem E now gives classical order \(n+e+2=60\). With \(c=A\mathbf 1\) from the final ordinary tableau, the order-61 bush defect satisfies
\[
 -2.35501\times10^{23}<61 b^T c^{60}-1<-2.35499\times10^{23}.
\]
This certifies failure at order 61. [Endpoint assembly](../order50/tableau.py) · [Verification log](verify.log)

## Replay and precision

Run from the project root with Python 3 and python-flint. The replay was tested with Python 3.13 and python-flint 0.9.0. The construction fixes seeds 3, 31 and 29 for the lower predictor, upper predictor and correction. Each replay process uses one thread.

```sh
sh cgpt/order60/run.sh
```

[I, N] The one-based tableau contains the complete strict lower triangle of \(A\) and all of \(b\). For each printed decimal \(v\), the exact rational coefficient differs from it by less than \(10^{-650}\max(1,|v|)\). An independent test reads only these decimals, applies the method to three coupled quadratic vector fields, and compares coefficients through degree 61 with the exact rational Taylor series. The largest coefficient magnitudes are approximately \(5.28\times10^{131}\) in \(A\) and \(2.46\times10^{123}\) in \(b\). The resulting cancellation makes ordinary double precision unsuitable. [Replay script](run.sh) · [Independent test](audit.py) · [Results](verify.log)

[P] denotes proof, [X] exact arithmetic, [I] certified interval arithmetic and [N] a numerical test.
