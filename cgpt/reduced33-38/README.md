# Shorter explicit Runge–Kutta methods of orders 33–38

[P, I] The constructions in the table have the indicated classical orders on smooth nonlinear systems. The stage count includes all evaluations in both blocks. The previous counts come from the [order 33](../order33/README.md), [34](../order34/README.md), [35](../order35/README.md), [36](../order36/README.md), [37](../order37/README.md), and [38](../order38/README.md) certificates. The bounds are upper bounds. The three 122-stage order-33 candidates and both 131-stage order-34 candidates were subsequently certified. [Exact tableaux and comparison with the archives](../exact33-34/README.md). [Order 33 candidates](../../realization/explicit33/NOTES.md) · [Order 34 candidates](../../realization/explicit34/NOTES.md)

| Classical order | Previous | New tableau | Saved | Predictor + adjoint | Dense order n | Adjoint degree e |
|---:|---:|---:|---:|---:|---:|---:|
| 33 | 127 | [126](../../search/solutions/s126_p33_reduced_1.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1 | 71 + 55 | 17 | 14 |
| 34 | 143 | [134](../../search/solutions/s134_p34_reduced_1.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 9 | 71 + 63 | 17 | 15 |
| 35 | 158 | [140](../../search/solutions/s140_p35_reduced_1.txt) | 18 | 71 + 69 | 17 | 16 |
| 36 | 174 | [148](../../search/solutions/s148_p36_reduced_1.txt) | 26 | 71 + 77 | 17 | 17 |
| 37 | 191 | [157](../../search/solutions/s157_p37_reduced_1.txt) | 34 | 80 + 77 | 18 | 17 |
| 38 | 209 | [166](../../search/solutions/s166_p38_reduced_1.txt) | 43 | 79 + 87 | 18 | 18 |

## The reflected order-18 seed

[P, I] Let the 39-stage seed have coefficients \(A,b\), and let \(C=\mathrm{diag}(A\mathbf1)\). To reflect the seed we need the stagewise identity \(b^TA=b^T(I-C)\). For each word \(w(A,C)\) of length at most 16, the order-18 word conditions evaluate \(b^TAw\mathbf1\) as \(\int_0^1 Jv(t)\,dt\), where \(Jv(t)=\int_0^t v(s)\,ds\) and \(v=w(J,t)1\). The same conditions evaluate \(b^T(I-C)w\mathbf1\) as \(\int_0^1(1-t)v(t)\,dt\). These two integrals agree. The verifier specifies 39 such words and proves the resulting square matrix nonsingular by integer interval elimination. This proves the row identity over the seed field. The final weight is certified nonzero, so the last component of the identity also gives \(c_{39}=1\). [Seed certificate](../certify-18-19/README.md) · [39-word verifier](reflect.py) · [Rank log](reflect.log)

[P] With stage reversal \(P\), the generalized system has \(A_*=PA^TP\), \(C_*=I-PCP\), input \(z_*=Pb\) and output \(\mathbf1^T\). The row identity gives \(A_*z_*=C_*z_*\). Transposition reverses words, and under the pairing \(\int_0^1 f(t)g(1-t)\,dt\) the adjoints of \(J,t\) are \(J,1-t\). This gives the reflected seed's linear word conditions through order 18. The first coordinate gives evaluation at zero since its input is nonzero. Append the endpoint at one. Order 33 uses the corresponding previously certified reflection of the 25-stage order-14 seed. [Reflection argument](../order27/README.md) · [Order-14 seed](../../realization/checks/order14_nonlinear/CHECK.md)

## Constructing the adjoint

[P, I] Use the physical predictor and adjoint scales \(a=17/19\), \(d=23/25\). With \(g\) distinct physical marks, let \(I=n+1-g\) and let \(\pi\) be their monic node polynomial. Write
\[
 \psi_I(f)=d^{-1}\int_0^1\pi(1-s)f(s/d)\,ds,\qquad
 \psi_{i-1}(f)=\psi_i((t-x_i)f).
\]
Take the first \(I\) entries of \((3,5,8,12,15,18,21,10)/23\) for the chain nodes. Set \(F_0=\psi_0\), \(F_i=\psi_i J\) for \(i>0\). The following counts specify the adjoint. Each entry in the generic column is the number of stages at each consecutive degree. [Constructor](reduce.py)

| Order | Seed + endpoint | First generic degree | Generic counts | Preparation count h | One row for the base of the chain | Chain length I |
|---:|---:|---:|---|---:|---:|---:|
| 33 | 26 | 9 | 1, 2, 3, 4, 5 | 6 | 1 | 7 |
| 34 | 40 | 11 | 1, 2, 3, 4 | 5 | 1 | 7 |
| 35 | 40 | 11 | 1, 2, 3, 4, 5 | 6 | 1 | 7 |
| 36, 37 | 40 | 11 | 1, 2, 3, 4, 5, 7 | 7 | 1 | 7 |
| 38 | 40 | 11 | 1, 2, 3, 4, 5, 7, 8 | 8 | 1 | 8 |

[P] In descending order \(m=h,\ldots,1\), prepare a degree-\(e\) functional \(G_m\) in the span of \(F_0,\ldots,F_m,\psi_1,\ldots,\psi_{m-1}\), with coefficient one on \(F_m\). Let \(U\subseteq\mathcal P_{e-1}\) be the common kernel of the already available rows of degree at least \(e-1\). A preparation at \(x\) requires \(G_m\) to annihilate both \(JU\) and \((t-x)U\). Fixed rational nodes and regular linear solves suffice for orders 36–38. For orders 33–35 we save stages by allowing the node to vary.

[P, I] In each variable-node step the verifier finds \(k=\dim U\) independent coefficient vectors after imposing the integration equations on the \(2m\) options. Call their functionals \(f_1,\ldots,f_k\), and choose a kernel basis \(u_1,\ldots,u_k\). Put \(L_{ij}=f_j(tu_i)\), \(R_{ij}=f_j(u_i)\). The remaining equations are \((L-xR)v=0\). The code certifies \(\det R\ne0\), a strict sign change of \(\det(L-xR)\) between rational endpoints, and a cofactor whose normalized combination has nonzero coefficient on \(F_m\). The adjugate identity supplies a kernel vector at an exact real root in the bracket. One may choose the least root there. The interval computations cover every such choice and all preceding root choices. The numerical eigensolve only proposes brackets. [Pencil verifier](pencil.py)

[P, I] The degree-\((e-1)\) dual is now complete. Add the row for \(F_0+\sum_m G_m\), so that subtraction represents \(F_0\). Build the rows \(r_i\) for \(\psi_i\) in ascending order. Their multiplication predecessors are \(r_{i-1}\) by construction. For \(i\le h\), their integration predecessors follow by solving for \(F_i\) in \(G_i\) using the earlier rows. For \(i>h\), the verifier establishes full degree-\(e\) rank before each stage. The recurrence \(r_i(C_*-x_i I)=r_{i-1}\) yields hypotheses H1 and H2. Full degree-\(e\) rank supplies the coefficient rows. The verifier proves every terminal coefficient nonzero and every reflected abscissa separated from the physical marks, giving H3. [Chain argument](../order33/README.md) · [Joining theorem E](../../realization/nonlinear/build/NOTES.md)

## Dense predictors and exact order

[P, I] Orders 33–36 reuse the 71-stage dense-order-17 predictor, including its unprepared midpoint evaluation. For orders 37 and 38, start directly from the forward 39-stage order-18 seed with its endpoint. Append 22 generic signed rows of degrees 11 through 16 with multiplicities 1, 2, 3, 4, 5, 7. For the nodes \(y_i=i/11\), prepare eight degree-17 rows in descending order, with the \(m\)-th row in the span of \(I_{y_1},\ldots,I_{y_m},E_{y_1},\ldots,E_{y_{m-1}}\) and coefficient one on \(I_{y_m}\). Here \(E_y f=f(y)\) and \(I_y f=Jf(y)\). Evaluate in ascending order. Each integration predecessor is available by triangularity. Evaluation at its own node has zero multiplication predecessor. After eight evaluations the code verifies full degree-17 rank. Integration of the reconstructed derivative gives dense order 18. Finish with ten interior evaluations in total for order 37 and nine for order 38. With zero and the seed endpoint this gives twelve and eleven marks, respectively. [Dense-order-17 construction](../order33/README.md) · [Dense-order-18 construction](dense18.py)

[P] The nonlinear signed-stage hypothesis is \(2v\ge j+1\) on the multiplication predecessor's support. The initial weighted rows vanish on seed stages 2–14, and every other seed stage has error valuation at least nine. The endpoint also has the required valuation. At each signed stage the predecessors use only these supported rows and the previously added rows. Lemma A preserves valuation at least nine, which suffices through the highest signed degree \(j=17\). The pure evaluations then have valuation at least 19. [Seed support and defect proof](../certify-18-19/README.md) · [Lemmas A and B](../../realization/nonlinear/build/NOTES.md)

[P, I] All marks are available in the predictor, so Theorem E gives classical order at least \(n+e+2\) at exactly the stated sum of the two block lengths. For each tableau the constructor also proves strict explicitness and encloses \((p+1)b^Tc^p-1\) away from zero, with \(c=A\mathbf1\) and componentwise powers. The two rational endpoints appear in each tableau header. This shows that the order is exactly \(p\). Orders 33–36 supply 150-significant-digit approximations and orders 37–38 supply 225-significant-digit approximations to the real algebraic coefficients, with one-based indices and exact zeros at the omitted positions. The header bounds the error in each printed \(x_0\) divided by \(\max(1,|x|)\), where \(x\) is the exact coefficient.

## Verification

[P] denotes a mathematical deduction, [I] a certified interval calculation, and [N] a numerical check.

From the repository root run the following with Python, mpmath and SymPy installed. Supply an order as an argument to rebuild one case. The script certifies the seeds, reconstructs the two blocks, assembles the tableau, compares the stored bytes, and checks the Taylor coefficients on three nonlinear vector fields at 185 decimal digits for orders 33–36 and 260 for orders 37–38. The latter is an independent numerical check [N]. All runs are sequential. [Run script](run.sh) · [Series test](series.py)

```sh
sh cgpt/reduced33-38/run.sh
```

Each printed tableau also passes an exact rational check. Summing the stored decimal row entries, raising to the componentwise power \(p\), and applying the printed weights puts the resulting bush defect inside the certified interval in the header. The separate certificate uses the enclosures of the algebraic tableau. [Decimal checker](audit.py) · [Decimal bush log](decimal-bush.log)

| Order | Normalized next bush, approximately | Largest magnitude in the printed stage matrix |
|---:|---:|---:|
| 33 | 6.19825e-13 | 1.17e+27 |
| 34 | 2.94806e-10 | 5.49e+42 |
| 35 | 3.24569e-09 | 2.34e+32 |
| 36 | 1.70906e-05 | 1.3e+41 |
| 37 | 8.67979e-07 | 1.08e+53 |
| 38 | 5131.4 | 3.98e+50 |

The large stage coefficients can amplify rounding errors. These tableaux address the existence and stage-count problem. The tests use the printed precision stated above.

The intermediate constructions are also archived in `search/solutions/` as `s{stages}_p{order}_reduced_1.txt`. With the two seed enclosures in `SEEDS`, the command below regenerates one by specifying its order, adjoint degree and flags.

```sh
python3 -B cgpt/reduced33-38/reduce.py ORDER SEEDS DEGREE OUTPUT_DIRECTORY [direct] [tight]
```

| Orders | Adjoint degree | Flags | Counts in order |
|---|---:|---|---|
| 34 | 15 | none | 136 |
| 35–38 | 16 | none | 142, 158, 173, 189 |
| 36–38 | 17 | none | 149, 165, 180 |
| 37 | 17 | direct | 158 |

[Orders 33–35 verification log](verify33-35.log) · [Order 36 verification log](verify36.log) · [Order 37 verification log](verify37.log) · [Order 38 verification log](verify38.log)

[N] The largest relative Taylor coefficient defect through the advertised order, over all three test systems, was `1.7e-84`, `1.6e-87`, `2.6e-84`, `8.3e-57`, `4.4e-84`, `2.0e-78` at orders 33 through 38, respectively. The largest sampled resident set across the logged verification subprocesses was 119.6 MiB.
