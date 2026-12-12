# Classical order 41 in 187 explicit stages

**[P, X, I] A real algebraic explicit Runge–Kutta tableau with 187 stages has classical order exactly 41 for general smooth nonlinear systems.** The method uses a 94-stage dense predictor and a 93-stage reflected correction. The project lists a lower bound of 110, so its characteristic-zero bounds now give \(110\le s_{\min}(41)\le187\). An earlier construction attained 187 in prime fields. A separate enumeration proposes 183 stages as a heuristic target. [Complete tableau](../../search/solutions/s187_p41_exact_1.txt) · [Lower bound](../../figures/lower_bounds.txt) · [Earlier 187-stage calculation and scope](../../realization/nonlinear/build/NOTES.md) · [Recipe enumeration, §9.3](../../realization/recipe_enum/NOTES.md)

| Block | Seed and endpoint | Stages built in layers | Degree-19 preparations | Remaining stages | Total |
|---|---:|---:|---:|---|---:|
| Predictor | 48 | 27 | 9 | 10 marked evaluations | **94** |
| Correction | 48 | 27 | 8 | 1 base row and 9 chain stages | **93** |

## The two stages saved

[P, X] Extending the orders 39–40 construction one degree at a time takes \(1+2+3+4+5+6+7=28\) stages in each block before the degree-19 preparations. Here the two blocks use the same 27 polynomial functionals, realized on the forward and reverse orientations of the seed. Within each layer one stage supplies the multiplication predecessor for the next. The degrees in execution order are

| Layer | Degrees | Layer | Degrees |
|---:|---|---:|---|
| 1 | 12, 13, 14, 15 | 6 | 15, 16, 17 |
| 2 | 13, 14, 15 | 7 | 16, 17, 18 |
| 3 | 14, 15 | 8 | 16, 17, 18, 18 |
| 4 | 15 | 9 | 17, 18, 18 |
| 5 | 15, 16 | 10 | 18, 18 |

[P] Let \(U_k\) be the common kernel on polynomials of degree at most \(k\) of the available moment functionals, and let \(Ju(t)=\int_0^t u(s)\,ds\). For a layer with nodes \(x_1,\ldots,x_w\) and stage degrees \(k_1,\ldots,k_w\), put \(P_i(t)=\prod_{j=i+1}^w(t-x_j)\), including \(P_0\). Choose a rational functional \(\eta\) annihilating \(P_0 U_{k_1-1}\) and every \(P_i J U_{k_i-1}\), using the spaces at the beginning of the layer. The stage functionals are \(f_i(u)=\eta(P_i u)\) on their respective degrees. Their integration predecessors are in the previous span by annihilation of the kernel. The first multiplication predecessor belongs to that span for the same reason. Every later multiplication predecessor equals the preceding functional since \(P_i(t)(t-x_i)=P_{i-1}(t)\) and \(k_i-1\le k_{i-1}\). [Layer construction](../../realization/nonlinear/build/game.py) · [Order-41 rational implementation](layers.py)

[X] The replay regenerates these functionals with seed 37, checks both predecessor memberships at every stage by exact rational matrix ranks, and checks the successive functional identities coefficient by coefficient. The common kernel on degree 18 after the 27 stages has dimension eight. At the first two preparations on each side, the predecessor equations are dependent. Solving them over the rationals gives solution-space dimensions 3 and 2 in the predictor, and 2 and 1 in the correction. The selected coefficient is nonzero in all four cases and is normalized to one. The node for rational preparation \(m\) is \((115+57m)/1031\). [Exact functional and rank calculations](layers.py) · [Implementation](method.py)

## Classical order of the predictor

[P, I] Both orientations start with the certified 47-stage order-20 seed. Its 17 unmarked predictor stages have exactly zero weight. The remaining seed stages have stage-error valuation at least 10. Appending the seed output supplies an evaluation at 1 of valuation at least 21. The starting functionals are evaluation at 0 and 1, and \(u\mapsto\int_0^1t^j u(t)\,dt\) through degree \(19-j\). The reversed seed follows from the exact identity \(b^T A=b^T(I-C)\), obtained by testing on 47 independent word columns of length at most 18. The replay rebuilds the seed and certifies that word minor. [Seed support](../exact33-34/README.md) · [Reflection argument](../order39-40/README.md) · [Independent check of both seed orientations](../../realization/checks/cgpt_orders39_40_a/CHECK.md)

[P, I] Use the ten interior nodes \(y_i=(2i-1)/21\), \(1\le i\le10\). With \(E_y u=u(y)\) and \(I_y u=(Ju)(y)\), prepare nine degree-19 rows in descending order of \(m\). Each has coefficient one on \(I_{y_m}\) in the span of \(I_{y_1},\ldots,I_{y_m},E_{y_1},\ldots,E_{y_{m-1}}\). Append the ten evaluations in ascending order. Triangular substitution supplies the first nine integration predecessors, and certified full degree-19 rank supplies the tenth and the dense-output coefficient rows.

[P, I] Lemma A applies to every signed predictor stage through degree 19 because \(2\cdot10\ge19+1\). The verifier checks that each multiplication predecessor after stage scaling has exactly zero entries at the 17 unmarked seed stages, and checks all divisions and normalizations. Induction propagates valuation at least 10. Each of the ten pure evaluations uses the zero multiplication predecessor, giving valuation at least 21. Together with the origin and appended endpoint there are twelve usable marks. Lemma B gives dense order 20. [Stage lemmas A and B](../../realization/nonlinear/build/NOTES.md) · [Common stage realization](../order39-40/build.py)

## Correction and exact order

[P, I] Take physical predictor scale \(a=17/19\) and adjoint scale \(d=23/25\). Let \(\pi\) be the monic polynomial with roots \(0,a,ay_1,\ldots,ay_{10}\). For the nine chain nodes \(x_i=(3,5,8,12,15,18,21,10,16)_i/23\), set
\[
 \psi_9(t^j)=d^{-j}\int_0^1\pi(1-s)s^j\,ds,\qquad
 \psi_{i-1}(u)=\psi_i((t-x_i)u).
\]
Write \(F_0=\psi_0\), \(F_i=\psi_iJ\) for \(i>0\). At level \(m=8,\ldots,1\), realize a combination of \(F_0,\ldots,F_m,\psi_1,\ldots,\psi_{m-1}\) with coefficient one on \(F_m\). The two rational preparations above handle \(m=8,7\). For the six remaining levels the integration equations cut the \(2m\) options down to \(m\). The multiplication equations then form a square pencil \(L-xT\). Each chosen root is uniquely specified by the interval of radius \(10^{-19}\) around its archived rational center. An interval Newton inclusion proves existence, and a derivative enclosure proves uniqueness. A complementary minor and a nonzero distinguished coefficient produce the normalized row. [Root centers and pivot indices](chart.json) · [Pencil verifier](../order39-40/pencil.py)

[P, I] Append the degree-19 base row at \(61/103\) for \(F_0\) plus the sum of the eight preparations. The ascending chain then has integration predecessors by triangular substitution for the first eight links and full degree-19 rank for the ninth. The previous chain row supplies each multiplication predecessor. Multiplying the terminal row by the monic suffix products recovers the earlier rows. These products form a triangular basis by degree, giving the moments of H1 and H2 of Theorem E after scaling. The verifier checks full top-degree rank, full support of the terminal row, distinct marks and separation of every reflected abscissa from the marks, giving H3. Theorem E now gives classical order at least \(20+19+2=41\). With \(c=A\mathbf1\), the certified value
\[
 42b^T c^{41}-1\in
 [-0.0256962931583249527321899114893\ \pm 5.06\times10^{-33}]
\]
excludes order 42, where powers are componentwise. [Theorem E](../../realization/nonlinear/build/NOTES.md) · [Construction](method.py) · [Verification log](verify.log)

## Coefficients and replay

[I] The real algebraic coefficients are specified by the seed, rational operations, and the six isolated pencil roots. Each printed decimal \(v\) has error below \(2\times10^{-190}\max(1,|v|)\). The largest coefficient magnitudes are about \(3.26\times10^{68}\) in \(A\) and \(3.16\times10^{37}\) in \(b\). This makes the tableau primarily of interest for the stage-count bound. [One-based coefficient file](../../search/solutions/s187_p41_exact_1.txt)

Run from the project root with Python 3, python-flint, NumPy, SciPy, SymPy, mpmath and a FLINT C installation available through pkg-config.

```sh
sh cgpt/order41/run.sh
```

[I, N] The replay compares every archived byte and checks the degree-42 obstruction a second time from the printed coefficients using integer interval endpoints. The separate nonlinear test compares the tableau against the exact Taylor coefficients of three coupled quadratic systems at 320-digit precision. The maximum scaled defect through order 41 was below \(5\times10^{-121}\) on all three. Each system detected failure at order 42. [Replay](run.sh) · [Decimal audit](audit.py) · [Log](verify.log)

[P] denotes proof, [X] exact rational computation, [I] certified interval arithmetic and [N] a numerical test.
