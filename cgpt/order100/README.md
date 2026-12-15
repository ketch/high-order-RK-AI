# Classical order 100 in 769 explicit stages

**[P, X]** The construction defines a rational explicit Runge–Kutta method of classical order exactly 100 for general smooth nonlinear systems. It gives **351 ≤ S(100) ≤ 769** using the project's lower bound. The earlier finite-field construction also uses 769 stages, split as 377 + 37 + 355. The rational tableau here has a different split. Minimality is open. [Lower bound](../../figures/lower_bounds.txt) · [Previous construction](../../realization/nonlinear/build/results.jsonl)

| Step | New RHS evaluations | Total |
|---|---:|---:|
| Dense order 24 with six reusable evaluations | 124 | 124 |
| Extend to dense order 49, including ten prescribed nonzero evaluation nodes | 256 | 380 |
| Evaluate the predictor at the remaining marks | 29 | 409 |
| Apply the reflected linear correction | 360 | **769** |

## Exact coefficient specification and replay

The exact tableau is specified by [construct.py](construct.py) and its rational seed generator [predictor.py](../order50/predictor.py). The arithmetic consists of rational constants, additions, products, divisions and inverses of specified nonsingular rational matrices. Each choice of a minor uses the same ordered pivot columns after reduction at 1,000,003. Thus the choice remains fixed even when evaluating the coefficients in a different arithmetic. The seed generator uses seed 3. The upper predictor uses seeds 23 and 17, and the correction uses 29 and 31. The command below builds the seed, certifies the construction and checks the ordinary tableau independently. It requires NumPy and python-flint.

```sh
sh cgpt/order100/run.sh
```

The default constructor exports field residues when passed `--output FILE`. The `--rational --output FILE` option specifies the expanded numerators and denominators by evaluating the same formulas over the rationals. The certificate uses the compact rational specification and avoids expanding those integers.

## Why the modular calculation gives a rational method

**[P, X]** Write \(Jp(t)=\int_0^t p(s)\,ds\). For a signed stage row at abscissa \(x\) with functional \(f\) of degree \(k\), its two predecessors represent \(fJ\) and \(f((t-x)\,\cdot)\) on \(\mathcal P_{k-1}\). The second uses rows with adequate stage-error valuation. Lemmas A and B turn these identities into nonlinear stage order and dense output. On the correction side the same identities give linear word order. [Project proof, Lemmas A and B and Theorem E](../../realization/nonlinear/build/NOTES.md)

There are four ways the code supplies a predecessor.

1. The rational openings and the short transition out of the linear opening use exact polynomial linear algebra. The forward opening checks every prescribed predecessor identity over the rationals. At coincident nodes the original opening is also assembled in ball arithmetic to certify exact zero numerators.
2. When the available space is full, a square moment matrix defines the coefficients by inversion. Its determinant is nonzero modulo the stated prime, hence nonzero over the rationals.
3. In a pipeline layer \(n\), let \(P_i(t)=\prod_{j>i}(t-x_j)\), and let the terminal functionals satisfy \(F_{n-1}=F_nJ\). Stage \(i\) represents \(F_n P_i\). Consecutive rows give the multiplication predecessor directly. For integration use
   \[
     P_i J=\sum_{u=0}^{\deg P_i}J^{u+1} P_i^{(u)}.
   \]
   This follows from \(tJ=Jt+J^2\). In layer \(n-1-u\), expand \(P_i^{(u)}\) in the monic suffixes with indices from \(i-1\) to \(n-1-u\). They have consecutive degrees down to zero, and every corresponding row has the required order. The code performs this expansion by leading-term subtraction.
4. A preparation has \(f=T_0+\sum_{j>0}a_jT_j\). Given available predecessor rows \(L\), choose independent rows and pivot columns \(D\). For a target \(V\), compute \(w=V_D L_D^{-1}\). Stack the residuals \(V-wL\) on **every** complementary column for both predecessors. Choose enough trial coefficients to give a square nonsingular minor of this entire system and solve it. This makes both identities exact over the rationals, even if the rank of the original pool were to increase in characteristic zero. All other free coefficients are zero. During a layer transition the construction sometimes uses one such stage to supply the last missing polynomial direction at a higher grade.

All square minors and predictor normalizers used by these formulas are units at the chosen prime. The modular replay additionally multiplies out both predecessor identities on every monomial of every stage. Vanishing order residuals in a finite field alone would not establish the characteristic-zero result.

## Joining the two blocks

**[P, X]** The 380-stage predictor spans all 49 derivative coefficient functionals on \(\mathcal P_{48}\). Its last ten evaluations are at \(j/1033\), \(1\le j\le10\); the origin provides the eleventh reusable mark. The other 29 marks are \(52/55,681/1009\) and \(j/1049\) for \(1\le j\le27\). Let \(\pi\) be the monic polynomial vanishing on these 40 marks.

For the correction, set \(\psi_{10}(p)=\int_0^1\pi(1-t)p(t)\,dt\) and \(\psi_{j-1}(p)=\psi_j((t-j/1039)p)\). The first 339 stages form the prefix. Ten descending preparations and one base stage supply the triangular representations of \(\psi_jJ\) and \(\psi_0\); ten ascending stages realize the \(\psi_j\). A full degree-49 minor gives admissibility. If \(\rho\) is the terminal signed row, multiplying it by successive suffixes in the abscissa matrix recovers the previous rows of the chain. These monic suffixes give a basis in each degree. This proves H1 through degree 10 and H2 through degree 9 in Theorem E.

The terminal row has exactly two zeros, at unreversed one-based stages **2 and 349**, whose nodes are \(3/55\) and \(328/1009\). The zero proof propagates an upper bound on the support of every signed row, taking unions even for solved weights that happen to reduce to zero. The rational opening also uses singleton-zero enclosures. Each remaining terminal component is nonzero modulo the prime. Checking the reflected rational abscissae against the marks gives H3. Theorem E with \(n=e=49\) now gives classical order \(49+49+2=100\).

**[X]** With \(c=A\mathbf1\) computed from the final ordinary tableau, the order-101 bush has
\[
101 b^T c^{100}-1\equiv 899504\pmod{1000003}.
\]
Its rational value is therefore nonzero. **[M]** As a separate assembly check, [audit.py](audit.py) reads only ordinary tableau entries. Three coupled quadratic systems agree with their exact Taylor recursions through degree 100 and fail at degree 101. A two-entry perturbation preserving all row sums gives a first failure at degree 3. [Replay log](verify.log)

## Using the numerical coefficients

Use the [high-precision factors](s769_p100_factors.zip) with [factored.py](factored.py). From the project root, run `python3 cgpt/order100/factored.py cgpt/order100/s769_p100_factors.zip` with NumPy and python-flint installed. The archive contains JSON factor rows. The loader exposes `Tableau.from_archive(path)`, `columns(indices)` with zero-based column indices, and `action(K)` returning the pair of products with A and the transposed weight vector.

**[N]** Two independent Taylor comparisons on triangular differential systems using the factored tableau gave scaled residuals below \(5\times10^{-672}\) through order 100. The largest entry of the ordinary matrix is approximately \(3.29\times10^{1057}\). The [rounded decimal table](../../search/solutions/s769_p100_rational_1.txt) preserves the abscissae and quadrature moments, but rounding destroys the cancellation in the third-order condition involving \(b^TAc\). The factored form is the numerical representation to use. [Numerical verification](portable.log)
