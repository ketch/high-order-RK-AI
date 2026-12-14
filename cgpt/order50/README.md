# Classical order 50 in 266 explicit stages

**[P, X, I] There is an explicit Runge–Kutta method over the rationals of classical order exactly 50 for general smooth nonlinear systems.** Its 266 stages consist of 124 stages giving dense order 24, 14 additional evaluations of that predictor, and 128 stages of a reflected linear correction. Together with the project's lower bound this gives \(143\le S(50)\le266\) in characteristic zero. The project also constructed a 261-stage tableau in finite fields. A characteristic-zero certificate for 261 stages remains open here. [Complete tableau](../../search/solutions/s266_p50_rational_1.txt) · [Lower bounds](../../figures/lower_bounds.txt) · [Earlier modular result](../../realization/nonlinear/build/results.jsonl) · [Scope of the earlier computation](../../realization/nonlinear/build/NOTES.md)

## Predictor certificate

[P, X] Write \(Jp(t)=\int_0^t p(u)\,du\). Each stage records its abscissa \(x\), degree \(k\), rational moment row \(f\) on \(\mathcal P_k\), and two sparse combinations of earlier signed rows. The verifier multiplies these combinations out over the rationals. They represent \(p\mapsto f(Jp)\) and \(p\mapsto f((t-x)p)\) on \(\mathcal P_{k-1}\). If \(v\) is the stage's certified lower bound on error valuation, every signed row used in the second combination has support valuation at least \(v\), with \(2v\ge k+1\) and \(v\le k+1\). The verifier checks these inequalities and the support of each realized signed row. At every repeated abscissa, it checks that the numerator of the divided row is exactly zero there. All predictor normalizations are certified nonzero. Starting from evaluation at the origin, Lemma A therefore gives a good row of the stated degree at each stage. [Stage lemmas A and B](../../realization/nonlinear/build/NOTES.md) · [Predecessor checks](method.py) · [Signed-row realization](tableau.py)

[X] Eight rational stages seed the construction. A first sequence of layers reaches dense order 11 in 33 stages. At stage 114 the available rows of valuation at least 12 have ranks 21 and 15 on degrees 22 and 23, respectively, where each rank uses only rows of at least the indicated degree. Starting the final five preparations here allows five reusable evaluations in addition to the origin. For nodes \(y_1,\ldots,y_5\), preparation \(m\) has coefficient one on \(p\mapsto (Jp)(y_m)\) in a combination with the earlier integrals and evaluations. Preparing in descending order and evaluating in ascending order gives all five stages. Their abscissae, in order, are \((978,693,22,987,379)/997\). They have valuation at least 25. Waiting for full degree-22 rank before starting the preparations gave 267 total stages in the initial construction. [Predictor recipe](predictor.py) · [Rational seed](dense5.json) · [Moment calculations](moments.py)

[P, X, I] The dense predictor uses the 24 coefficient functionals on \(\mathcal P_{23}\). A selected moment minor has full rank modulo 1000000007, so its rational determinant is nonzero. Solving against the corresponding signed rows and integrating gives dense order 24 by Lemma B. The verifier uses Arb to enclose this rational solve. Appending 14 evaluations gives 20 distinct marked nodes, each with valuation at least 25. In the endpoint formula the degree-24 predictor is adjusted by Lagrange interpolation to take the marked stage values. [Dense solve and interpolation](tableau.py)

## Endpoint certificate

[P, X] Take \(n=e=24\), \(I=n+1-20=5\), \(d=23/25\). Let \(\pi\) be the monic polynomial with the 20 marks as its roots. Before scaling the correction nodes by \(d\), the prescribed terminal functional has moments
\[
    \eta(t^j)=d^{-j}\int_0^1\pi(1-s)s^j\,ds,\qquad 0\le j\le29.
\]
After a nine-stage rational seed and two short layers, use successive compositions of \(\eta\) with \(J\) to prescribe the remaining layers. Within each layer, the functionals are obtained by multiplying the argument by successive suffix products of \(t-x_i\). All integration and multiplication predecessor identities are checked over the rationals as above. In the linear block they imply, by induction on word length, that each signed row has the stated functional on words in the integration and multiplication operators. [Rational correction seed](initial.json) · [Terminal functional and layers](moments.py)

[P, X] Row 125 is the terminal signed row \(\rho\) in the original correction orientation. The preceding five rows, starting at 120, form a chain with it. Row 120 has degree 24 and rows 121–125 have degree 25. For each of the latter five rows the multiplication predecessor is exactly the preceding row with coefficient one. Consequently the rows obtained from \(\rho\) by multiplying by the five successive monic suffix products have the verified moments. The products of degrees 0 through 4 give a basis for \(\mathcal P_4\), and including degree 5 gives a basis for \(\mathcal P_5\). After scaling, this proves H1 and H2 of Theorem E. Three further correction rows give full rank 25 on \(\mathcal P_{24}\). The terminal row extends by zero in those three positions. [Chain and coefficient checks](method.py)

[X, I] In one-based correction numbering, the zero entries of \(\rho\) are exactly \(2,113,114,115,116,117,118,126,127,128\). Each has an exact singleton-zero enclosure. Every other entry has an enclosure separated from zero. For each of the 128 rational nodes \(c_j\), the verifier evaluates \(\pi(1-dc_j)\) over the rationals and checks that it vanishes exactly at these ten indices. This establishes H3, including the stages where the endpoint formula uses the zero-weight convention. [Terminal support](method.py) · [H3 and endpoint assembly](tableau.py)

[P, I] Theorem E now gives classical order at least \(n+e+2=50\). In the assembled ordinary tableau with \(c=A\mathbf 1\), the degree-51 bush condition gives
\[
      51b^T c^{50}-1\in (8.24587\times10^{29},\,8.24588\times10^{29}).
\]
The power is componentwise. This certifies exact order 50. Every input, solve and coefficient in the definition is rational. Interval arithmetic certifies nonzero divisors, the decimal export and this obstruction. [Theorem E](../../realization/nonlinear/build/NOTES.md) · [Verification log](verify.log)

## Reproduction and numerical use

Run from the project root with Python 3 and python-flint (tested with Python 3.13 and python-flint 0.9.0).

```sh
sh cgpt/order50/run.sh
```

[X, I, N] The replay regenerates the predictor with seed 3 and correction with seed 29, verifies the exact sparse identities, and compares every byte of the tableau. The coefficient file uses one-based indices. For each printed decimal \(v\), the exact coefficient differs by less than \(10^{-410}\max(1,|v|)\). A separate test reads only these decimals and compares the Taylor coefficients of three coupled quadratic systems to their exact rational solutions through degree 51. The largest magnitudes in \(A\) and \(b\) are approximately \(1.39\times10^{84}\) and \(5.49\times10^{86}\). These coefficients entail severe cancellation in ordinary floating-point arithmetic. [Replay](run.sh) · [Independent Taylor test](audit.py) · [Verification log](verify.log)

[P] denotes a mathematical proof, [X] exact arithmetic, [I] certified interval arithmetic and [N] a numerical test.
