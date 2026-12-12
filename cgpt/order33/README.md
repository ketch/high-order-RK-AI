# A 127-stage explicit Runge–Kutta method of classical order 33

**[P, I] There exists a 127-stage explicit Runge–Kutta tableau with real algebraic coefficients and classical order exactly 33.** This covers all rooted trees and hence general smooth nonlinear systems. The project gives the lower bound 82. All three smaller 122-stage tableaux now have [real algebraic certificates](../exact33-34/README.md). [Project bounds](../../README.md) · [122-stage methods and tests](../../realization/explicit33/NOTES.md)

| Stages | Dense predictor + adjoint | Normalized order-34 bush defect, certified interval | Certified scaled error of each stored coefficient |
|---:|---:|---:|---:|
| [127](../../search/solutions/s127_p33_dense17_1.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 71 + 56 | \((-1.79,-1.77)\,10^{-11}\) | \(<10^{-103}\) |
| [128, control](../../search/solutions/s128_p33_dense17_1.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 72 + 56 | \((4.24,4.26)\,10^{-12}\) | \(<10^{-101}\) |

[I] Each file gives 150-significant-digit decimal approximations, with one-based indices and all unlisted entries exactly zero. For each exact coefficient \(x\) and printed value \(x_0\), the last column bounds \(|x_0-x|/\max(1,|x|)\). The seed root boxes, rational moment equations and certified choice of minors specify the exact coefficients. [Constructor](method.py) · [Moment calculations](moments.py)

## The evaluation that saves a stage

[P] Write \(E_x f=f(x)\), \(I_x f=\int_0^x f(t)\,dt\) and \((Jf)(x)=I_x f\). Fix the six nodes
\[
  (y_1,\ldots,y_6)=(2,6,10,13,17,21)/23,\qquad
  w(t)=t(t-1)\prod_{i=1}^6(t-y_i).
\]
After the first six interior evaluations the available degree-16 functionals include \(E_x,I_x\) at each \(y_i\), the two endpoint evaluations, and the seed moments \(I_1(f), I_1(tf)\). Let \(u\) belong to their common kernel. Then \(Ju\) has a double zero at every root of \(w\), including both endpoints. Also
\[
  \int_0^1 Ju(t)\,dt=\int_0^1 (1-t)u(t)\,dt=0.
\]
Since \(\deg Ju\le17\), this forces \(Ju(t)=\lambda w(t)^2(t-\xi)\), where \(\xi=\int t w^2/\int w^2\) with integrals over \([0,1]\). The six nodes come in reflected pairs, so \(\xi=1/2\). Thus \(I_{1/2}\) already belongs to the available span. Evaluating at the midpoint removes the last kernel direction since \(u(1/2)=\lambda w(1/2)^2\). The rank calculation independently verifies that the kernel just before this stage has dimension one.

[P, I] The 128-stage control uses \(4/23\) as its seventh node. At that node \(w^2(t)(t-1/2)\ne0\), so its integral functional is unavailable after the same six preparations and six evaluations. An additional preparation supplies it. This accounts for the one-stage difference between the two tableaux.

## Predictor of dense order 17

[Q] Use the independently certified 39-stage order-18 seed. Its output weights vanish on stages 2 through 14, and all stage defects through degree eight vanish off those stages. Hence every stage in the support of a seed weight has error valuation at least nine. Appending its endpoint gives a 40th stage. The initial functionals are evaluation at zero, evaluation at one through degree 18, and \(f\mapsto I_1(t^j f)\) through degree \(17-j\), represented by \(b^T C^j\). The weighted identities follow from the classical seed conditions by grafting leaves at the root. The one-branch conditions give the weighted cancellations of the stage errors. [Seed proof and second verification](../../realization/checks/orders18_19_exact/CHECK.md) · [Seed reconstruction](seed18.py) · [Weighted-row construction](../order27/README.md)

[P, I] For degree \(j\) write \(U_j\subseteq\mathcal P_j\) for the common kernel of the current functionals of degree at least \(j\). To construct a row for \(\nu\) of degree \(j\) at node \(x\), impose \(\nu(Ju)=\nu((t-x)u)=0\) for every \(u\in U_{j-1}\). These equations put both predecessors in the available span. Lemma A constructs the new stage and its row. All signed predictor rows have degree at most 16. The condition \(2v\ge j+1\) holds because the weight support starts at valuation nine, the signed stages preserve that bound, and the multiplication predecessors vanish on the remaining seed stages. For evaluation at its own node the multiplication predecessor is zero. [Lemmas A and B](../../realization/nonlinear/build/NOTES.md)

1. Append 16 signed rows of degrees 11, 12, 13, 14 and 15, with multiplicities 1, 2, 3, 4 and 6.
2. For \(m=6,\ldots,1\), prepare a degree-16 row in the span of \(I_{y_1},\ldots,I_{y_m},E_{y_1},\ldots,E_{y_{m-1}}\). Fix the coefficient of \(I_{y_m}\) to one. A certified regular minor solves all predecessor constraints.
3. Append evaluations of degree 17 at the six \(y_i\) in ascending order. At step \(m\), the preceding integrals and evaluations isolate \(I_{y_m}\) from its preparation row. Append the midpoint evaluation from the identity above. The full degree-16 dual is now available. Two further evaluations at \(8/23,19/23\) give the remaining marks.

[P, I] This costs \(39+1+16+6+9=71\) stages. Lemma B gives dense order 17, and the origin, the seed endpoint and the nine interior evaluations all have the required stage accuracy. The physical predictor scale is \(a=17/19\). The constructor checks every normalization before converting to ordinary RK stages.

## Reflected adjoint and full order

[Q, P] Begin with the certified 25-stage order-14 seed, reflected and transposed. With reversal matrix \(P\), its generalized operators are \(A_*=PA^TP\), \(C_*=I-PCP\), with input \(Pb\) and output \(\mathbf 1^T\). The seed identity \(b^TA=b^T(I-C)\) gives \(A_*Pb=C_*Pb\). Under \(\int_0^1 f(t)g(1-t)\,dt\), transposition reverses a word, with the adjoint of multiplication by \(t\) given by multiplication by \(1-t\). This supplies the initial moment rows on the reflected seed. [Order-14 seed, including its row identity](../../realization/checks/order14_nonlinear/CHECK.md) · [Reflection and chain proof](../order27/README.md)

[P, I] Write \(\pi(t)=\prod_m(t-m)\) over the eleven physical marks, including zero, and set \(d=23/25\). The chain length is \(I=17+1-11=7\). Use
\[
 \psi_7(f)=d^{-1}\int_0^1\pi(1-s)f(s/d)\,ds,\qquad
 \psi_{i-1}(f)=\psi_i((t-x_i)f),\qquad
 (x_1,\ldots,x_7)=(3,5,8,12,15,18,21)/23 .
\]
After the seed and its endpoint, append fifteen rows of degrees 9 through 13 with multiplicities 1 through 5. Set \(F_0=\psi_0\), \(F_i=\psi_i J\) for \(i\ge1\). In descending order prepare seven degree-14 rows \(G_i\) in the span of \(F_0,\ldots,F_i,\psi_1,\ldots,\psi_{i-1}\), with coefficient one on \(F_i\). The degree-13 dual is now complete. An eighth degree-14 row for \(F_0+\sum G_i\) supplies \(F_0\). In ascending order append seven degree-15 rows \(r_i\) for \(\psi_i\). Their integration predecessors follow from the preparations and their multiplication predecessors are the preceding rows. The adjoint costs \(25+1+15+8+7=56\) stages.

[P, I] The row recursion gives \(r_i(C_*-x_i I)=r_{i-1}\), embedding earlier rows by zero padding. The successive products of \((t-x_i)\) form a monic triangular basis. Thus \(r_7 C_*^k\) has degree 15 for \(k<7\) and degree 14 for \(k=7\), with the prescribed weighted moments, as required by H1 and H2 after scaling. The verifier checks the full degree-14 rank, every coordinate of \(r_7\) is separated from zero, and every reflected physical node avoids every mark. This gives H3. Theorem E now gives classical order \(17+14+2=33\). In both tableaux the listed interval for \(34b^Tc^{33}-1\), with componentwise powers and \(c=A\mathbf1\), proves failure at order 34. [Theorem E and joining formula](../../realization/nonlinear/build/NOTES.md)

## Reproduction

From the repository root, run the following commands, one at a time, in the project's Python environment with assertions enabled.

```sh
sh cgpt/order33/run.sh
sh cgpt/order33/run.sh 128
```

[I] Each run reconstructs both seed certificates, checks the moment spaces and strict inequalities, and regenerates the coefficient file in a temporary directory for byte-for-byte comparison. All pivots are selected deterministically, and each minor used in a solve is certified nonsingular. For a solve with more constraints than independent rows, target membership follows from the annihilator, preparation, or midpoint argument above. The integer ball arithmetic also checks the unused equations for consistency. [127-stage log](verify127.log) · [128-stage log](verify128.log)

[N] The final check applies the printed coefficients directly to three nonlinear three-component power-series problems at 185 decimal digits. The 127-stage file has relative defects below \(1.4\times10^{-74}\) through order 33 on all three, with order-34 defects above \(10^{11}\) on each. Its largest coefficient magnitudes are \(1.37\times10^{30}\) in \(A\) and \(9.08\times10^{19}\) in \(b\). [Independent series-test code](../../realization/explicit33/series_test_dps.py) · [Results](verify127.log)
