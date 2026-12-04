I think there is a hand proof of **\(F(n,7,9)\) for every integer \(n\geq 0\)**. This is the subproblem labeled \((A')\) at \(n=1\). The argument treats the generic, \(\beta\), and \(\gamma\) branches together. I would give it to the proof agent for independent checking before spending more memory on the individual branches.

The idea is to make a second cut at the **same interface** as §9.1. The notes use combinations of left words that vanish on stages 6–9. Combinations of **right** words that vanish on stages 2–5 produce a polynomial \(h\). The first five stages constrain the roots of \(h\), and the last four stages force an orthogonality condition on the same polynomial. Those requirements appear incompatible. [Proof notes, §§2, 8–9](../analysis/proof/NOTES.md)

### 1. The right cut produces a nonzero polynomial

Write \(Jf(t)=\int_0^t f(z)\,dz\) and \(L(f)=\int_0^1(1-t)^n f(t)\,dt\), absorbing the common \(1/n!\) into the weights. Assume \(c_9\ne1\). By the reductions in the notes, take the tableau irreducible with \(b_9\ne0\).

For a linear combination of the seven right words of length at most two applied to \(c\), let \(v\) be its stage vector and \(h\in\operatorname{span}\{t,t^2,t^3\}\) its exact polynomial. **There is a combination with \(v_{2:5}=0\) and \(h\ne0\).** Otherwise all three coefficient functionals of \(h\) would factor through the four stage values \(v_{2:5}\). This would give three independent vectors in \(W_4(A_{1:5})\). That space has dimension at most two since restriction to stages 4 and 5 is injective by Lemma W on the leading three-stage block.

There is also a short way to dispose of case (Z) in §9.1. In that case \(D_2=\operatorname{span}\{\delta\}\), with \(\delta_9\ne0\). Both \(A^T\delta\) and \(C\delta\) belong to \(D_2\), so their last coordinates give
\[
A^T\delta=0,\qquad C\delta=c_9\delta
\]
on stages 2–9. Since \(\delta^Tc=0\), these two identities imply \(\delta^Twc=0\) for **every** word \(w\), contradicting irreducibility. This removes (Z) over characteristic zero.

We can therefore use the nonzero left-cut weight \(r\) on stages 1–5. The vectors \(v,Cv,Av\) all vanish there, so its moment functional annihilates \(h,th,Jh\). The five weights in §2b now give only three possibilities, up to scale.

| Moments of \(r\) | Forced polynomial \(h\) |
|---|---|
| Only \(m_1,m_2\) nonzero | \(t^3\) |
| Only \(m_1,m_4\) nonzero | \(t^2\) |
| Point-mass moments at \(x\) | \(t(t-x)(t-x/2)\) |

The factor \(t-x/2\) is consequential. Point-mass moments give both \(h(x)=0\) and \(\int_0^x h(t)\,dt=0\). Together with \(h(0)=0\), these determine the cubic.

### 2. The last four stages force \(Cv=c_6v\)

Put \(H_j=L(J^jh)\). We need \(H_2H_3\ne0\). This is immediate for the monomials. For the cubic, let \(P_n\) be the node polynomial from §2b,
\[
P_n(x)=(n+5)(n+6)(n+7)x^3-12(n+5)(n+6)x^2+36(n+5)x-24.
\]
Then \(H_j\) is a nonzero constant times
\[
Q_j(x)=(n+j+3)(n+j+4)x^2-6(n+j+4)x+12.
\]
I checked the two resultants symbolically. For \(j=2,3\), respectively, they are
\[
576(n+2)^2(n+3)(n+5)(n+6)^2,\qquad
576(n+3)^2(n+4)^2(n+6)(n+7).
\]

Now \(b^TA^3v=H_3\ne0\). Since \(v\) is supported on stages 6–9, this forces \(v_6a_{76}a_{87}a_{98}b_9\ne0\). In particular,
\[
v,\quad Av,\quad A^2v,\quad A^3v
\]
form a triangular basis of the last four stages.

The defect \(\delta^T=b^T[A-(I-C)/(n+1)]\) annihilates \(wv\) for \(|w|\le2\). This uses only the available words through length five. Its kernel on the tail is exactly \(\operatorname{span}\{v,Av,A^2v\}\), since \(\delta_9\ne0\). Applying this to \(Cv,ACv,CAv\) gives
\[
Cv=c_6v+\theta Av,\qquad CAv=c_7Av+\mu A^2v.
\]
In the first identity, it is \(ACv\in\ker\delta^T\) that removes the possible \(A^2v\) term in \(Cv\).

Pair the first identity with \(b^TA^j\), \(j=0,1,2\), and the second with \(b^TA^j\), \(j=0,1\). Integration gives
\[
\begin{aligned}
(1-c_6)H_j&=(\theta+n+j+1)H_{j+1},\\
(1-c_7)H_{j+1}&=(\mu+n+j+1)H_{j+2}.
\end{aligned}
\]
Taking the difference between the two consecutive ratios \(H_2/H_3\) and \(H_1/H_2\) gives
\[
(1-c_6)\left(\frac{H_2}{H_3}-\frac{H_1}{H_2}\right)
=(1-c_7)\left(\frac{H_2}{H_3}-\frac{H_1}{H_2}\right)=1.
\]
Hence \(c_6=c_7\). Stage 7 of the first vector identity now gives \(\theta a_{76}v_6=0\), so **\(\theta=0\)**. This is the step that also captures the generic branch. We never assumed \(c_7=1\).

### 3. The contradiction is a three-node quadrature calculation

Pairing \(Cv=c_6v\) with \(b^T,b^TA,b^TA^2\) says
\[
\int_0^1(1-t)^n(t-c_6)h(t)\,q(t)\,dt=0
\qquad\text{for every }q\in\mathbb P_2.
\]
Indeed, the three adjoint integration weights are proportional to \((1-t)^{n+j}\), \(j=0,1,2\).

For \(h=t^2\) or \(t^3\), take \(q(t)=t-\overline{c_6}\). The integral is strictly positive.

For \(h=t(t-x)(t-x/2)\), the monic polynomial
\[
(t-c_6)(t-x)(t-x/2)
\]
must be the degree-three orthogonal polynomial for \(t(1-t)^n\,dt\). That polynomial is precisely the monic normalization of \(P_n\), as one can check against \(1,t,t^2\). **Two of its Gaussian nodes would therefore have to be in the ratio \(2:1\).** I get
\[
\operatorname{Res}_x\!\big(P_n(x),8P_n(x/2)\big)
=13824(n+5)^3(n+6)^2(n+7)
  (17n^3-56n^2-619n-942).
\]
The last cubic has one positive root by Descartes’ rule, and it lies strictly between 8 and 9. Thus no nonnegative integer \(n\) admits the required pair.

**Proof status.** I checked the resultants exactly. The argument uses Lemma W, the \(\mathrm{Sp}_n(7,8)\) exclusion recorded in the notes, and the five-weight necessity at \((5,5)\). For a fully characteristic-zero writeup, I would make one dependency explicit. Section 8’s sparse recurrence already works at \(r=5\) to exclude the sole interior index \(k=3\) when \(c_5=0\). When \(c_5\ne0\), its suffix argument gives either a singleton or geometric moments. Section 2b excludes singleton support for a nonzero quadratic weight. Together these give exactly the necessity used above, without the older single-prime classification. The proposed result closes \(F(n,7,9)\); the higher-stage steps toward \(s\ge p+4\) still require their own arguments. [Lower-bound reductions](../analysis/lower_bound/NOTES.md)

### Two experiments I would prioritize next

- **For the next proof cut, compute the right polynomial space before generating tableau equations.** At \((6,6)\) the updated notes leave just two cubic weights. For each one, form the small matrix with entries \(L_r(w\,t^k)\) for the available prefix words \(w\). Its nullspace lists the possible right-cut polynomials \(h\). Then test the tail moment identities on that space. At \((5,5)\), the decisive information was the extra root \(x/2\), which is invisible in a calculation that retains only the dimension of the left defect space. This gives a specific inexpensive first test at the next order.

- **For the 17-stage search, test whether an 18-stage solution family approaches a deletable stage.** Finding 26 reports that deleting a nearly unused stage and re-solving stalls. The stored 18-stage points offer a different experiment because they have roughly 11–12 numerical tangent directions in the full tableau. For each candidate stage \(i\), form \(d_i=(b_i,a_{i+1,i},\ldots,a_{18,i})\), whose vanishing makes the stage exactly deletable. If \(N\) spans the numerical nullspace of the full order Jacobian, solve the small least-squares problem \(\min_z\|d_i+Dd_iNz\|\), with a trust radius and consistent coefficient scaling. Rank stages by their **predicted attainable reduction**, then continue the best one along the order-11 family with a corrector. A stage with appreciable initial coupling can be a better candidate than the smallest column if its coupling is free to move. The same diagnostic can be run on the five-dimensional structured tangent space to see whether approaching deletion requires leaving the Lobatto design. [Findings 25–26](../FINDINGS.md)
