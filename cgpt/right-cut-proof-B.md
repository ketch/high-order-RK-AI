# The endpoint B for every integer weight

I get a proof of **B in the form \(F(n,9,12)\) for every integer \(n\geq0\)**. In particular, every point of \(\mathrm{Sp}_0(9,12)\) has \(c_{12}=1\). I have not closed A.

The new ingredient is that the cut after stage 6 produces **two adjacent monomials** on the right. A linear combination can therefore kill stage 7 as well, while retaining a nonzero exact polynomial. On the remaining five stages, the argument for \(A'\) gives *two* incompatible values for the same recurrence coefficient.

### 1. The cut after stage 6 produces a nonzero left weight

Fix \(n\geq0\), put \(L(f)=\int_0^1(1-t)^nf(t)\,dt\), and absorb the usual \(1/n!\) into \(b\). Suppose \(c_{12}\ne1\). The exclusions already established in the project give three facts:

- The tableau is irreducible, since a reduction would give a point of \(\mathrm{Sp}_n(9,11)\).
- \(b_{12}\ne0\), by the same exclusion.
- \(a_{12,11}\ne0\). Otherwise \(b^TA\) is supported on stages 1–10 and gives a point of \(\mathrm{Sp}_{n+1}(8,10)\).

Both smaller systems are empty by the Butcher reductions recorded in the notes. [Proof notes, §0](../analysis/proof/NOTES.md)

Take all left words of length at most three. Their exact weights span \((1-t)^n\mathbb P_3\), of dimension four. Let \(K\) be the combinations whose stage vectors vanish on stages 7–12. I claim that **some combination in \(K\) has nonzero exact weight**.

Indeed, if \(\rho(K)=0\), the dimension count in the proof of Lemma Rank gives
\[
\dim D_3\leq 6-4=2.
\]
But \(D_3\) contains the orbit through two letters of the row
\[
\delta^T=b^T\left[A-\frac{I-C}{n+1}\right],
\qquad \delta_{12}\ne0.
\]
Work on stages 2–12, as in Lemma Red. If that orbit spans at most two dimensions, its sequence of spans through lengths \(0,1,2\) must stabilize by length two. Its stabilized span is invariant under right multiplication by \(A,C\). Every row in it annihilates \(c\), since all are zero-weight combinations of length at most three. Consequently \(\delta^Twc=0\) for *every* word \(w\), contradicting irreducibility.

We therefore have a nonzero weight \(r=(1-t)^nq\), \(\deg q\leq3\), carried at order six on the leading six stages. Section 8’s characteristic-zero classification gives precisely the two possible moment supports
\[
\{1,2\}\qquad\text{or}\qquad\{1,5\}.
\]
Here \(m_j=\int_0^1t^jr(t)\,dt\). [Six-stage classification, §8](../analysis/proof/NOTES.md)

### 2. Two right polynomials survive, so we can kill one more stage

Take combinations of right words of length at most three applied to \(c\). Let \(E\) be the space of exact polynomials of combinations that vanish on stages 2–6. Then
\[
E\subseteq\operatorname{span}\{t,t^2,t^3,t^4\},
\qquad \dim E\geq2.
\]

To see the dimension bound, each linear functional on the four polynomial coefficients that annihilates \(E\) factors through the stage values on 2–6. Its representing row belongs to \(PW_5(A_{1:6})\). That space has dimension at most two, because restriction to stages 5 and 6 is injective by Lemma W on the leading four-stage block. Thus \(\operatorname{codim}E\leq2\).

For \(h\in E\), the left weight from step 1 annihilates \(h,th,Jh\). The word budget is exactly sufficient: three letters on the left, three on the right, and one between them. Writing out the coefficients gives

| Moment support of \(r\) | Resulting space \(E\) |
|---|---|
| \(\{1,2\}\) | \(\operatorname{span}\{t^3,t^4\}\) |
| \(\{1,5\}\) | \(\operatorname{span}\{t^2,t^3\}\) |

For example, in the first case \(\int r\,th=0\) kills the coefficient of \(t\), after which \(\int r\,h=0\) kills that of \(t^2\). The dimension bound makes each displayed inclusion an equality.

Choose representatives of the two monomials and take a nontrivial combination killing stage 7. Its vector \(v\) is supported on stages 8–12, and its exact polynomial is
\[
h=t^d(u+zt),\qquad d\in\{2,3\},\quad (u,z)\ne(0,0).
\]
Set \(H_j=L(J^jh)=b^TA^jv\) for \(0\leq j\leq4\). Direct integration gives
\[
H_j=\frac{n!\,d!}{(n+d+j+1)!}
\left(u+\frac{(d+1)z}{n+d+j+2}\right).
\]
**At most one of \(H_0,\ldots,H_4\) vanishes.** This is what the two adjacent monomials buy us.

### 3. Both possibilities for \(H_4\) lead to contradictions

**Suppose first that \(H_4=0\).** Then \(H_3\ne0\). The vector \(A^3v\) is supported on stages 11 and 12, so
\[
0=H_4=b_{12}a_{12,11}(A^3v)_{11}.
\]
Both factors preceding \((A^3v)_{11}\) are nonzero. Thus \(A^3v\) lives entirely on stage 12. On the one hand, \(b^TCA^3v=c_{12}H_3\). On the other, the exact identity gives
\[
b^TCA^3v=L(tJ^3h)=H_3-(n+1)H_4=H_3.
\]
This forces \(c_{12}=1\).

**Now suppose \(H_4\ne0\).** Then \(e_i=A^iv\), \(0\leq i\leq4\), form a triangular basis on stages 8–12. The defect \(\delta^T\) kills every \(wv\) with \(|w|\leq3\), and \(\delta^Te_4\ne0\). Consequently
\[
Ce_i=c_{8+i}e_i+\theta_i e_{i+1},\qquad i=0,1,2.
\]
For detail, triangularity excludes components below \(e_i\). The equalities \(\delta^TA^rCe_i=0\), \(0\leq r\leq2-i\), successively remove the coefficients of \(e_4,e_3,\ldots,e_{i+2}\). The coefficient of \(e_i\) is the diagonal entry \(c_{8+i}\).

Pair these three identities with \(b^TA^j\). Exact integration gives
\[
(1-c_{8+i})H_{i+j}
=(\theta_i+n+j+1)H_{i+j+1},
\qquad 0\leq j\leq3-i. \tag{1}
\]

If \(H_3=0\), then \(H_2H_4\ne0\). Equation (1) with \(i=0,j=2\) gives \(c_8=1\). The same equation at \(j=1,3\) now requires both \(\theta_0=-n-2\) and \(\theta_0=-n-4\).

It remains that \(H_3H_4\ne0\). For each \(i=0,1,2\), use the two equations with \(i+j=2,3\) and subtract. This gives
\[
(1-c_{8+i})
\left(\frac{H_3}{H_4}-\frac{H_2}{H_3}\right)=1.
\]
Hence \(c_8=c_9=c_{10}\). Reading \(Ce_0=c_8e_0+\theta_0e_1\) at stage 9 gives \(\theta_0=0\). Reading \(Ce_1=c_9e_1+\theta_1e_2\) at stage 10 likewise gives \(\theta_1=0\). The leading entries of \(e_1,e_2\) are nonzero by triangularity.

But compare (1) at \((i,j)=(0,3)\) and \((1,2)\). Their left sides agree, and \(H_4\ne0\), so
\[
\theta_1=\theta_0+1.
\]
This is the contradiction. It closes the last case and proves \(F(n,9,12)\), subject to the previously established project lemmas.

### What this settles

This proves **the endpoint statement B used in the final lower-bound argument**. It bypasses the proposed stronger intermediate assertion that \(G((1-t)^n(\alpha-t);8,10)\) is empty for every \(\alpha\). The only classification it uses is the completed \((6,6)\) one. The argument above is new and still merits an independent check, particularly the six-stage cut and the word budgets.

**A remains the missing endpoint.** At \((8,11)\), keeping the same leading six-stage block at order six permits only two left letters. The resulting weights lie in \((1-t)^n\mathbb P_2\), and the six-stage classification excludes every nonzero one. Thus the step that produced the two adjacent monomials for B disappears. There is a concrete constraint in its place: the rank count gives \(\dim D_2\leq 5-3=2\), while irreducibility under \(c_{11}\ne1\) forces \(\delta\) and its one-letter descendants to span at least two dimensions. Hence **\(\dim D_2=2\)** on any counterexample to A. That equality is the point at which I would resume the proof.
