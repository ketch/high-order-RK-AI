# Can realization theory explain the extra stages in explicit Runge–Kutta methods?

**Objective.** Recover the first nontrivial stage barrier, order five requires at least six stages, using only rooted-caterpillar order conditions. Use the existing proof as a benchmark. The question is which step forces an explicit tableau to have more stages than the dimension visible in its prescribed input-output data.

### Setup and a limitation of the simplest approach

Let \(A\) be strictly lower triangular, \(c=A\mathbf1\), and \(C=\operatorname{diag}(c)\). For a word \(w\) in \(A,C\), write \(h(w)=b^TM_w\mathbf1\), multiplying matrices in the written order. Its tree order is \(1+|w|\). The exact caterpillar weight is particularly easy to generate. Read the word from right to left starting with the polynomial 1, interpret \(C\) as multiplication by \(x\) and \(A\) as integration from 0 to \(x\), then integrate the result over \([0,1]\). For example, \(h(AC)=1/6\) and \(h(CA)=1/3\) at order three.

Split words into prefixes \(u\) and suffixes \(v\). The finite Hankel block \(H_{u,v}=h(uv)\) factors into rows \(b^TM_u\) and columns \(M_v\mathbf1\). If each prefix contains at least \(a\) copies of \(A\) and each suffix at least \(d\), only stages \(d+1,\ldots,s-a\) contribute. A nonzero block of rank \(r\) therefore proves \(s\ge a+d+r\).

**This single-block bound can never beat \(s\ge p\) using weights prescribed through order \(p\).** Let \(V\) be the maximum suffix length in a fully prescribed rectangular block. In the exact polynomial realization, each suffix of length \(j\) produces a scalar multiple of \(x^j\). Thus \(r\le V-d+1\). Since the longest suffix pairs with every prefix, \(1+V+a\le p\). Combining the two gives \(a+d+r\le p\). The one-entry block for \(A^{p-1}\) attains the ceiling. This rules out a brute-force search for a better isolated minor.

### First experiment

1. Assume \(p=s=5\). Track **differences of columns** that are identical in the polynomial realization but can differ in a tableau. Start with the stage-order defect \(z=Ac-C^2\mathbf1/2\). Every prefix of length at most two satisfies \(b^TM_u z=0\) by the order-five conditions. Yet if \(j\) is the first index with \(c_j\ne0\), then \(z_j=-c_j^2/2\ne0\). This gives a concrete nonzero vector that the permitted prefix tests cannot detect.
2. Track \(z,Az,Cz\) against the available prefix rows and the nested coordinate subspaces imposed by explicitness. Use the *same* diagonal \(C\) and triangular \(A\) in every block. The tall-tree condition \(b^TA^4\mathbf1=1/120\) forces \(b_5a_{54}a_{43}a_{32}a_{21}\ne0\), so in this test case the first nonzero defect is already at stage 2.
3. Compare the resulting argument line by line with the project's order-five proof. Identify the first contradiction, or the specific extra identity the argument still needs. Keep the derivation over a characteristic-zero field and verify any proposed rank certificate in exact arithmetic.

**Deliverable.** A short lemma and a reproducible order-five calculation. If it works, test the same lemma at the next stage barrier before generalizing. If it stalls, exhibit the remaining degrees of freedom in the weakened realization problem. Either result should explain which feature of a genuine RK tableau is responsible for the extra stage.

The relevant connections are finite Hankel realization for noncommutative series, the invariant subspaces in *Algebraic Structure of the Weak Stage Order Conditions for Runge–Kutta Methods*, and the rows \(b^TA^j\) in the private *Discussion with Jim Verner* notes.
