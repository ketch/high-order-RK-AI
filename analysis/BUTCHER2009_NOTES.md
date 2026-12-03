# Butcher (2009), CAMQ 17(3) 433–445: what it contains and what it means for the (9,12) proof plan

Source: J. C. Butcher, "On fifth and sixth order explicit Runge-Kutta methods: order conditions and
order barriers", Canad. Appl. Math. Quart. 17 (2009) 433–445. It is in `literature/Butcher_2009_CAMQ_17_3.pdf`
and was read in full on 2026-12-03.

**Notation**, as in the paper: $C=\operatorname{diag}(c)$, $\hat c_i=1-c_i$, $\hat C=\operatorname{diag}(\hat c)$,
and $A$ is strictly lower triangular, with $c=A\mathbf 1$.

## Contents

1. **Sections 2–3: scalar and vector order conditions.** For a scalar non-autonomous equation, some
   elementary differentials coincide. The number of order conditions is therefore 1, 2, 4, 8, 16, 31
   for orders 1–6, instead of 1, 2, 4, 8, 17, 37 for systems.
2. **Section 4: a method of "ambiguous order".** It has 6 stages, order 5 for scalar problems and only
   order 4 for systems, and it is checked numerically.
3. **Section 5: Lemma 4 and Theorem 5.**
   - **Lemma 4.** If the order is at least $k+\ell+m$, then
     $b^T\hat C^{k-1}A^{\ell}C^{m-1}c=(k-1)!\,m!/(k+\ell+m)!$. The proof expands $\hat C^{k-1}$
     binomially and uses the order conditions for the trees $[\tau^{j-1}[_\ell\tau^m]_\ell]$.
   - **Theorem 5.** No $s$-stage explicit method has order $s$ when $s\ge5$. This is a new proof of the
     first barrier.
   - The paper cites Butcher 1965 for $s^*(7)=9$ and Butcher 1985 for $s^*(p)\ge p+3$ when $p\ge8$. It
     contains **no proof of the second barrier ($s\ge p+2$) or the third ($s\ge p+3$)**.

## The proof of Theorem 5, checked

The proof builds a $3\times2$ matrix $M$.
- **Rows:** $b^TA^{s-3}$, then $b^T(\hat C-\hat c_sI)A^{s-4}$, then
  $b^T(\hat C-\hat c_sI)(\hat C-\hat c_{s-1}I)A^{s-5}$.
- **Columns:** $Ac$ and $(C-c_2I)c$.

**Why $M$ has rank at most 1.** $A$ is strictly lower triangular.
- Every row vector is zero outside entries $1,2,3$. For the second and third rows, the factors
  $(\hat C-\hat c_s I)$ and $(\hat C-\hat c_{s-1}I)$ remove entries $s$ and $s-1$ first.
- Every column vector is zero outside entries $3,\dots,s$, because $c_1=0$.
- So $M=u_3v_3^T$, where $u_3$ and $v_3$ collect the third entries, and $M$ has rank at most 1.

**Why the entries are known.** Lemma 4 and the order conditions give every entry. The result factors
as $M=LHT$, with
$$L=\begin{pmatrix}1&0&0\\1&-\hat c_s&0\\2&-(\hat c_s+\hat c_{s-1})&\hat c_s\hat c_{s-1}\end{pmatrix},
\quad H=\begin{pmatrix}1/s!&1/(s-1)!\\1/(s-1)!&1/(s-2)!\\1/(s-2)!&1/(s-3)!\end{pmatrix},\quad
T=\begin{pmatrix}1&2\\0&-c_2\end{pmatrix}.$$

**The conclusion.**
- $c_2\ne0$, because $b^TA^{s-2}c=b_s a_{s,s-1}\cdots a_{32}\,c_2$ must equal $1/s!$.
- With $c_2\ne0$, rank $M\le1$ forces $\hat c_s=\hat c_{s-1}=0$, that is, $c_s=c_{s-1}=1$.
- But then $b^T\hat CA^{s-3}c=0$, while Lemma 4 requires it to be $1/s!$. That is the contradiction.

**My checks (2026-12-03):**
- Lemma 4 holds on Khashin's refined (13,9) method for all $k+\ell+m\le9$, with relative error at most
  $1.7\times10^{-13}$.
- The rank case split was redone with sympy:
  - $\det L=-\hat c_s^2\hat c_{s-1}$;
  - one $2\times2$ minor of $M$ is $-c_2\hat c_s/((s-1)!\,s!)$, so rank $\le1$ with $c_2\ne0$ needs $\hat c_s=0$;
  - with $\hat c_s=0$, the other minors are $\mp c_2\hat c_{s-1}/((s-1)!\,s!)$, so $\hat c_{s-1}=0$ as well.
- The paper's wording ("one of the matrices ... has rank only 1") is loose, but its conclusion
  $\hat c_s=\hat c_{s-1}=0$ is correct.
- The text was extracted with pdftotext. Some displayed formulas came out garbled. $L$, $H$ and $T$
  above are my reconstruction, recomputed from Lemma 4. Their product matches the entries I derived
  directly, for example $b^TA^{s-3}(C-c_2I)c=2/s!-c_2/(s-1)!$.

## What it changes for `PROOF_FEASIBILITY_9_12.md`

- **It does not give the hard barriers.** The note listed this paper among the inaccessible sources
  for the proofs of $s\ge p+1$, $p+2$ and $p+3$. It only reproves $s\ge p+1$. The $p+2$ and $p+3$
  proofs are in Butcher 1965 and 1985, which are now in `literature/`
  (`Butcher-1965-nonexistence.pdf`, `Butcher-1985-nonexistence.pdf`).
- **It gives a second proof technique, short and with few cases.** Choose left vectors
  $b^Tq(\hat C)A^{\ell}$ and right vectors $A^{\ell'}r(C)c$. Explicitness confines their supports to a
  few overlapping indices, and the order conditions (through Lemma 4) fix all their inner products. The
  rank of the resulting matrix is then bounded by the size of the overlap, and comparing the two gives
  necessary conditions such as $c_s=c_{s-1}=1$, and finally a contradiction. Here the only case
  split is on $c_2$ and on $\hat c_s\hat c_{s-1}$.
- **The same idea at (9,12) is untested, and I expect it to be weaker.** With $s=p+3$, the chains
  $A^{\ell}$ that the order conditions can reach (at most $p$ vertices in all) are shorter than the
  stage count. The left and right supports then overlap in about 4 indices instead of 1, so the rank
  bound is about 4 rather than 1. More parameters stay free, and the case analysis grows. This is my
  estimate, not a computation.
- **A cheap automated version could be calibrated first.** Enumerate left/right families of this
  form, compute their Gram matrices from the order conditions alone, and look for rank conflicts. Use
  them to derive forcing lemmas for route (a)/(c) of the plan. Calibration order:
  1. reproduce Theorem 5 at $(5,5)$ and $(6,6)$;
  2. test whether it reaches the second barrier at $(7,8)$, which Butcher's 1965 proof needed more for;
  3. only then try (8,10) and (9,12).

  This is a suggestion, not something I have tried.
- **One parallel with the numerics.** The conclusion $c_s=c_{s-1}=1$ in the hypothetical $s=p$ case
  resembles the structure every known record method has: $c_s=1$, D(1), and nodes close to 1 near
  the end. This is only an analogy; nothing here proves anything about $s=p+3$.
