# ChatGPT's claim: sharper linear term in the stage bound of FINDINGS 55, and an exact count

Received from the user on 2026-12-15 (a ChatGPT answer pasted into the supervisor's session). The text below is
ChatGPT's, unchanged. "The attachment" is `realization/nonlinear/PROOF.md`; "the proof's refinement that adds a free
stage only at triangular fronts" is the paragraph "Fewer auxiliary stages" there (from
`cgpt/lower-bound-slack-constructions.md`).

---

Yes. **The construction as written gives**
\[
\boxed{a(p)\le \left\lfloor \frac23p^{3/2}+\frac72p\right\rfloor,\qquad p\ge3.}
\]
**Using the proof's refinement that adds a free stage only at triangular fronts gives**
\[
\boxed{a(p)\le \left\lfloor \frac23p^{3/2}+3p\right\rfloor,\qquad p\ge3.}
\]
In particular, the \(O(\sqrt p)\) in the attachment's refined upper bound can be dropped. There is also a sharper, nonrecursive integer formula for the stage count. At order 100 it gives **932 stages** for the construction as written and **896** with the triangular-front refinement. The separate 769-stage method uses further optimizations.

### Why the linear coefficient improves

Let \(T_j=j(j+1)/2\), let \(r_m\) be the least \(j\ge0\) with \(T_j\ge m\), and put \(F(m)=\sum_{i=1}^m r_i\). The useful identity is
\[
F(m)=m r_m-\binom{r_m+1}{3}
=\max_{j\in\mathbb Z_{\ge0}}\left(jm-\frac{j^3-j}{6}\right).
\]
Indeed, the difference between consecutive terms in the maximum is \(m-T_j\). Maximizing over real \(j\ge0\) therefore gives
\[
F(m)\le \frac{2\sqrt2}{3}\left(m+\frac16\right)^{3/2}.
\]
This is where the proof saves a linear term. The pointwise estimate \(r_i\le\sqrt{2i}+\tfrac12\) charges a rounding loss at every index. Summing the triangular blocks exactly leaves only an \(O(\sqrt m)\) discrepancy.

For a dense order \(n\ge3\), take \(q=\lfloor(n-1)/2\rfloor\) as in the attachment, and write \(U(m)=T_{r_m-1}\) for \(m\ge1\), with \(U(0)=0\). Step 4 gives
\[
D(n)\le D(q)+q+1+F(n-1)-F(q)+U(n-1)+C,
\]
where \(C\) is the number of free stages. Set \(E(n)=D(n)-F(n)\). Since \(F(n-1)=F(n)-r_n\),
\[
E(n)\le E(q)+q+1+U(n-1)+C-r_n.
\]

- **As written**, \(C=n-1-q\). Using \(U(n-1)\le n-2\) and \(q\le(n-1)/2\), induction gives \(E(n)\le4n\).
- **With triangular fronts**, \(C\) counts triangular numbers strictly between \(q\) and \(n-1\), so \(C\le r_n\). The term \(-r_n\) absorbs the entire free-stage charge. Induction now gives \(E(n)\le3n\), since \(3q+q+1+U(n-1)\le3n\).

Both inductions start from \(D(1)=1,D(2)=2\). For the endpoint, take \(n=\lfloor(p-1)/2\rfloor\) and \(e=p-n-2\). Step 5 adds \(n+1+F(e)+U(e)+e\) stages. For \(e\ge1\), \(U(e)\le e-1\), and
\[
F(n)+F(e)\le \frac23p^{3/2},
\]
because both \(n+\tfrac16\) and \(e+\tfrac16\) are at most \(p/2\). The remaining terms are at most \(5n+2e\) in the original construction and \(4n+2e\) in the refinement. These give the two boxed bounds. The case \(p=3\) uses three stages directly.

### Exact count for the prescribed construction

For finite \(p\), I would use the following expression. Define
\[
J=\lfloor\log_2(n+1)\rfloor-1,\qquad
n_j=\left\lfloor\frac{n+1}{2^j}\right\rfloor-1,\qquad
h(m)=\left\lfloor\frac{\sqrt{8m+1}-1}{2}\right\rfloor.
\]
Then \(n_0=n\), \(n_J\in\{1,2\}\), and the stage budget is
\[
\boxed{\displaystyle
n_J+n+1+F(e)+U(e)+e+
\sum_{j=0}^{J-1}
\left[
n_{j+1}+1+F(n_j-1)-F(n_{j+1})+U(n_j-1)+C_j
\right],}
\]
where
\[
C_j=
\begin{cases}
n_j-1-n_{j+1}, & \text{construction as written},\\[2mm]
h(n_j-2)-h(n_{j+1}), & \text{triangular-front refinement}.
\end{cases}
\]
The second line counts exactly the triangular numbers in the open interval \((n_{j+1},n_j-1)\). There are only \(J\) summands, and \(F\) has the cubic closed form above.

| Order \(p\) | Construction as written | Triangular-front refinement |
|---:|---:|---:|
| 20 | 90 | 85 |
| 50 | 348 | 333 |
| 60 | 449 | 429 |
| 100 | 932 | 896 |
| 1,000 | 24,347 | 23,886 |

I checked these values independently by summing the original layer costs in Steps 4 and 5.
