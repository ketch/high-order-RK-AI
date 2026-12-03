> **Manager's checks (2026-12-03).** Written by a subagent. I checked independently:
> - Butcher 1985 (p. 522, eq. (1.3)) uses only conditions $b^TZ_{m-1}\cdots Z_2c$ with $Z_i\in\{A,C\}$,
>   i.e. spine-tree conditions. The figure "127 conditions" does not appear in the paper's text; it is
>   the agent's count.
> - Butcher's book (2016) has Theorem 324B ($s=p$ impossible for $p\ge5$) and says there are "no
>   published results dealing with higher orders"; the 1965 paper's Lemmas 2–8 are where the agent says.
> - Spine trees: $1,1,2,4,\dots,128$ of orders 1–9, 256 in all (my own count).
> - msolve, with my own generator: Sp(4,4) positive-dimensional; Sp(5,5) and Sp(6,6) have no
>   solutions mod 65521.
> - Not checked: the stage-removal and random-start results, the $g(n)$ details of Case 0, the
>   "single term first appears at order $s-2$" analysis.
> The agent's scripts and solutions are in `analysis/case_code/` (copied from its scratch folder).

# Proving that no 12-stage explicit RK method of order 9 exists: a Butcher-style case analysis (2026-12-03)

Written by a subagent. I read Butcher 1965 and 1985 in full, the order-barrier sections of HNW I and
Butcher's 2016 book, and parts of Khashin 2013 (pp. 686–688), Butcher 1995 (p. 202) and Stepanov 2025.
I did not read Cassity 1969 or Khashin 2014 in this session. Statements attributed to a source are
ones I read there. **[own]** marks my own reasoning or speculation; **[computed]** marks computations
from this session. Scratch code is in
`/private/tmp/claude-503/-Users-user--claude-spares-spare-KgXpub/d70825b8-55af-4722-ae29-24c74b103486/scratchpad/case/code/`.
That code is my own small JAX code. It was written before the instruction to use
`search/rkjit.py` arrived, and rkjit evaluates all trees, not the subset used here.

## Notation

- An explicit method has $s$ stages, $c=A\mathbf 1$ and $C=\operatorname{diag}(c)$.
- $S_n(p,s)$ (Butcher 1965, p. 410) is the set of $s$-stage tableaux whose elementary weights satisfy
  $\Phi(t)=|t|!/(\gamma(t)\,(n+|t|)!)$ for all $|t|\le p$. This is quadrature against the weight
  $(1-x)^n/n!$. $S_0$ is ordinary order. $S(p,s)=\bigcup_n S_n(p,s)$.
- A **spine tree** is a rooted tree in which every vertex has at most one non-leaf child. The order
  condition for a spine tree has the form $b^TZ_{m-1}\cdots Z_2c=\text{const}$ with each $Z_i\in\{A,C\}$.
  There are $2^{m-2}$ spine trees of order $m\ge2$. Of the 486 trees with $|t|\le9$, 256 are spine
  trees (counting the single tree of order 1).
- The **spine system** $\mathrm{Sp}(p,s)$ is the set of spine-tree conditions with $|t|\le p$, for $s$ stages.

## 1. How the published proofs work

### Butcher 1965 (Math. Comp. 19, 408–417): $s\ge p+1$ for $p\ge5$, $s\ge p+2$ for $p\ge7$

**Reduction lemmas.** These are the induction engine.
- **Lemma 2 (p. 411).** If $P\in S_n(p,s)$, deleting the last stage and replacing $b$ by $b^TA$ gives a
  member of $S_{n+1}(p-1,s-1)$. This is why every barrier propagates as $(p,s)\to(p+k,s+k)$
  (Lemma 11, Lemma 14), and why the weight parameter $n$ has to be carried along.
- **Lemma 3 (p. 412).** If $c_s=1$, then $\bar b_j=b_j(1-c_j)/(n+1)$ also gives a member of
  $S_{n+1}(p-1,s-1)$.
- **Lemmas 4–7 (pp. 413–414).** These close degenerate branches:
  - $b_s=0$ drops a stage (Lemma 4).
  - $c_2=0$ merges stages 1 and 2 (Lemma 5).
  - $c_{s-1}=c_s=1$ gives $S(p-1,s-2)$ (Lemma 6).
  - $c_s=1$ and $b_{s-1}=0$ gives $S(p-1,s-2)$ (Lemma 7).

**The rank lemma (Lemma 1, p. 410).** Let $U,V$ be $3\times3$ matrices with $U^TV$ of rank 2 and zero
last row and column. Then $u_{13}=0$ or $v_{33}=0$. In applications, $U$ holds "right" quantities of
stages $i_1,i_2,i_3$ (such as $c_i$, $c_i^2$ and $2\sum_ja_{ij}c_j-c_i^2$). $V$ holds "left" quantities
(such as $b_i$, $b_ic_i$ and $(n+1)\sum_jb_ja_{ji}-(1-c_i)b_i$). The entries of $U^TV$ are fixed by
order conditions.

**The chain of results.**
- $S(4,4)\Rightarrow c_4=1$ (Lemma 9).
- $S(5,5)=\emptyset$ (Lemma 10). Lemma 1 is applied twice; the alternatives $c_2=0$ and $b_s=0$ are
  closed by Lemmas 4–5, and then Lemma 6 is applied.
- $S(6,7)\Rightarrow c_7=1$ (Lemma 12, pp. 415–416). This uses a $6\times6$ version of the rank
  argument and a tree of four alternatives (4)–(7).
- $S(7,8)=\emptyset$ (Lemma 13, p. 416).

**What gets forced.** Only node values and vanishing products are forced: $c_s=1$, and alternatives
such as $c_3'c_3=0$ or $b_7(1-c_7)=0$. Nowhere is C(2), D(1) or $b_2=0$ forced.

**Real-number arguments: none that I found.** The contradictions are of the form
$0=1/(n+6)!$ (p. 416).

**Case tree.** About ten leaves in Lemmas 12–13.

### HNW I (2nd ed.), Section II.5, "The Butcher Barriers", pp. 173–174, and Butcher's book (2016), Subsection 324, pp. 200–202

- Both reprove $s=p\ge5$ impossible with a short spine-tree argument. The book's Theorem 324B is the
  cleanest version:
  - Since the left-hand sides satisfy $(324a)\times(324d)=(324b)\times(324c)$ (for example,
    $b^TA^{p-4}(C-c_4I)(C-c_2I)c\cdot b^TA^{p-4}A^2c$), the right-hand sides must satisfy the same
    relation. This forces $c_2(c_4-1)=0$, and likewise $c_2(c_5-1)=0$.
  - Then $b^TA^{p-5}(C-I)A^2c$ is zero by triangularity, while the order conditions require
    $(4-p)/p!$.
- Neither source proves the $p+2$ or $p+3$ barriers: HNW pp. 179 and book p. 202 both refer to the
  original papers. The book adds, on p. 202, that higher barriers seem likely but "there are no
  published results dealing with higher orders".

### Butcher 1985 (BIT 25, 521–540): no method with $10+n$ stages and order $8+n$

**Setup (pp. 521–522).** Replacing $b^T$ by $b^TA^n$ reduces the problem to 10 stages with weight $n$.
The proof then uses **only** the conditions of eq. (1.3),
$b^TZ_{m-1}\cdots Z_2c = z_2\cdots z_{m-1}/(n+m)!$ with $m\le8$ and $Z_i\in\{A,C\}$. These are
exactly the 127 spine-tree conditions of orders 2–8. Butcher states this explicitly (p. 522): the
assumption that all conditions of the form (1.3) hold "leads to a contradiction".

**Two families of auxiliary vectors (Section 2, pp. 522–524).**
- A left vector $B$ is a combination of $b^TA^2$ and $b^T(c_{10}I-C)A$ (cases A–F, chosen according to
  which coefficients vanish). It satisfies $B_8=B_9=B_{10}=0$.
- A right vector $D$ is a combination of $Ac$, $c^2$ and $c$ (cases a–c). It satisfies
  $D_1=D_2=D_3=0$.
- Every condition $B^T(\text{word})D$ then has a value $[P\ Q]\,G\,[R\ S]^T$ in four scalars
  $P,Q,R,S$, eq. (2.1). There are further variants (2.2)–(2.5), with $\bar B$, $\bar D$, $\hat B$
  defined in degenerate cases.

**Single-term products (Table 2.1, pp. 526–527).** By triangularity, many $B^T(\cdot)D$ collapse to
one monomial, for example $X_1=B_7a_{76}a_{65}a_{54}D_4$. Identities between monomials, such as
$X_1X_2=X_3X_4$, then give polynomial relations among the right-hand sides $Y_m$. These relations
involve only $P,Q,R,S$, $c_4,\dots,c_7$ and $n$. This is the same "cross-ratio" device as in
Theorem 324B, in a far more elaborate form.

**Case 0 (pp. 528–530).** If $\det M\ne0$ (eqs. 3.1–3.5), then $c_4=c_5$ and $c_6=c_7$.
- $c_4$ and $c_6$ must be two zeros of the cubic Jacobi polynomial for the weight $x(1-x)^{1+n}$,
  and $-2S/R$ is the third zero.
- Eliminating the remaining unknowns gives a quintic in $x$. Its resultant with $p$ vanishes only if
  $g(n)=17n^3-5n^2-680n-1600=0$.
- $g$ has no non-negative integer root ($g(7)=-774$, $g(8)=1344$, and $g$ has a single positive
  root), so Case 0 is impossible.

**Cases 1–16 (pp. 530–540).** These treat $PQRS(u_0R+u_1S)=0$ and its sub-branches. The branch
variables are which of $a_{65}$, $a_{54}D_4$, $B_7a_{76}$ vanish, and which of
$c_4=c_5$, $c_6=c_7$, $c_7=1$, $c_8$, $c_9$ or $c_{10}=1$ hold. There are 17 cases in all. Each ends
either in a small inconsistent linear or polynomial system in $n$, or in a later case.

**What gets forced.**
- Generically: coincident node pairs at Gauss–Jacobi points ($c_4=c_5$, $c_6=c_7$). **[own]** This
  is the "node cluster" pattern of Stepanov's 15-stage method; see `STRUCTURE_COMPARISON.md`.
- In the degenerate branches: $c_7=1$, and one of $c_8,c_9,c_{10}$ equal to 1.
- Again, C(2), D(1) and $b_2=0$ are never forced.

**Real-number arguments: none essential.**
- The statement that the Jacobi zeros lie in $(0,1)$ (p. 529) is never used.
- Descartes' rule (p. 530) is applied to $g(n)$, which is a statement about the integer $n$, not
  about the method.
- In Case 8, "$\det=2(N+3)^2(N+4)>0$" only needs the determinant to be nonzero.
- **[own]** So the 1985 proof, like the 1965 one, is valid over $\mathbb C$, for each fixed integer
  $n\ge0$. It depends on $n$ being an integer: $g$ has a real root between 7 and 8.

### Consequence **[own, checked computationally]**

Every published barrier proof I read uses only spine-tree conditions:
- 1965 (all the $U,V$ entries and their products are spine);
- HNW Theorem 5.1;
- book Theorem 324B;
- 1985 (stated explicitly).

**[own, not checked rigorously]** Spine trees are exactly the trees whose elementary differentials
survive for linear non-autonomous systems $y'=M(x)y+g(x)$. So these proofs show more than order
barriers: they show barriers for order on linear time-dependent problems. This strengthens
Butcher 1995 (scalar order is weaker than system order) in the opposite direction.

**[computed]** Results with msolve 0.11 mod 65521, and with numerical least squares (LM):

| system | eqs/unknowns | result |
|---|---|---|
| $\mathrm{Sp}(5,5)$, msolve | 16/15 | GB $=[1]$ (empty over $\overline{\mathbb F}_{65521}$) |
| $\mathrm{Sp}(6,6)$, msolve (laptop and workstation) | 32/21 | GB $=[1]$ |
| $\mathrm{Sp}(4,4)$, msolve control | 8/10 | positive-dimensional |
| $\mathrm{Sp}(7,8)$, msolve | 64/36 | **still running** on the workstation (CPU 1, about 10 GB, started 05:59) |
| LM, 10–12 random starts: $\mathrm{Sp}(6,7)$, $(7,9)$, $(8,11)$ | | solutions found (residual $\sim10^{-16}$, coefficients $\le2.5$) |
| LM: $\mathrm{Sp}(5,5)$, $(6,6)$, $(7,8)$, $(8,10)$ | | no success; residuals $10^{-5}$–$10^{-4}$, coefficients drifting to $10^2$–$10^5$ |

**[own]** So the spine system alone appears to carry all three classical barriers. Each spine system
is still far easier to satisfy than the full system: random-start LM solved $\mathrm{Sp}(8,11)$ in
5 of 10 starts, against 1 in 280 for the full system (`search/RESULTS.md`).

## 2. Why the 1985 argument stops at $p+3$

**[own]** The engine is a single-monomial product $B_i\,a_{i,i-1}\cdots a_{j+1,j}\,D_j$.
- Butcher's $B$ is built from left words of length 2 and kills 3 stages: one more than a single word
  of that length (for example $b^TA^2$) kills.
- His $D$ is built from right words of cost 2 and kills 3 stages ($D_1=D_2=D_3=0$).
- $B$ is supported on stages $\le s-3$ and $D$ on stages $\ge4$, so the only chain from the support
  of $B$ to the support of $D$ with exactly one path runs from $s-3$ down to $4$.
- That tree has order $2+(s-3-4+1)+2=s-2$.

So with Butcher's $B$ and $D$, the single-term identities appear at order exactly $s-2$, whatever
$s$ is:
- $(8,10)$: $s-2=8=p$. The table just fits.
- $(9,12)$: $s-2=10>9$. At order 9 the analogue of $X_1$, $B^TA^4D$, has 7 monomials (paths
  $9\to5$, $9\to4$, $8\to4$), not one. The relations $X_1X_2=X_3X_4$ disappear, and with them
  Case 0's reduction to a Jacobi polynomial.
- Diagonal factors $(C-c_kI)$ can remove terms, but each costs one order, the same price as an extra
  $A$.

To get single terms at order 9 with 12 stages, one side must kill one more stage at the same cost:
for example $D$ from $\{c,c^2,Ac\}$ with $D_1=\dots=D_4=0$. **[own]** That requires a determinant to
vanish,
$\det\begin{pmatrix}c_2&c_2^2&0\\c_3&c_3^2&a_{32}c_2\\c_4&c_4^2&a_{42}c_2+a_{43}c_3\end{pmatrix}=0$,
or the analogous left-side condition built from $b_{12}a_{12,11}$, $c_{12}$, $c_{11}$ and
$b_{11}$. This is a forced *degeneracy*, not a generic property. It is the same kind of
degeneracy as C(2) or D(1) at a few stages.

Richer $B$, $D$ (more words, more combination coefficients) kill more stages but bring more unknown
scalars than $P,Q,R,S$. Whether some choice balances out is unknown. The generic branch of a
$(9,12)$ proof therefore needs a **new ingredient**:
- (i) a lemma forcing one of these determinants to vanish; or
- (ii) multi-term rank arguments in the style of the 1965 Lemma 1 (rank deficiency of
  $U^TV$ with all entries known), generalized to larger matrices; or
- (iii) a computer elimination replacing the hand-picked identities.

**[own]** An observation in favor of (ii)/(iii): every quantity is a value $b^Tu\,v\,c$ with $u$, $v$
words in $\{A,C\}$. The problem is therefore a structured **partial realization** problem: find a
nilpotent lower-triangular $A$, diagonal $C=\operatorname{diag}(A\mathbf1)$ and $b$ that reproduce a
known noncommutative series on all words of length $\le p-2$. Hankel-rank methods might organize
the search for certificates. This is speculation; I know of no literature doing this for RK.

## 3. Case-analysis plan for $(9,12)$

**Step A: decide whether $\mathrm{Sp}(9,12)$ is empty. This is the decisive question.**

[computed] Evidence so far (numerical, not a proof):

| test | result |
|---|---|
| random LM on $\mathrm{Sp}(9,12)$ (255 eqs, 78 unknowns) | 0 of 40 at 3000 evaluations: best $1.4\times10^{-5}$, coefficients 28–150. 0 of 4 at 20000: $5\times10^{-6}$–$10^{-5}$, coefficients drifting to 140–880 |
| same, $\mathrm{Sp}(9,13)$ control | best $6.6\times10^{-8}$ with coefficients about 4; not converged either |
| stage removal $(9,13)\to(9,12)$ from Khashin's refined method (penalty continuation, then polish) | failed for all 9 stages tried: residuals $2\times10^{-3}$–$0.3$, coefficients up to $3\times10^5$ |
| positive control $(9,13)\to(8,12)$ | 2 of 3 succeed ($10^{-14}$, coefficients $<5$) |
| sharper control $(8,12)\to(8,11)$, minimal stages | 2 of 6 succeed ($2\times10^{-14}$, coefficients 9 and 29) |
| negative control $(8,11)\to(8,10)$ | 0 of 9 |

So stage removal can reach minimal-stage spine solutions at order 8, but not at order 9 with 12
stages. **[own]** I judge it roughly 75% likely that $\mathrm{Sp}(9,12)$ is empty.
- If it is, the target becomes a linear-problem barrier with 256 conditions, the setting of all
  known proofs.
- If it is not, no proof in Butcher's style (spine trees only) can work, and non-spine (nonlinear)
  trees must enter. That would be a much harder, unexplored problem.

Next, in priority order:
1. Run the same removal with more starts and Moenius's embeddings.
2. Run Newton homotopy from many $\mathrm{Sp}(9,13)$ solutions.
3. If a candidate ever converges, refine it at high precision.

**Step B: certify the calibration cases over $\mathbb C$.** $\mathrm{Sp}(7,8)$ is running. Next is
$\mathrm{Sp}(8,10)$ (128 eqs, 55 unknowns); the sympy generator timed out after 250 s, so a faster
generator is needed. Empty spine systems for $(7,8)$ and $(8,10)$ would independently confirm Butcher
1965/1985 in the form a $(9,12)$ proof would take.
- $(7,8)$: provable with computer algebra, probably; it is already over 10 minutes and 10 GB on one
  core.
- $(8,10)$ as a single Gröbner basis: unclear, likely too big. It should instead be done by
  branches, as below.

**Step C: closing lemmas for degenerate branches.** These are already available, because Lemmas 2–7
preserve spine trees and the 1985 result covers $S_n(9,11)$:
- $b_{12}=0$: Lemma 4, then $S(9,11)=\emptyset$.
- $c_2=0$: Lemma 5.
- $c_{11}=c_{12}=1$: Lemma 6, then $S(8,10)=\emptyset$.
- $c_{12}=1$, $b_{11}=0$: Lemma 7, then $S(8,10)=\emptyset$.

**Rating: by hand (done).**

The generic reductions do **not** close anything:
- **[computed]** $\mathrm{Sp}$ with weight $n=1$ at $(8,11)$ is feasible numerically (a solution with
  residual $7\times10^{-16}$ and coefficients $\le1.25$).
- So Lemma 2 alone (taking $(9,12)$ into $S_1(8,11)$) cannot finish the proof.

**Step D: forcing lemmas to attempt, mirroring 1965 Lemmas 9 and 12 and the 1985 cases.**

| # | lemma | rating |
|---|---|---|
| D1 | $\mathrm{Sp}(9,12)\Rightarrow c_{12}=1$. Analogues: $S(4,4)\Rightarrow c_4=1$ and $S(6,7)\Rightarrow c_7=1$. All record methods have $c_s=1$. | computer algebra per branch: append $c_{12}\ne1$ via $t(c_{12}-1)-1$ and show the GB is $[1]$. Size: 256 eqs, 79 unknowns; too big directly, so it needs the B/D variables below. Unclear. |
| D2 | the left/right degeneracy dichotomy of Section 2: either a 4-stage-killing $B$ or $D$ exists (branch "degenerate"), or not (branch "generic") | the generic branch needs new ideas (Section 2). The degenerate branch is the natural home of the conditional theorem below. |
| D3 | in the generic branch, coincidences $c_i=c_{i+1}$ at Jacobi-type zeros (the analogue of Case 0) | unclear. The (9,12) analogue of Case 0 would involve more scalars (about $P,Q,R,S$ plus 2–3 more) and nodes $c_4,\dots,c_9$. I estimate a 10–15-variable polynomial system per branch: well within msolve range *if* the hand reduction to such variables can be found. |

**[computed] Evidence for D1.** $c_s=1$ holds to $\le7\times10^{-15}$ in all 16 spine solutions found
in this session:
- $\mathrm{Sp}(6,7)$ (3 solutions), $\mathrm{Sp}(7,9)$, $\mathrm{Sp}(8,11)$ (5 solutions);
- weight $n=1$ at $(7,9)$, $(8,11)$ and twice at $(8,12)$;
- three solutions obtained by stage removal.

This includes cases that are not minimal ($(8,12)$ with $n=1$). In the random-start solutions,
D(1) fails (defects up to 0.18) and $b_2\ne0$ (up to 0.34). So within the spine system, $c_s=1$
looks forced and D(1) and $b_2=0$ do not. This fits Butcher's Lemmas 9 and 12, and makes D1 the best
first target.

**Branch count.** [own, rough] 1985 needed 17 cases for $(8,10)$. I would expect 50–200 leaves for
$(9,12)$. Each leaf would be either a small system (10–20 unknowns) closed by msolve and then
certified, or a reduction to a known empty $S(p',s')$.

**Khashin's and Stepanov's frameworks.**
- Khashin's spaces $L_k$ and conditions $(d,v)=0$ for $v\in L_k$ (2013, Thms. 5–6, pp. 687–688) are
  a convenient basis-free encoding of the conditions. They do not supply nonexistence lemmas.
- Stepanov's D-type vectors (2025, Sec. 2) are close relatives of Butcher's $B$ (left defects), and
  his Q-type vectors of $D$ (right defects).
- **[own]** Stepanov's node clusters match the coincidences that Case 0 forces. They suggest
  organizing branches by node-coincidence pattern.
- Verdict: both are useful vocabulary, neither is a proof engine.

**Conditional result (degenerate branch).** Assume D(1) and C(2) at stages $\ge3$ (and $b_2=0$),
using `search/reduced.py` with 57 unknowns. Then
$B=b^TA-b^T(I-C)\equiv0$ and $D=Ac-c^2/2$ is supported on stage 2 alone. Butcher's identities give
nothing there; one is in the classical simplifying-assumption regime instead, and msolve on the
reduced system is the right tool. This is a *different* theorem from the generic branch, not a step
towards it.

## 4. Updated feasibility judgment **[own]**

**(a) Full proof of $s_{\min}(9)\ge13$:** about 15% within 1–2 person-years plus substantial
computation (previous estimate: 10% within one person-year).
- Up, because the proofs are purely algebraic, live entirely in the 256-condition spine system, and
  small spine systems close over $\mathbb C$ in seconds.
- Down, because the 1985 engine provably runs out at order $s-2$, so the generic branch needs a new
  idea, and because $(9,12)$ might exist.

**(b) Useful partial results:** about 60% for at least one of the following.
- (i) An exact certificate that $\mathrm{Sp}(7,8)$ is empty: about 70%.
- (ii) The same for $\mathrm{Sp}(8,10)$, by branches: about 35%.
- (iii) The conditional $(9,12)$ theorem under D(1), C(2) at stages $\ge3$ and $b_2=0$: about 45%.
- (iv) A rigorous proof that $\mathrm{Sp}(9,12)$ is empty: about 20%.

**First three steps.**
1. Settle Step A numerically with a much larger removal/homotopy campaign.
2. Finish $\mathrm{Sp}(7,8)$ in msolve, then in characteristic 0. Write a fast spine-system
   generator (not sympy).
3. Attempt D1 ($c_{12}=1$) on a sequence of growing cases: $\mathrm{Sp}(6,7)\Rightarrow c_7=1$
   (Butcher's Lemma 12, as a pipeline test), then $\mathrm{Sp}(8,11)$: is $c_{11}=1$ forced?
   Numerically, check whether the spine solutions found here have $c_s=1$.

**Decisive milestone.** Whether $\mathrm{Sp}(9,12)$ is empty. Every Butcher-style route presupposes
that it is.

**Main risks.**
1. $\mathrm{Sp}(9,12)$ is nonempty.
2. No replacement exists for the single-term identities in the generic branch.
3. Branch explosion.
4. Integer-$n$ subtleties: 1985 Case 0 holds only because $g(n)$ has no integer root. Analogous
   number-theoretic accidents may be needed or may fail.

**Changes from `PROOF_FEASIBILITY_9_12.md`.**
- Route (a) was framed as "forcing $c_s=1$, D(1), $b_2=0$, C(2)". That is not what Butcher does.
  He forces node coincidences, $c_k=1$ and vanishing products, and never needs C(2), D(1) or
  $b_2=0$. So the fact that $b_2=0$ and C(2) are not forced is not an obstacle to his route.
- "Calibrate on the full $(7,8)$ and $(8,10)$ systems" is replaced by calibration on the spine
  subsystems, which is what the proofs use.
- The open question "real-only arguments?" is answered: none in 1965/1985 (Section 1).
- Butcher's 1965/1985 papers are now available, and they confirm that $s\ge p+3$ is the frontier;
  book p. 202 also says no higher-order results are published.

## 5. Claims and sources

**From sources:**
- 1965 Theorems 1–2 and Lemmas 1–14: pp. 410–417. $S_n$ definition: p. 410.
- 1985:
  - only the conditions (1.3) are used: p. 522;
  - B, D cases: pp. 522–524;
  - Table 2.1: pp. 526–527;
  - Case 0 (Jacobi polynomial, $g(n)$): pp. 528–530;
  - Cases 1–16: pp. 530–540.
- HNW I, Thm 5.1 proof pp. 173–174; Thms 5.3–5.4 stated without proof, p. 179.
- Butcher 2016 book:
  - Thm 324A p. 200 and Thm 324B p. 201;
  - "no published results" for higher orders, p. 202;
  - generalized order conditions and Thm 323B, Subsection 323, pp. 195–198.
- Butcher 1995, p. 202: scalar order 5 vs system order 4.
- Khashin 2013, Thms. 5–6 and Def. 12, pp. 687–688.

**My reasoning:**
- That all proofs use only spine trees, and the linear non-autonomous interpretation.
- That the proofs are valid over $\mathbb C$.
- The order-$s-2$ counting explanation of the $p+3$ limit.
- The determinant criterion for an extra kill.
- The partial-realization view, the probabilities and the branch estimates.

**Computed here:** the msolve and numerical results in Sections 1 and 3.

## 6. Papers to download

- Butcher, "On fifth and sixth order explicit Runge–Kutta methods: order conditions and order
  barriers", Canad. Appl. Math. Quart. 17(3) (2009) 433–445. This is his latest account of barrier
  proofs, possibly with new techniques.
- Butcher, "An order bound for Runge–Kutta methods", SIAM J. Numer. Anal. 12 (1975) 304–315,
  doi:10.1137/0712025. It is cited as ref. [4] in the 1985 paper. I do not know its content (it may
  concern a different kind of bound).
- **[unverified citation, please check]** D. W. Zingg and T. T. Chisholm, "Runge–Kutta methods for
  linear ordinary differential equations", Appl. Numer. Math. 31 (1999) 227–238. I recall it treats
  order conditions for linear problems. Wanted for the spine/linear-order interpretation, and for
  any known stage bounds for linear time-dependent order.
